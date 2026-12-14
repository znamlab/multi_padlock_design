"""Tests for check_specificity's handling of gene symbols.

BLAST is replaced by a canned result; everything downstream of it, including
the symbol lookup against the synonyms table, runs for real.
"""

import pandas as pd
import pytest

import multi_padlock_design.config as config
from multi_padlock_design.blast import check_specificity as cs
from multi_padlock_design.blast import readblast

TARGET_A = "ACGTTGCAAGCTTGACCATGGATCGATCAGGTCCATGACTCAGGTA"
TARGET_B = TARGET_A[::-1]
TARGET_C = TARGET_A[23:] + TARGET_A[:23]

# transcript -> symbol used by the reference
TRANSCRIPTS = {"T_CCN2.1": "Ccn2", "T_B.1": "GeneB", "T_X.1": "Xyz"}


def _hit(query, transcript, target):
    """One perfect, full-length BLAST hit in '10 std qseq sseq' format."""
    n = len(target)
    return (
        f"{query},{transcript},100.000,{n},0,0,1,{n},11,{10 + n},1e-20,90.0,"
        f"{target},{target}"
    )


@pytest.fixture
def setup(tmp_path, monkeypatch):
    """A reference in which the panel's 'Ctgf' is called 'Ccn2'."""
    base = tmp_path / "resources"
    (base / "synonyms").mkdir(parents=True)
    (base / config.reference_transcriptome).mkdir()
    (base / "synonyms" / f"{config.species}.synonyms.txt").write_text(
        "Gene stable ID\tc1\tc2\tc3\tSymbol\tGene Synonym\n"
        "ENSMUSG00000019997\t\t\t\tCcn2\tCtgf\n"
    )
    headers = base / config.reference_transcriptome / f"{config.species}.allheaders.txt"
    headers.write_text(
        ">T_CCN2.1 cdna gene:ENSMUSG00000019997.12 gene_symbol:Ccn2 description:x\n"
    )
    monkeypatch.setattr(config, "BASE_DIR", str(base))
    monkeypatch.setattr(config, "probe_output_root", tmp_path)
    monkeypatch.setattr(cs, "build_transcript_to_gene", lambda path: dict(TRANSCRIPTS))
    monkeypatch.setattr(cs, "_find_blastn", lambda: "blastn")

    def run_blast(hits):
        def fake_run(cmd, check=True):
            out = cmd[cmd.index("-out") + 1]
            with open(out, "w") as f:
                f.write("".join(line + "\n" for line in hits))

        monkeypatch.setattr(cs.subprocess, "run", fake_run)

    return tmp_path, run_blast


def _check(tmp_path, rows):
    probes = tmp_path / "probes_df.csv"
    pd.DataFrame(rows, columns=["gene", "target"]).to_csv(probes, index=False)
    result = cs.check_specificity(probes, mode="STARBARseq")
    return dict(zip(result["gene"], result["specificity"]))


def test_targets_bind_strongly_enough_to_matter():
    """The canned hits only mean something if a perfect match is dangerous."""
    for target in (TARGET_A, TARGET_B, TARGET_C):
        assert readblast.snail_hit_is_dangerous(target, target, 1)


def test_renamed_gene_is_not_its_own_off_target(setup, capsys):
    """The panel says Ctgf, the reference says Ccn2: the hit to Ccn2's
    transcript is the intended target, not an off-target."""
    tmp_path, run_blast = setup
    run_blast([_hit(0, "T_CCN2.1", TARGET_A)])
    assert _check(tmp_path, [("Ctgf", TARGET_A)]) == {"Ctgf": True}
    assert "'Ctgf': 'Ccn2'" in capsys.readouterr().out


def test_real_off_target_is_still_caught(setup):
    tmp_path, run_blast = setup
    run_blast(
        [
            _hit(0, "T_CCN2.1", TARGET_A),
            _hit(1, "T_B.1", TARGET_B),
            _hit(1, "T_CCN2.1", TARGET_B),  # GeneB's probe also binds Ccn2
        ]
    )
    result = _check(tmp_path, [("Ctgf", TARGET_A), ("GeneB", TARGET_B)])
    assert result == {"Ctgf": True, "GeneB": False}


def test_unresolved_gene_is_reported(setup, capsys):
    """A symbol the reference does not know cannot be matched to its own
    transcripts; say so rather than only returning False."""
    tmp_path, run_blast = setup
    run_blast([_hit(0, "T_X.1", TARGET_C)])
    assert _check(tmp_path, [("NotAGene", TARGET_C)]) == {"NotAGene": False}
    out = capsys.readouterr().out
    assert "absent from the reference" in out and "NotAGene" in out


def test_output_columns_are_unchanged(setup):
    tmp_path, run_blast = setup
    run_blast([_hit(0, "T_CCN2.1", TARGET_A)])
    _check(tmp_path, [("Ctgf", TARGET_A)])
    written = pd.read_csv(tmp_path / "specificity_starbarseq.csv")
    assert list(written.columns) == ["gene", "target", "specificity"]
