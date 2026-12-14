"""Tests for the BARseq off-target Tm cutoff read from config."""

import io

import pandas as pd
import pytest

import multi_padlock_design.config as config
from multi_padlock_design.blast import check_specificity as cs
from multi_padlock_design.blast import readblast

ARM = 20
TARGET = "ACGTTGCAAGCTTGACCATGGATCGATCAGGTCCATGACT"
OWN, OTHER = "ENSMUST00000000001.1", "ENSMUST00000000002.1"


def _arm_tms():
    """Tm of the two arms of TARGET against a perfect hit."""
    return (
        readblast.calc_tm_NN(seq=TARGET[:ARM], cseq=TARGET[:ARM]),
        readblast.calc_tm_NN(seq=TARGET[ARM:], cseq=TARGET[ARM:]),
    )


def _blast_line(hit, subject=TARGET):
    """One BLAST hit in the '10 std qseq sseq' layout readblastout parses."""
    n = len(TARGET)
    return (
        f"target_1,{hit},100.000,{n},0,0,1,{n},11,{10 + n},1e-15,75.0,"
        f"{TARGET},{subject}\n"
    )


@pytest.fixture
def blast_file(tmp_path, monkeypatch):
    """A target whose BLAST result is its own transcript plus a perfect hit on
    another gene's transcript."""
    prefix = tmp_path / "gene_s0_target_1"
    (tmp_path / "gene_s0_target_1.fasta").write_text(f">target_1\n{TARGET}\n")
    path = str(prefix) + "_blast.txt"
    with open(path, "w") as f:
        f.write(_blast_line(OWN) + _blast_line(OTHER))
    monkeypatch.setattr(config, "reference_transcriptome", "ensembl")
    monkeypatch.setattr(readblast, "funmap", io.StringIO())
    monkeypatch.setattr(readblast, "notmapped", [])
    return path


def _specific(path):
    return readblast.readblastout(
        path, ARM, [[OWN.split(".")[0]]], len(TARGET), True, "BARseq"
    )


def test_default_cutoff_is_what_was_hard_coded():
    assert config.barseq_tm_cutoff == 37.0


def test_perfect_off_target_fails_at_the_default_cutoff(blast_file):
    assert min(_arm_tms()) > config.barseq_tm_cutoff
    assert _specific(blast_file) is False


def test_cutoff_comes_from_config(blast_file, monkeypatch):
    """With the cutoff between the two arms' Tm, the weaker arm no longer
    reaches it, so the same hit stops counting against the target."""
    low, high = sorted(_arm_tms())
    assert high - low > 0.5  # the arms differ enough to put a cutoff between
    monkeypatch.setattr(config, "barseq_tm_cutoff", (low + high) / 2)
    assert _specific(blast_file) is True
    monkeypatch.setattr(config, "barseq_tm_cutoff", low - 0.1)
    assert _specific(blast_file) is False


def test_junction_mismatch_still_overrides_the_cutoff(blast_file, monkeypatch):
    """A mismatch beside the ligation site makes a hit harmless whatever the
    cutoff is."""
    base = TARGET[ARM - 1]
    swapped = "A" if base != "A" else "C"
    subject = TARGET[: ARM - 1] + swapped + TARGET[ARM:]
    with open(blast_file, "w") as f:
        f.write(_blast_line(OWN) + _blast_line(OTHER, subject))
    monkeypatch.setattr(config, "barseq_tm_cutoff", -100.0)
    assert _specific(blast_file) is True


# --- check_specificity picks the same cutoffs up ----------------------------


@pytest.fixture
def captured(tmp_path, monkeypatch):
    """Run check_specificity with BLAST stubbed out, recording the cutoffs
    handed to hit_is_dangerous."""
    calls = []
    monkeypatch.setattr(config, "probe_output_root", tmp_path)
    monkeypatch.setattr(config, "BASE_DIR", str(tmp_path))
    monkeypatch.setattr(cs, "build_transcript_to_gene", lambda p: {OTHER: "GeneB"})
    monkeypatch.setattr(
        cs, "resolve_to_reference_symbols", lambda names, ref: ({}, list(names))
    )
    monkeypatch.setattr(cs, "_find_blastn", lambda: "blastn")

    def fake_run(cmd, check=True):
        with open(cmd[cmd.index("-out") + 1], "w") as f:
            f.write(_blast_line(OTHER).replace("target_1", "0"))

    monkeypatch.setattr(cs.subprocess, "run", fake_run)

    def record(qseq, sseq, qstart, mode, tm_cutoff, **kwargs):
        calls.append((mode, tm_cutoff, kwargs.get("tm_cutoff_primer")))
        return False

    monkeypatch.setattr(cs, "hit_is_dangerous", record)
    probes = tmp_path / "probes_df.csv"
    pd.DataFrame({"gene": ["GeneA"], "target": [TARGET]}).to_csv(probes, index=False)
    return probes, calls


def test_check_specificity_defaults_to_the_config_cutoffs(captured, monkeypatch):
    probes, calls = captured
    monkeypatch.setattr(config, "barseq_tm_cutoff", 41.0)
    monkeypatch.setattr(config, "snail_tm_cutoff_padlock", 38.0)
    monkeypatch.setattr(config, "snail_tm_cutoff_primer", 36.0)
    cs.check_specificity(probes, mode="BARseq")
    cs.check_specificity(probes, mode="STARBARseq")
    assert calls == [("BARseq", 41.0, None), ("STARBARseq", 38.0, 36.0)]


def test_explicit_cutoff_overrides_config(captured):
    probes, calls = captured
    cs.check_specificity(probes, mode="BARseq", tm_cutoff=50.0)
    cs.check_specificity(probes, mode="STARBARseq", tm_cutoff=50.0)
    cs.check_specificity(
        probes, mode="STARBARseq", tm_cutoff=50.0, tm_cutoff_primer=45.0
    )
    assert calls == [
        ("BARseq", 50.0, None),
        ("STARBARseq", 50.0, None),  # hit_is_dangerous applies it to both arms
        ("STARBARseq", 50.0, 45.0),
    ]
