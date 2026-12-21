"""End-to-end test of snailmaker.main on a small synthetic panel.

The probe table used to be created with numeric placeholder columns that
assign_targets then filled with strings, which raises on pandas 3.
"""

import random

import matplotlib

matplotlib.use("Agg")

import pandas as pd  # noqa: E402
import pytest  # noqa: E402

import multi_padlock_design.config as config  # noqa: E402
from multi_padlock_design.snail_probes import makesnails  # noqa: E402

GENES = ["GeneA", "GeneB"]
N_CANDIDATES = 5


def _random_target(rng):
    return "".join(rng.choice("ACGT") for _ in range(config.snail_target_len))


@pytest.fixture
def panel(tmp_path):
    """Per-gene '6.ProbesRandomSubset' files in the format writeprobefile
    produces, plus a barcode table."""
    rng = random.Random(0)
    targets = {}
    for g, gene in enumerate(GENES):
        gene_dir = tmp_path / "targets" / "panel" / gene
        gene_dir.mkdir(parents=True)
        targets[gene] = [_random_target(rng) for _ in range(N_CANDIDATES)]
        with open(gene_dir / "6.ProbesRandomSubsetN=4_x.csv", "w") as f:
            f.write("acronym,target,Tm,startpos,endpos,padlock,transcript_region\n")
            f.write(f">ENSMUST{g:011d}.1 cdna gene_symbol:{gene}\n")
            for k, target in enumerate(targets[gene]):
                start = 100 * k + 1
                f.write(
                    f"{gene},{target},{50.0 + k:f},{start},"
                    f"{start + len(target) - 1},PADLOCK,['3'UTR', 'CDS']\n"
                )
            f.write("\n")
    barcodes = pd.DataFrame(
        {
            "barcode": ["ACGTACGTAC", "TGCATGCATG", "CATGCATGCA"],
            "is_7mer": [False] * 3,
            "gene": [""] * 3,
            "panel": [""] * 3,
            "omp_distance_to_nearest_neighbour_subset": [0.3] * 3,
            "is_omp_far_subset": [True] * 3,
        }
    )
    barcodes.to_csv(tmp_path / "barcodes.csv", index=False)
    return tmp_path, targets


@pytest.fixture
def probes(panel):
    root, _ = panel
    random.seed(0)
    maker = makesnails.snailmaker(
        root / "targets",
        root / "out",
        "panel",
        root / "barcodes.csv",
        plot_report=False,
    )
    return maker.main()


def test_candidates_are_read_with_numeric_columns(panel):
    root, _ = panel
    df = makesnails.read_candidates(
        root / "targets", "panel", "6.ProbesRandomSubset*.csv"
    )
    assert len(df) == len(GENES) * N_CANDIDATES  # no blank separator rows
    assert pd.api.types.is_float_dtype(df["Tm"])
    assert pd.api.types.is_integer_dtype(df["startpos"])
    assert pd.api.types.is_integer_dtype(df["endpos"])
    assert set(df["transcript_region"]) == {"['3'UTR', 'CDS']"}


def test_main_builds_a_padlock_and_a_primer_per_pair(probes):
    assert len(probes) == len(GENES) * 4 * 2
    assert (probes["type"] == "padlock").sum() == (probes["type"] == "primer").sum()
    assert pd.api.types.is_float_dtype(probes["Tm"])
    assert pd.api.types.is_integer_dtype(probes["startpos"])
    assert pd.api.types.is_integer_dtype(probes["endpos"])
    assert (probes["endpos"] - probes["startpos"] + 1 == config.snail_target_len).all()


def test_oligos_are_built_from_the_assigned_target(panel, probes):
    _, targets = panel
    gap_end = config.snail_padlock_len + config.snail_arm_gap
    for gene in GENES:
        for pair in range(1, 5):
            padlock = probes.loc[f"{gene}_{pair}"]
            primer = probes.loc[f"{gene}_{pair + 10}"]
            target = padlock["target"]
            assert target in targets[gene]
            assert primer["target"] == target
            padlock_arm = makesnails.revcomp(target[: config.snail_padlock_len])
            primer_arm = makesnails.revcomp(target[gap_end:])
            overlap = primer["overlap_sequence"]
            assert padlock["overlap_sequence"] == overlap
            # primer: target arm, then the overlap the padlock closes on
            assert primer["full_sequence"] == primer_arm + overlap
            # padlock: its two ends, joined, are the overlap's reverse complement
            sequence = padlock["full_sequence"]
            assert sequence[6 : 6 + len(padlock_arm)] == padlock_arm
            assert sequence[-6:] + sequence[:6] == makesnails.revcomp(overlap)
            assert padlock["barcode"] in sequence
            assert len(sequence) == padlock["length"]


def test_each_gene_gets_one_barcode_and_distinct_umis(probes):
    padlocks = probes[probes["type"] == "padlock"]
    assert padlocks.groupby("gene")["barcode"].nunique().eq(1).all()
    assert padlocks["barcode"].nunique() == len(GENES)
    assert padlocks.groupby("gene")["UMI"].nunique().eq(4).all()


def _maker(root):
    return makesnails.snailmaker(
        root / "targets",
        root / "out",
        "panel",
        root / "barcodes.csv",
        plot_report=False,
    )


def test_gene_without_candidates_is_reported_as_dropped(panel):
    root, _ = panel
    (root / "targets" / "panel" / "GeneC").mkdir()
    maker = _maker(root)
    maker.main()
    assert maker.dropped_genes == ["GeneC"]
    summary = (root / "out" / "panel" / "summary.txt").read_text()
    assert "DROPPED GENES: GeneC" in summary


def test_targets_of_another_length_are_refused(panel, monkeypatch):
    root, _ = panel
    monkeypatch.setattr(config, "snail_target_len", config.snail_target_len + 6)
    with pytest.raises(ValueError, match="SNAIL targets must be 52 nt"):
        _maker(root)
