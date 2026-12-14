"""Tests for the per-region downselection in finalizeprobes.selectprobes.

Candidates used to be deleted region by region while later regions still held
the list positions recorded before any deletion, so every region after the
first selected among the wrong candidates: asking for 4 per region out of 20
CDS and 20 3'UTR candidates returned 2 and 14.
"""

import random
from collections import Counter

import pytest

import multi_padlock_design.config as config
from multi_padlock_design.select_probes import finalizeprobes as fp

CDS_END = 500


@pytest.fixture
def outpars(tmp_path):
    """(outdir, outdir_temp, input_type) as the pipeline passes it around."""
    out = tmp_path / "out"
    out.mkdir()
    return (str(out), str(out / "TempFolder20260101000000"), "csv")


@pytest.fixture(autouse=True)
def reference(monkeypatch):
    """A 1000-nt transcript whose CDS is [0, CDS_END), with no Ensembl files."""
    monkeypatch.delattr(config, "annotation_file", raising=False)
    monkeypatch.setattr(config, "binding_regions", ["CDS", "3'UTR"])
    monkeypatch.setattr(
        fp,
        "cds_coordinates",
        lambda ids, **kwargs: {tid: ("N" * 1000, 0, CDS_END) for tid in ids},
    )
    random.seed(0)


def clean_target(rng, length=46):
    """A random target that passes both the homopolymer and complexity checks."""
    while True:
        seq = "".join(rng.choice("ACGT") for _ in range(length))
        if not fp.has_homopolymer(seq) and fp.low_complexity_reason(seq) is None:
            return seq


def run(positions, targets, n, outpars):
    """Run selectprobes on one gene; Tm doubles as a tag for each candidate."""
    finals = (
        [list(targets)],
        [[float(k) for k in range(len(targets))]],
        [list(positions)],
        [list(targets)],
    )
    probes, Tm, targetpos, kept, regions = fp.selectprobes(
        n, finals, [">T1 cdna"], 20, outpars
    )
    return probes[0], Tm[0], targetpos[0], kept[0], regions[0]


# --- helpers ---------------------------------------------------------------


@pytest.mark.parametrize(
    "target, expected",
    [
        ("ACGTACGGTCAGTCCATGCATCGTAGCTAGCATCGATCGTACGATC", None),
        ("ACGTAAAAAGTCAGTCCATGCATCGTAGCTAGCATCGATCGTACGA", ">=5 identical"),
        ("ACACACCACAGTCAGTCCATGCATCGTAGCTAGCATCGATCGTACG", "10-mer window"),
        ("GTACTGCAGAGAGAGACTGATCGGATCCTGACGATTCGAGAACTGC", "doublet x4"),
    ],
)
def test_low_complexity_reason(target, expected):
    reason = fp.low_complexity_reason(target)
    if expected is None:
        assert reason is None
    else:
        assert expected in reason


def test_pick_prefers_the_better_tier_and_never_takes_rejected_ones():
    tier = [0, 1, None, 0, 1, None, 0]
    rng = random.Random(1)
    assert sorted(fp.pick_candidates(range(7), tier, 3, rng)) == [0, 3, 6]
    # short of clean ones: all three clean, then one of the homopolymer ones
    chosen = fp.pick_candidates(range(7), tier, 4, rng)
    assert {0, 3, 6} < set(chosen) and len(chosen) == 4
    assert not {2, 5} & set(chosen)
    # asking for more than there are returns every usable one, no rejects
    assert sorted(fp.pick_candidates(range(7), tier, 99, rng)) == [0, 1, 3, 4, 6]


# --- selectprobes ----------------------------------------------------------


def test_n_per_region_is_respected_in_every_region(outpars):
    """The regression: both regions must be downselected to n, not just the
    first one processed."""
    rng = random.Random(1)
    positions = []
    for k in range(20):
        positions += [k * 20, CDS_END + 20 + k * 20]  # CDS, 3'UTR alternating
    targets = [clean_target(rng) for _ in positions]

    _, _, kept_pos, _, regions = run(positions, targets, 4, outpars)

    true_region = ["CDS" if pos < CDS_END else "3'UTR" for pos in kept_pos]
    assert Counter(true_region) == {"CDS": 4, "3'UTR": 4}
    assert [r for (r,) in map(tuple, regions)] == true_region


def test_survivors_keep_their_order_and_stay_aligned(outpars):
    rng = random.Random(2)
    positions = [k * 20 for k in range(10)] + [CDS_END + 20 + k * 20 for k in range(10)]
    targets = [clean_target(rng) for _ in positions]

    probes, Tm, kept_pos, kept, _ = run(positions, targets, 3, outpars)

    tags = [int(tm) for tm in Tm]
    assert tags == sorted(tags)
    assert kept == [targets[k] for k in tags]
    assert probes == kept
    assert kept_pos == [positions[k] for k in tags]


def test_quality_rules_apply_in_a_later_region(outpars):
    """Low-complexity targets are never kept, and homopolymer ones only make
    up the numbers, in the second region as well as the first."""
    rng = random.Random(3)
    low_complexity = "GTACTGCAGAGAGAGACTGATCGGATCCTGACGATTCGAGAACTGC"
    homopolymer = "ACGTAAAAGTCAGTCCATGCATCGTAGCTAGCATCGATCGTACGAT"
    assert fp.low_complexity_reason(low_complexity)
    assert fp.has_homopolymer(homopolymer)
    assert fp.low_complexity_reason(homopolymer) is None

    cds = [clean_target(rng) for _ in range(6)]
    utr = [clean_target(rng), low_complexity, homopolymer, clean_target(rng)]
    targets = cds + utr
    positions = [k * 60 for k in range(6)] + [CDS_END + 20 + k * 60 for k in range(4)]

    _, _, _, kept, _ = run(positions, targets, 3, outpars)

    assert len([t for t in kept if t in cds]) == 3
    # only two clean 3'UTR targets exist, so the homopolymer one fills the gap
    assert [t for t in kept if t in utr] == [utr[0], homopolymer, utr[3]]


def test_drops_are_logged_with_their_reason(outpars):
    rng = random.Random(4)
    targets = [clean_target(rng) for _ in range(5)]
    targets.append("ACGTAAAAAGTCAGTCCATGCATCGTAGCTAGCATCGATCGTACGA")
    positions = [k * 60 for k in range(6)]

    run(positions, targets, 2, outpars)

    log = open(fp.createoutput.logpath(outpars)).read()
    assert log.count("dropped (selection)") == 4
    assert log.count("downselected to n per region") >= 3
    assert ">=5 identical base run in target" in log
    assert "kept 2 of 6" in log
