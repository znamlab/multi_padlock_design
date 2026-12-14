"""Tests for the STARBARseq (SNAIL) on-target sensitivity model.

The mirror of test_snail_specificity: the same AND gate over two independent
DNA/RNA arm Tms, applied to a probe's own gene rather than to off-targets.
"""

import multi_padlock_design.config as config
from multi_padlock_design.blast import check_sensitivity as cs

TARGET = "ACGTTGCAAGCTTGACCATGGATCGATCAGGTCCATGACTCAGGTA"[: config.snail_target_len]
GAP_END = config.snail_padlock_len + config.snail_arm_gap
PADLOCK_ARM = TARGET[0 : config.snail_padlock_len]
PRIMER_ARM = TARGET[GAP_END:]

PAD_CUT = config.snail_screen_tm_padlock
PRI_CUT = config.snail_screen_tm_primer


# --------------------------------------------------------------------------- #
# Arm Tms
# --------------------------------------------------------------------------- #
def test_perfect_transcript_gives_both_arm_tms():
    tm_pad, tm_pri = cs.arm_tms(TARGET, TARGET, 1, "STARBARseq")
    assert tm_pad is not None and tm_pri is not None
    # a perfect on-target match must clear the screening floors it was chosen by
    assert tm_pad >= PAD_CUT and tm_pri >= PRI_CUT


def test_arm_tms_match_the_specificity_path():
    """Sensitivity and specificity must score the same duplex identically."""
    from multi_padlock_design.blast import readblast
    tms = cs.arm_tms(TARGET, TARGET, 1, "STARBARseq")
    pad_q, pad_s, pri_q, pri_s = readblast.split_snail_arms(TARGET, TARGET, 1)
    assert tms == (readblast.snail_arm_tm(pad_q, pad_s),
                   readblast.snail_arm_tm(pri_q, pri_s))


def test_arm_not_covered_is_none():
    tm_pad, tm_pri = cs.arm_tms(PADLOCK_ARM, PADLOCK_ARM, 1, "STARBARseq")
    assert tm_pad is not None
    assert tm_pri is None  # the alignment never reaches the primer arm


# --------------------------------------------------------------------------- #
# The AND gate
# --------------------------------------------------------------------------- #
def test_both_arms_needed():
    assert cs.probe_binds((PAD_CUT + 5, PRI_CUT + 5), PAD_CUT, PRI_CUT)
    assert not cs.probe_binds((PAD_CUT - 5, PRI_CUT + 5), PAD_CUT, PRI_CUT)
    assert not cs.probe_binds((PAD_CUT + 5, PRI_CUT - 5), PAD_CUT, PRI_CUT)
    assert not cs.probe_binds((PAD_CUT - 5, PRI_CUT - 5), PAD_CUT, PRI_CUT)


def test_uncovered_arm_never_binds():
    assert not cs.probe_binds((None, PRI_CUT + 5), PAD_CUT, PRI_CUT)
    assert not cs.probe_binds((PAD_CUT + 5, None), PAD_CUT, PRI_CUT)


def test_cutoffs_are_independent_per_arm():
    """The two thresholds are applied to their own arm, not interchangeably."""
    tms = (PAD_CUT - 1, PRI_CUT + 1)          # padlock just under, primer over
    assert not cs.probe_binds(tms, PAD_CUT, PRI_CUT)
    assert cs.probe_binds(tms, PAD_CUT - 2, PRI_CUT)


def test_perfect_target_binds_its_own_transcript():
    tms = cs.arm_tms(TARGET, TARGET, 1, "STARBARseq")
    assert cs.probe_binds(tms, PAD_CUT, PRI_CUT)


def test_mismatched_primer_arm_loses_the_transcript():
    """A transcript matching the padlock arm but not the primer isn't detected:
    the padlock alone cannot seed RCA."""
    subject = TARGET[:GAP_END] + "GATCCGGTCCAGGACTCATGTA"
    assert len(subject) == len(TARGET)
    tms = cs.arm_tms(TARGET, subject, 1, "STARBARseq")
    assert tms[0] >= PAD_CUT and tms[1] < PRI_CUT
    assert not cs.probe_binds(tms, PAD_CUT, PRI_CUT)


# --------------------------------------------------------------------------- #
# Defaults
# --------------------------------------------------------------------------- #
def test_defaults_are_the_screening_floors_not_the_specificity_cutoffs():
    """Sensitivity asks 'is this a good on-target arm', so it uses the higher
    screening floors, not the 37 C off-target competition cutoffs."""
    assert PAD_CUT > config.snail_tm_cutoff_padlock
    assert PRI_CUT > config.snail_tm_cutoff_primer
