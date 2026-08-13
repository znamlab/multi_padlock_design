"""Tests for the STARBARseq (SNAIL) BLAST specificity model."""

from Bio.Seq import Seq
from Bio.SeqUtils import MeltingTemp as mt

import multi_padlock_design.config as config
from multi_padlock_design.blast import readblast

# A 40nt target laid out the way makesnails.assemble_probes reads it:
# padlock arm = positions 1..22, unpaired base at 23, primer arm = 24..40.
TARGET = "ACGTTGCAAGCTTGACCATGGATCGATCAGGTCCATGACT"
PADLOCK_ARM = TARGET[0:22]
PRIMER_ARM = TARGET[23:]


def _revcomp(seq):
    return str(Seq(seq).reverse_complement())


# --------------------------------------------------------------------------- #
# Geometry: the arms have to match the oligos makesnails actually builds
# --------------------------------------------------------------------------- #
def test_arms_match_makesnails_geometry():
    assert len(TARGET) == 40
    assert len(PADLOCK_ARM) == 22
    assert len(PRIMER_ARM) == 17
    # makesnails builds revcomp(target[0:22]) and revcomp(target[23:])
    assert _revcomp(PADLOCK_ARM) == _revcomp(TARGET[0:22])
    assert _revcomp(PRIMER_ARM) == _revcomp(TARGET[23:])


def test_split_ungapped_full_length_hit():
    pad_q, pad_s, pri_q, pri_s = readblast.split_snail_arms(TARGET, TARGET, 1)
    assert pad_q == pad_s == PADLOCK_ARM
    assert pri_q == pri_s == PRIMER_ARM
    # the base at position 23 belongs to neither arm
    assert TARGET[22] not in (pad_q[-1], pri_q[0])


def test_split_respects_qstart():
    # alignment starts at target position 10, so only 13 padlock bases are covered
    pad_q, _, pri_q, _ = readblast.split_snail_arms(TARGET[9:], TARGET[9:], 10)
    assert pad_q == TARGET[9:22]
    assert pri_q == PRIMER_ARM


def test_split_counts_query_gaps_correctly():
    # a '-' in the query is an insertion in the subject: it consumes no target
    # base, so the arm boundary must not shift, but the column is kept
    query = TARGET[:5] + "-" + TARGET[5:]
    subject = TARGET[:5] + "A" + TARGET[5:]
    pad_q, pad_s, pri_q, pri_s = readblast.split_snail_arms(query, subject, 1)
    assert pad_q.replace("-", "") == PADLOCK_ARM  # still exactly 22 target bases
    assert len(pad_q) == 23  # gap column preserved
    assert pri_q == PRIMER_ARM  # boundary did not slide


def test_split_handles_alignment_covering_one_arm_only():
    pad_q, pad_s, pri_q, pri_s = readblast.split_snail_arms(
        TARGET[23:], TARGET[23:], 24
    )
    assert pad_q == "" and pad_s == ""
    assert pri_q == PRIMER_ARM


# --------------------------------------------------------------------------- #
# Thermodynamics: DNA probe on RNA target, RNA strand on top
# --------------------------------------------------------------------------- #
def test_hybrid_tm_uses_rna_dna_table():
    hybrid = readblast.calc_tm_dna_rna(PADLOCK_ARM, PADLOCK_ARM)
    dna = readblast.calc_tm_NN(
        seq=PADLOCK_ARM, cseq=PADLOCK_ARM, **config.snail_tm_conditions
    )
    assert hybrid != dna
    # equals an explicit R_DNA_NN1 call under the same conditions
    expected = readblast.calc_tm_NN(
        seq=PADLOCK_ARM,
        cseq=PADLOCK_ARM,
        nn_table=mt.R_DNA_NN1,
        **config.snail_tm_conditions,
    )
    assert hybrid == expected


def test_calc_tm_NN_default_table_unchanged():
    """Other callers (makesnails overlaps, hybprobe) must keep DNA/DNA values."""
    assert readblast.calc_tm_NN(PADLOCK_ARM) == readblast.calc_tm_NN(
        PADLOCK_ARM, nn_table=None
    )


def test_rna_strand_goes_on_top():
    """The RNA/DNA table is asymmetric, so swapping the strands must change the
    answer -- this is the seq/cseq inversion the SNAIL path exists to avoid."""
    # off-target transcript differs from the intended target at one base
    offtarget = PADLOCK_ARM[:8] + "G" + PADLOCK_ARM[9:]
    assert PADLOCK_ARM[8] == "A"  # real pair is rG.dT; inverted it reads A.C
    correct = readblast.calc_tm_dna_rna(offtarget, PADLOCK_ARM)
    inverted = readblast.calc_tm_dna_rna(PADLOCK_ARM, offtarget)
    assert abs(correct - inverted) > 1.0
    # the real wobble is the more stable of the two
    assert correct > inverted


def test_arm_tm_ignores_untouched_arm():
    assert readblast.snail_arm_tm("", "") is None
    assert readblast.snail_arm_tm("A", "A") is None
    assert readblast.snail_arm_tm(PADLOCK_ARM, PADLOCK_ARM) is not None


# --------------------------------------------------------------------------- #
# The rule: dangerous only when BOTH arms could bind
# --------------------------------------------------------------------------- #
def test_perfect_hit_is_dangerous():
    assert readblast.snail_hit_is_dangerous(TARGET, TARGET, 1)


def test_hit_covering_only_one_arm_is_not_dangerous():
    # a perfect match over the padlock arm alone cannot produce signal
    assert not readblast.snail_hit_is_dangerous(TARGET[:22], TARGET[:22], 1)
    assert not readblast.snail_hit_is_dangerous(TARGET[23:], TARGET[23:], 24)


# same target, but the off-target transcript carries 2 mismatches in the
# primer arm: the padlock arm still binds well, the primer arm does not
SUBJECT_WEAK_PRIMER = TARGET[:23] + "CGATAAGGTCAATGACT"


def test_one_weak_arm_makes_the_hit_safe():
    tm_pad = readblast.snail_arm_tm(PADLOCK_ARM, SUBJECT_WEAK_PRIMER[:22])
    tm_pri = readblast.snail_arm_tm(PRIMER_ARM, SUBJECT_WEAK_PRIMER[23:])
    assert tm_pad >= config.snail_tm_cutoff_padlock
    assert tm_pri < config.snail_tm_cutoff_primer
    assert not readblast.snail_hit_is_dangerous(TARGET, SUBJECT_WEAK_PRIMER, 1)


def test_cutoffs_are_configurable_per_arm():
    assert not readblast.snail_hit_is_dangerous(TARGET, SUBJECT_WEAK_PRIMER, 1)
    # a primer cutoff below that arm's Tm makes the same hit dangerous
    assert readblast.snail_hit_is_dangerous(
        TARGET, SUBJECT_WEAK_PRIMER, 1, tm_cutoff_primer=20
    )
    # raising the padlock cutoff above a perfect match makes nothing dangerous
    assert not readblast.snail_hit_is_dangerous(
        TARGET, TARGET, 1, tm_cutoff_padlock=100
    )


def test_conditions_can_be_overridden():
    default = readblast.snail_arm_tm(PADLOCK_ARM, PADLOCK_ARM)
    no_formamide = readblast.snail_arm_tm(PADLOCK_ARM, PADLOCK_ARM, fmd=0)
    assert no_formamide > default


# --------------------------------------------------------------------------- #
# Mode plumbing
# --------------------------------------------------------------------------- #
def test_modes_are_known():
    assert set(readblast.MODES) == {"BARseq", "STARBARseq"}
    assert config.mode in readblast.MODES
