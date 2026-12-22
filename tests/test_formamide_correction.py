"""The formamide correction uses the GC content as a percentage."""

import pytest

from multi_padlock_design.blast import readblast


def test_formamide_correction_depends_on_gc():
    seq = "ACGTTGCAAGCTTGACCATG"  # 50% GC
    molar = 24 * 10 * 1.13 / 45.04
    shift = readblast.calc_tm_NN(seq) - readblast.calc_tm_NN(seq, fmd=0)
    # Blake & Delcourt 1996: (0.453 * GC fraction - 2.88) * molar
    assert shift == pytest.approx((0.453 * 0.5 - 2.88) * molar)
