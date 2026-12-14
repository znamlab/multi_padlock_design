"""Tests for the coordinates written to the probe output files."""

import pytest

from multi_padlock_design.io import createoutput

HEADER = "acronym,target,Tm,startpos,endpos,padlock,transcript_region"


def _rows(tmp_path, targets, positions, armlength):
    dirnames = (str(tmp_path), str(tmp_path / "TempFolder20200101000000"))
    n = len(targets)
    createoutput.writeprobefile(
        ["GeneA"],
        [">T1 cdna"],
        [["PADLOCK"] * n],
        [[60.0] * n],
        [positions],
        [targets],
        dirnames,
        armlength,
        "out_",
    )
    lines = (tmp_path / "out_20200101000000.csv").read_text().splitlines()
    assert lines[0] == HEADER
    return [dict(zip(HEADER.split(","), line.split(","))) for line in lines[2:] if line]


@pytest.mark.parametrize("length", [40, 46])
def test_endpos_is_the_last_base_of_the_target(tmp_path, length):
    """endpos used to be start + 2 * armlength, which is 6 nt short for the
    46-nt SNAIL target designed with a 20-nt arm length."""
    target = "ACGT" * 12
    (row,) = _rows(tmp_path, [target[:length]], [100], armlength=20)
    assert int(row["startpos"]) == 101  # 1-based
    assert int(row["endpos"]) == 100 + length  # 1-based, inclusive
    assert int(row["endpos"]) - int(row["startpos"]) + 1 == len(row["target"])


def test_rows_are_sorted_by_position_with_matching_coordinates(tmp_path):
    targets = ["A" * 46, "C" * 40, "G" * 44]
    rows = _rows(tmp_path, targets, [300, 100, 200], armlength=20)
    assert [int(r["startpos"]) for r in rows] == [101, 201, 301]
    for row in rows:
        assert int(row["endpos"]) - int(row["startpos"]) + 1 == len(row["target"])
