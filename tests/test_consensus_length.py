"""readmsa ignores short shared stretches wherever they are in the alignment."""

import pytest

from multi_padlock_design.msa import parmsa


def _alignment(path, matches):
    first = "ACGT" * 15
    stars = "".join("*" if m else " " for m in matches)
    second = "".join(b if m else "-" for b, m in zip(first, matches))
    path.write_text(
        "CLUSTAL 2.1 multiple sequence alignment\n\n\n"
        f"T1.1      {first}\nT2.1      {second}\n          {stars}\n\n"
    )
    return first


@pytest.mark.parametrize(
    "matches, blocks",
    [
        ([1] * 30 + [0] * 25 + [1] * 5, [[0, 29]]),  # short tail
        ([0] * 55 + [1] * 5, []),  # nothing but a short tail
        ([0] * 20 + [1] * 40, [[20, 59]]),
    ],
)
def test_short_trailing_match_is_not_a_consensus(tmp_path, matches, blocks):
    first = _alignment(tmp_path / "a.aln", matches)
    _, positions, sequences = parmsa.readmsa(tmp_path / "a.aln")
    assert positions == blocks
    assert sequences == [first[a : b + 1] for a, b in blocks]
