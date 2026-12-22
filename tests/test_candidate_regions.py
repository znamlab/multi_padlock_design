"""getcandidates turns per-window specificity into continuous regions."""

import pytest

import multi_padlock_design.config as config
from multi_padlock_design.blast import readblast


@pytest.mark.parametrize(
    "sites, specific, regions",
    [
        # the first window is not specific: the first region used to be lost
        ([0, 1, 2, 3, 4, 5, 6], [0, 1, 1, 0, 1, 1, 0], [(1, 2), (4, 5)]),
        ([0, 1, 2, 3, 4, 5, 6], [1, 1, 0, 0, 1, 0, 1], [(0, 1), (4, 4), (6, 6)]),
        ([0, 1, 2, 3], [0, 1, 1, 0], [(1, 2)]),
        # windows removed by the Tm screen also split regions
        ([3, 4, 9, 10], [0, 1, 1, 1], [(4, 4), (9, 10)]),
        ([0, 1], [0, 0], []),
    ],
)
def test_every_specific_region_is_kept(
    tmp_path, monkeypatch, sites, specific, regions
):
    (tmp_path / "db").mkdir()
    (tmp_path / "db" / "mouse.allheaders.txt").write_text(">T1.1 gene_symbol:A\n")
    monkeypatch.setattr(config, "BASE_DIR", str(tmp_path))
    monkeypatch.setattr(config, "reference_transcriptome", "db")
    monkeypatch.setattr(config, "species", "mouse")
    monkeypatch.setattr(config, "annotation_file", None, raising=False)
    verdicts = iter(specific)
    monkeypatch.setattr(readblast, "readblastout", lambda *a: bool(next(verdicts)))
    dirs = (str(tmp_path), str(tmp_path / "TempFolder1"))
    found, _ = readblast.getcandidates(
        [sites], [">T1.1"], dirs, 20, [["T1"]], True, 40, "BARseq"
    )
    assert [tuple(pair) for pair in found[0].T.astype(int).tolist()] == regions
