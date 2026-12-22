"""A hit on any isoform of the design gene is on target, however the variants are
nested; a hit on another gene is not."""

import io

import pytest

import multi_padlock_design.config as config
from multi_padlock_design.blast import readblast

TARGET = "ACGTTGCAAGCTTGACCATGGATCGATCAGGTCCATGACT"


def _specific(tmp_path, monkeypatch, hits, variants):
    (tmp_path / "g_1.fasta").write_text(f">target_1\n{TARGET}\n")
    n = len(TARGET)
    (tmp_path / "g_1_blast.txt").write_text(
        "".join(
            f"target_1,{hit},100.000,{n},0,0,1,{n},11,{10 + n},1e-15,75.0,"
            f"{TARGET},{TARGET}\n"
            for hit in hits
        )
    )
    monkeypatch.setattr(config, "reference_transcriptome", "ensembl")
    monkeypatch.setattr(readblast, "funmap", io.StringIO())
    monkeypatch.setattr(readblast, "notmapped", [])
    path = str(tmp_path / "g_1_blast.txt")
    return readblast.readblastout(path, 20, variants, n, True, "BARseq")


@pytest.mark.parametrize("variants", [["T1", "T2.3"], [["T1", "T2"]], [["T1"], ["T2"]]])
def test_all_isoforms_are_on_target(tmp_path, monkeypatch, variants):
    assert _specific(tmp_path, monkeypatch, ["T1.1", "T2.4"], variants)
    assert not _specific(tmp_path, monkeypatch, ["T1.1", "T3.1"], variants)
