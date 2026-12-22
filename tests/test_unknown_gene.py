"""A gene that is not in the database is reported by name."""

import pytest

import multi_padlock_design.config as config
from multi_padlock_design.io import checkinput


def test_unknown_gene_is_reported(tmp_path, monkeypatch):
    (tmp_path / "genes.csv").write_text("NotAGene\n")
    answers = [str(tmp_path / "out"), "mouse", "csv", str(tmp_path / "genes.csv")]
    answers += ["20", "40", "5", "60", "78", "4"]
    replies = iter(answers)
    monkeypatch.setattr("builtins.input", lambda *a: next(replies))
    monkeypatch.setattr(config, "reference_transcriptome", "ensembl")
    monkeypatch.setattr(checkinput.formatrefseq, "blastdb", lambda *a: None)
    monkeypatch.setattr(
        checkinput.retrieveseq, "querygenes", lambda genes, sp: ([[]], [[]])
    )
    with pytest.raises(ValueError, match="None of the requested genes"):
        checkinput.getdesigninput()
    (report,) = (tmp_path / "out").glob("0.AcronymNotFound_*.txt")
    assert report.read_text() == "NotAGene\n"
