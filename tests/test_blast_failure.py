"""A blastn that fails stops the design instead of reading as "not specific"."""

import pytest

from multi_padlock_design.blast import parblast


@pytest.mark.parametrize("status", [0, 3])
def test_failed_blast_raises(tmp_path, monkeypatch, status):
    fake = tmp_path / "blastn"
    fake.write_text(f"#!/bin/sh\nexit {status}\n")
    fake.chmod(0o755)
    monkeypatch.setenv("PATH", str(tmp_path), prepend=":")
    args = ([[0, 1]], [">T1.1"], str(tmp_path), ("mouse",))
    if status:
        with pytest.raises(RuntimeError, match="2 blastn searches failed"):
            parblast.continueblast(*args)
    else:
        parblast.continueblast(*args)
