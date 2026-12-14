"""Tests that candidate drops are recorded in the per-gene run log.

Drop reasons used to be printed to stdout only, so on a cluster run they landed
in the scheduler output and were lost: an output file could go from 92 probes to
0 with no record of why. See the Mast3 case in
docs/design_sequence_filename_collision.md's sibling investigation.
"""

import pytest

import multi_padlock_design.config as config
from multi_padlock_design.io import createoutput
from multi_padlock_design.select_probes import finalizeprobes


@pytest.fixture
def outpars(tmp_path):
    """(outdir, outdir_temp, input_type) as the pipeline passes it around."""
    out = tmp_path / "out"
    out.mkdir()
    return (str(out), str(out / "TempFolder20260101000000"), "fasta")


@pytest.fixture(autouse=True)
def settings(monkeypatch):
    """Classify against Ensembl CDS coordinates, with the default regions."""
    monkeypatch.delattr(config, "annotation_file", raising=False)
    monkeypatch.setattr(config, "binding_regions", ["CDS", "3'UTR"])


def _cds_coordinates(monkeypatch, cds=None):
    """Stand in for the Ensembl lookup: every transcript gets the CDS span
    `cds` on a 1000-nt cDNA, or no coordinates at all when `cds` is None."""

    def fake(transcript_ids, **kwargs):
        if cds is None:
            return {}
        return {tid: ("N" * 1000, cds[0], cds[1]) for tid in transcript_ids}

    monkeypatch.setattr(finalizeprobes, "cds_coordinates", fake)


def test_logpath_matches_the_pipeline_naming(outpars):
    assert createoutput.logpath(outpars).endswith("log_20260101000000.txt")


def test_logmessage_appends_and_echoes(outpars, capsys):
    createoutput.logmessage(outpars, "first")
    createoutput.logmessage(outpars, "second")
    assert capsys.readouterr().out.splitlines() == ["first", "second"]
    written = open(createoutput.logpath(outpars)).read().splitlines()
    assert written == ["first", "second"]


def _finals(n=3):
    targets = ["ACGT" * 12 for _ in range(n)]
    return ([[f"padlock{i}" for i in range(n)]], [[50.0] * n],
            [[i * 50 for i in range(n)]], [targets])


def test_unclassifiable_regions_are_logged_with_a_reason(outpars, monkeypatch):
    """The Mast3 failure mode: no CDS coordinates, so every candidate is
    dropped as unclassified. The log must say so."""
    _cds_coordinates(monkeypatch, cds=None)
    finals = _finals(3)
    finalizeprobes.selectprobes(100, finals, [">ENSMUST00000000001.1 cdna"],
                                20, outpars)
    log = open(createoutput.logpath(outpars)).read()
    assert "--- selection: ENSMUST00000000001.1" in log
    assert "3 candidates" in log
    assert log.count("dropped (region filter)") == 3
    assert "unclassified region" in log
    assert "kept 0 of 3" in log


def test_summary_records_counts_by_reason(outpars, monkeypatch):
    _cds_coordinates(monkeypatch, cds=None)
    finalizeprobes.selectprobes(100, _finals(2), [">T1 cdna"], 20, outpars)
    log = open(createoutput.logpath(outpars)).read()
    assert "drops by reason:" in log
    assert "unclassified region (no match to CDS/annotation): 2" in log.replace("'", "")


def test_region_filter_reason_string_is_complete(outpars, monkeypatch):
    """The 'region not allowed' reason was split across two f-strings, so the
    second half was silently discarded."""
    # the CDS starts well downstream of both candidates, so they are 5'UTR,
    # which is not an allowed binding region
    _cds_coordinates(monkeypatch, cds=(500, 600))
    finalizeprobes.selectprobes(100, _finals(2), [">T1 cdna"], 20, outpars)
    log = open(createoutput.logpath(outpars)).read()
    assert log.count("dropped (region filter)") == 2
    assert log.count("reason=region not allowed") == 2
    assert "allowed=[" in log, "reason text truncated before 'allowed='"
    assert "kept 0 of 2" in log
