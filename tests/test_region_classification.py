"""Tests for region classification from the design transcript and targetpos.

Regions used to be assigned by aligning each target to a transcript picked out
of an unfiltered variant list, which selected the wrong transcript and, when its
CDS could not be located, dropped every candidate (the Mast3 case). They are now
read straight from the header transcript plus targetpos, and a probe is accepted
if it lands in an allowed region in ANY allowed variant.
"""

import pytest

import multi_padlock_design.config as config
from multi_padlock_design.io import createoutput
from multi_padlock_design.select_probes import finalizeprobes as fp

# A 220nt pseudo-transcript with no homopolymer run and enough complexity that
# the selection stage's low-complexity filter keeps every 46nt window we use, so
# these tests isolate the region filter (random.Random(0), verified against the
# pipeline's own complexity rules).
CDNA = (
    "TTAGTTGTGCCGCAGCGAAGTAGTGCTTGAAATATGCGACCCCTAAGTAGGAGCGTATGCGCCCAGTAACC"
    "AATGCCTGTTGAGATGCCAGACGCGTAACCAAAACATAGAAACCATCAATAGACAGGTCATAATCGGTCCA"
    "CCGGATCATTGGTGCATAGAGCCTGGGCGTTAACGCCCTTTATTACTAGCTTAATGGTATCACATTGACAA"
    "ACACGGC"
)
TARGET_LEN = 46
# isoform A: [0,60) 5'UTR | [60,160) CDS | [160,220) 3'UTR
CDS_A = (60, 160)
# isoform B: same sequence, CDS shifted so that the stretch which is 5'UTR in A
# falls inside B's CDS -- the ambiguity that "allowed in any variant" resolves
CDS_B = (0, 100)


@pytest.fixture
def tmpdirs(tmp_path):
    out = tmp_path / "out"
    out.mkdir()
    tempdir = out / "TempFolder20260101000000"
    tempdir.mkdir()
    return (str(out), str(tempdir), "csv")


def _write_allowed(tempdir, gene, ids):
    with open(f"{tempdir}/{gene}_allowed_variants.fasta", "w") as f:
        for tid in ids:
            f.write(f">{tid} cdna\n{'ACGT'}\n")
    # the ambiguous sibling that used to be picked by glob()[0]
    with open(f"{tempdir}/{gene}_variants.fasta", "w") as f:
        f.write(">ENSMUSTDECOY.1 cdna\nACGT\n")


def test_allowed_variant_map_ignores_the_unfiltered_file(tmpdirs):
    _write_allowed(tmpdirs[1], "Foo", ["T1.1", "T2.1"])
    m = fp.read_allowed_variant_map(tmpdirs[1])
    assert m["T1.1"] == m["T2.1"] == ["T1.1", "T2.1"]
    assert "ENSMUSTDECOY.1" not in m


def test_cds_coordinates_locates_the_cds(tmp_path):
    (tmp_path / "cdna.fa").write_text(f">T1.1 cdna\n{CDNA}\n")
    (tmp_path / "cds.fa").write_text(f">T1.1 cds\n{CDNA[60:160]}\n")
    coords = fp.cds_coordinates(["T1.1"], str(tmp_path / "cds.fa"),
                                str(tmp_path / "cdna.fa"))
    assert coords["T1.1"][1:] == (60, 160)


def _coords(tmp_path, cds_seq, cdna_seq=CDNA):
    (tmp_path / "cdna.fa").write_text(f">T1.1 cdna\n{cdna_seq}\n")
    (tmp_path / "cds.fa").write_text(f">T1.1 cds\n{cds_seq}\n")
    return fp.cds_coordinates(["T1.1"], str(tmp_path / "cds.fa"),
                              str(tmp_path / "cdna.fa"))


def test_n_padded_cds_is_located_not_discarded(tmp_path):
    """Trbc2/Mast3: Ensembl pads the CDS of a 5'-incomplete transcript with N to
    keep it in frame, so a plain substring search fails and every probe for the
    gene used to be dropped as unclassified."""
    assert _coords(tmp_path, "NN" + CDNA[62:160])["T1.1"][1:] == (60, 160)


def test_padding_before_the_transcript_start_is_clamped(tmp_path):
    """A CDS starting at base 0 with padding would begin before the transcript;
    clamping to 0 says 'no 5'UTR', which is right for a model starting mid-CDS.
    This is Trbc2's real geometry."""
    assert _coords(tmp_path, "N" + CDNA[0:160])["T1.1"][1:] == (0, 160)


def test_trailing_padding_is_handled(tmp_path):
    assert _coords(tmp_path, CDNA[60:158] + "NN")["T1.1"][1:] == (60, 160)


def test_cds_genuinely_absent_is_still_omitted(tmp_path):
    assert _coords(tmp_path, "GGGGCCCCGGGGCCCC" * 4) == {}


def test_all_n_cds_is_omitted(tmp_path):
    assert _coords(tmp_path, "N" * 30) == {}


def test_locate_cds_leaves_a_normal_cds_alone(tmp_path):
    """The fast path must be untouched for a complete annotation."""
    assert fp.locate_cds(CDNA, CDNA[60:160]) == (60, 160)
    assert fp.find_regions(CDNA, CDNA[60:160]) == (60, 160)


def _run(tmpdirs, monkeypatch, variants, coords, positions, targets,
         binding=("CDS", "3'UTR")):
    monkeypatch.setattr(config, "binding_regions", list(binding))
    monkeypatch.setattr(fp, "read_allowed_variant_map", lambda td: variants)
    monkeypatch.setattr(fp, "cds_coordinates", lambda ids, *a, **k: coords)
    n = len(targets)
    finals = ([[f"padlock{j}" for j in range(n)]], [[50.0] * n],
              [list(positions)], [list(targets)])
    return fp.selectprobes(100, finals, [">T1.1 cdna"], 20, tmpdirs)


def test_classified_from_header_and_targetpos(tmpdirs, monkeypatch):
    """No alignment: a probe at 100 is CDS because targetpos says so, and the
    probe at 0 is 5'UTR and therefore dropped."""
    positions = [0, 100, 170]
    targets = [CDNA[p:p + TARGET_LEN] for p in positions]
    out = _run(tmpdirs, monkeypatch, {"T1.1": ["T1.1"]},
               {"T1.1": (CDNA, *CDS_A)}, positions, targets)
    assert out[4][0] == [["CDS"], ["3'UTR"]]   # the 5'UTR probe is gone
    assert len(out[0][0]) == 2


def test_accepted_if_allowed_in_any_allowed_variant(tmpdirs, monkeypatch):
    """A probe that is 5'UTR in the design transcript but CDS in another allowed
    variant must survive, with both regions reported."""
    target = CDNA[0:TARGET_LEN]                      # 5'UTR of A, CDS of B
    coords = {"T1.1": (CDNA, *CDS_A), "T2.1": (CDNA, *CDS_B)}
    out = _run(tmpdirs, monkeypatch, {"T1.1": ["T1.1", "T2.1"]}, coords,
               [0], [target])
    assert len(out[0][0]) == 1, "probe should be kept via the other variant"
    assert out[4][0][0] == ["5'UTR", "CDS"]          # union across isoforms


def test_dropped_when_no_allowed_variant_permits_it(tmpdirs, monkeypatch):
    """Same probe, but now both allowed variants agree it is 5'UTR."""
    target = CDNA[0:TARGET_LEN]
    coords = {"T1.1": (CDNA, *CDS_A), "T2.1": (CDNA, 70, 170)}
    out = _run(tmpdirs, monkeypatch, {"T1.1": ["T1.1", "T2.1"]}, coords,
               [0], [target])
    assert len(out[0][0]) == 0


def test_probe_absent_from_an_isoform_contributes_nothing(tmpdirs, monkeypatch):
    coords = {"T1.1": (CDNA, *CDS_A), "T2.1": ("GATC" * 60, 0, 40)}
    out = _run(tmpdirs, monkeypatch, {"T1.1": ["T1.1", "T2.1"]}, coords,
               [100], [CDNA[100:100 + TARGET_LEN]])
    assert out[4][0] == [["CDS"]]


def test_no_usable_cds_anywhere_is_logged_not_silent(tmpdirs, monkeypatch):
    out = _run(tmpdirs, monkeypatch, {"T1.1": ["T1.1"]}, {}, [100],
               [CDNA[100:100 + TARGET_LEN]])
    assert len(out[0][0]) == 0
    log = open(createoutput.logpath(tmpdirs)).read()
    assert "no usable CDS coordinates for T1.1" in log
    assert "every candidate will be dropped as unclassified" in log


def test_gene_with_no_surviving_probe_is_emptied_consistently(tmpdirs, monkeypatch):
    """Returning candidates alongside an empty region list made writeprobefile
    raise IndexError, which is how a crashed gene came to look like an empty
    output file."""
    out = _run(tmpdirs, monkeypatch, {"T1.1": ["T1.1"]}, {}, [100],
               [CDNA[100:100 + TARGET_LEN]])
    probes, Tm, targetpos, targets, regions = out
    assert probes[0] == Tm[0] == targetpos[0] == targets[0] == regions[0] == []
