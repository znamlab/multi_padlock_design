"""Tests for GENCODE tag filtering of a gene's transcript variants."""

import pytest

import multi_padlock_design.config as config
from multi_padlock_design.io import retrieveseq


def _row(feature, tid=None, tsl=None, *tags):
    attrs = 'gene_id "ENSMUSG01";'
    if tid:
        attrs += f' transcript_id "{tid}";'
    if tsl:
        attrs += f' transcript_support_level "{tsl}";'
    attrs += "".join(f' tag "{t}";' for t in tags)
    return "\t".join(["chr1", "HAVANA", feature, "1", "100", ".", "+", ".", attrs])


# one gene, four transcripts carrying different combinations of tags
GTF = "\n".join([
    "##description: test fixture",
    _row("gene"),
    _row("transcript", "ENSMUST01", "1",
         "basic", "GENCODE_Primary", "Ensembl_canonical"),
    _row("transcript", "ENSMUST02", "2", "basic"),
    _row("transcript", "ENSMUST03", "5", "basic", "GENCODE_Primary"),
    _row("transcript", "ENSMUST04", "3", "TAGENE"),
    # exon rows carry tags too, but must not be counted as transcripts
    _row("exon", "ENSMUST01", None, "basic"),
]) + "\n"


@pytest.fixture
def gtf(tmp_path, monkeypatch):
    path = tmp_path / "test.annotation.gtf"
    path.write_text(GTF)
    monkeypatch.setattr(config, "gencode_file", str(path))
    return path


def _ids(df):
    return sorted(df["transcript_id"])


def test_basic_tag_keeps_the_basic_transcripts(gtf):
    assert _ids(retrieveseq.load_gencode("basic")) == [
        "ENSMUST01", "ENSMUST02", "ENSMUST03"
    ]


def test_primary_tag_is_a_subset(gtf):
    assert _ids(retrieveseq.load_gencode("GENCODE_Primary")) == [
        "ENSMUST01", "ENSMUST03"
    ]


def test_canonical_tag_is_the_narrowest(gtf):
    assert _ids(retrieveseq.load_gencode("Ensembl_canonical")) == ["ENSMUST01"]


def test_none_keeps_every_transcript(gtf):
    """None must not be confused with 'argument omitted', which uses config."""
    assert _ids(retrieveseq.load_gencode(None)) == [
        "ENSMUST01", "ENSMUST02", "ENSMUST03", "ENSMUST04"
    ]


def test_default_comes_from_config(gtf, monkeypatch):
    monkeypatch.setattr(config, "gencode_transcript_tag", "Ensembl_canonical")
    assert _ids(retrieveseq.load_gencode()) == ["ENSMUST01"]


def test_exon_lines_are_ignored(gtf):
    """Only 'transcript' feature rows count, even though exons carry tags too."""
    df = retrieveseq.load_gencode("basic")
    assert len(df) == len(set(df["transcript_id"]))


def test_support_level_survives_filtering(gtf):
    df = retrieveseq.load_gencode("GENCODE_Primary")
    assert dict(zip(df["transcript_id"], df["transcript_support_level"])) == {
        "ENSMUST01": "1", "ENSMUST03": "5"
    }


def test_unknown_tag_is_rejected(gtf):
    with pytest.raises(ValueError, match="must be one of"):
        retrieveseq.load_gencode("appris_principal_1")


def test_tag_matching_nothing_raises(gtf, tmp_path, monkeypatch):
    path = tmp_path / "empty.gtf"
    path.write_text(
        'chr1\tHAVANA\ttranscript\t1\t100\t.\t+\t.\tgene_id "G"; '
        'transcript_id "T"; tag "TAGENE";\n'
    )
    monkeypatch.setattr(config, "gencode_file", str(path))
    with pytest.raises(ValueError, match="carries the tag"):
        retrieveseq.load_gencode("Ensembl_canonical")


def test_config_default_is_valid():
    assert config.gencode_transcript_tag in retrieveseq.GENCODE_TAGS


# --------------------------------------------------------------------------- #
# Per-gene fallback when no variant carries the requested tag
# --------------------------------------------------------------------------- #
# Astn2's real situation: its only Basic transcript carries no GENCODE_Primary
# tag, so requesting GENCODE_Primary left it with no variants and no probes,
# silently. 6167 of 78275 genes in the basic GTF are like this.
ASTN2_LIKE = "\n".join([
    _row("transcript", "ENSMUST00000084496.3", "1",
         "basic", "appris_principal_2", "CCDS"),
]) + "\n"


@pytest.fixture
def astn2_gtf(tmp_path, monkeypatch):
    path = tmp_path / "astn2.gtf"
    path.write_text(ASTN2_LIKE)
    monkeypatch.setattr(config, "gencode_file", str(path))
    return path


def test_fallback_widens_the_tag_for_that_gene(astn2_gtf):
    gencode = retrieveseq.load_gencode(tag=None)
    ids, used, tried = retrieveseq.select_variants(
        gencode, "ENSMUSG01", "GENCODE_Primary", fallback=True)
    assert ids == ["ENSMUST00000084496.3"]
    assert used == "basic"
    assert tried == ["GENCODE_Primary", "basic"]


def test_without_fallback_the_gene_is_left_empty(astn2_gtf):
    gencode = retrieveseq.load_gencode(tag=None)
    ids, used, tried = retrieveseq.select_variants(
        gencode, "ENSMUSG01", "GENCODE_Primary", fallback=False)
    assert ids == [] and used is None and tried == ["GENCODE_Primary"]


def test_fallback_does_not_widen_when_the_tag_is_present(gtf):
    """A gene that does have a primary transcript must not be widened."""
    gencode = retrieveseq.load_gencode(tag=None)
    ids, used, _ = retrieveseq.select_variants(
        gencode, "ENSMUSG01", "GENCODE_Primary", fallback=True)
    assert used == "GENCODE_Primary"
    assert ids == ["ENSMUST01", "ENSMUST03"]


def test_canonical_falls_back_through_primary_then_basic(gtf):
    """Breadth order is canonical -> primary -> basic."""
    gencode = retrieveseq.load_gencode(tag=None)
    ids, used, tried = retrieveseq.select_variants(
        gencode, "ENSMUSG01", "Ensembl_canonical", fallback=True)
    assert used == "Ensembl_canonical" and ids == ["ENSMUST01"]
    assert tried == ["Ensembl_canonical"]


def test_gene_absent_from_the_gtf_yields_nothing(gtf):
    gencode = retrieveseq.load_gencode(tag=None)
    assert retrieveseq.select_variants(gencode, "ENSMUSG_MISSING", "basic") == (
        [], None, [])


def test_tags_column_is_populated(gtf):
    gencode = retrieveseq.load_gencode(tag=None)
    tags = dict(zip(gencode["transcript_id"], gencode["tags"]))
    assert tags["ENSMUST01"] == frozenset(
        {"basic", "GENCODE_Primary", "Ensembl_canonical"})
    assert tags["ENSMUST04"] == frozenset({"TAGENE"})


def test_config_fallback_default_is_a_bool():
    assert isinstance(config.gencode_tag_fallback, bool)
