"""Tests for per-design-sequence BLAST filenames.

A gene whose transcript variants only agree in patches is split by retrieveseq
into several consensus blocks, and every block carries the *same* fasta header.
The BLAST filename prefix is derived from that header, so without a
disambiguating index all blocks share one set of files: screenseq overwrites
one block's windows with the next one's, parblast skips BLAST because the
output already exists, and readblast hands whichever block survived its
verdicts to all of them.

See docs/design_sequence_filename_collision.md.
"""

import os

import pytest

from multi_padlock_design.io import createoutput
from multi_padlock_design.select_probes import screenseq

# a real Ensembl cdna header, identical for every consensus block of a gene
ENSEMBL_HEADER = (
    ">ENSMUST00000115358.9 cdna chromosome:GRCm39:6:23262772:23839419:-1 "
    "gene:ENSMUSG00000030057.19 gene_biotype:protein_coding "
    "transcript_biotype:protein_coding gene_symbol:Cadps2"
)


# --------------------------------------------------------------------------- #
# Filename construction
# --------------------------------------------------------------------------- #
def test_identical_headers_get_distinct_prefixes():
    """The regression: three blocks of one gene must not share a prefix."""
    prefixes = {
        createoutput.blastinfilename("/tmp", ENSEMBL_HEADER, i) for i in range(3)
    }
    assert len(prefixes) == 3


def test_prefix_is_deterministic():
    """screenseq, parblast and readblast each rebuild the prefix independently,
    so the same (header, index) must always give the same answer."""
    a = createoutput.blastinfilename("/tmp", ENSEMBL_HEADER, 2)
    b = createoutput.blastinfilename("/tmp", ENSEMBL_HEADER, 2)
    assert a == b


def test_index_none_keeps_the_legacy_name():
    assert createoutput.blastinfilename("/tmp", ENSEMBL_HEADER).endswith("_target")


def test_gene_name_recovery_is_unchanged():
    """readblast.getcandidates recovers the gene from the basename by splitting
    on the first '.'; the index marker must not disturb that."""
    without = createoutput.blastinfilename("/tmp", ENSEMBL_HEADER)
    with_idx = createoutput.blastinfilename("/tmp", ENSEMBL_HEADER, 7)
    recover = lambda p: p.split("/")[-1].split(".")[0].split(",")[0].strip()  # noqa: E731
    assert recover(with_idx) == recover(without) == "ENSMUST00000115358"


def test_window_number_is_still_parseable():
    """readblastout derives the window index from the tail of the filename."""
    fname = createoutput.blastinfilename("/tmp", ENSEMBL_HEADER, 3)
    blast_file = fname + "_" + str(42) + "_blast.txt"
    assert int(blast_file[:-10].split("_")[-1]) - 1 == 41
    # and the paired fasta path readblastout opens
    assert blast_file[0:-10] + ".fasta" == fname + "_42.fasta"


# --------------------------------------------------------------------------- #
# Collision guard
# --------------------------------------------------------------------------- #
def _argin(dirname, index, mode="BARseq"):
    seq = "ACGTTGCAAGCTTGACCATGGATCGATCAGGTCCATGACTCAGGTA" * 3
    # t1/t2 wide open so every window is written
    return (dirname, ENSEMBL_HEADER, seq, 20, -1e9, 1e9, 46, mode, index)


def test_runscreen_writes_one_fasta_per_window(tmp_path):
    Tm, siteChopped = screenseq.runscreen(_argin(str(tmp_path), 0))
    written = [p for p in os.listdir(tmp_path) if p.endswith(".fasta")]
    assert len(written) == len(siteChopped) > 0


def test_distinct_indices_do_not_collide(tmp_path):
    """Two blocks with the same header write disjoint file sets."""
    screenseq.runscreen(_argin(str(tmp_path), 0))
    n_after_first = len(os.listdir(tmp_path))
    screenseq.runscreen(_argin(str(tmp_path), 1))  # must not raise
    assert len(os.listdir(tmp_path)) == 2 * n_after_first


def test_colliding_prefix_raises_instead_of_overwriting(tmp_path):
    """The guard: re-using an index must fail loudly, not silently overwrite."""
    screenseq.runscreen(_argin(str(tmp_path), 0))
    with pytest.raises(FileExistsError, match="share a BLAST filename prefix"):
        screenseq.runscreen(_argin(str(tmp_path), 0))
