import os
from pathlib import Path

BASE_DIR = os.path.abspath("/nemo/lab/znamenskiyp/home/shared/resources/")
# Resolve the repository root by walking up from this config module.

REPO_ROOT = Path(__file__).resolve().parent.parent
# Directory to save split input files into
# e.g., an input file "Olfrs.fa" will be split into:
#   /nemo/lab/znamenskiyp/scratch/Olfrs/<gene>.fasta
# split_input = Path("/nemo/lab/znamenskiyp/scratch")
split_input = REPO_ROOT / "output"

# Directory that stores per-job probe design outputs
probe_output_root = Path("/nemo/lab/znamenskiyp/scratch")
#probe_output_root = REPO_ROOT / "output"

# maximum number of processes for parallel ClustalW
max_MSA_processes = 32
# maximum number of processes for parallel Blast
max_Blast_processes = 32

# Database to use for BLAST specificity checking
reference_transcriptome = "ensembl"
species = "mouse"

# Refseq database naming convention
fasta_filenum_refseq = 3  # Change this for different species, 3 for mouse
fasta_pre_suffix_refseq = ("mouse.", ".rna.fna")

# Ensembl database filenames
# cds_file = r"Mus_musculus.GRCm39.cds.all.fa"
# cdna_file = r"Mus_musculus.GRCm39.cdna.all.fa"
cds_file = os.path.join(
    BASE_DIR, reference_transcriptome, r"Mus_musculus.GRCm39.release-115.cds.all.fa"
)
cdna_file = os.path.join(
    BASE_DIR, reference_transcriptome, r"Mus_musculus.GRCm39.release-115.cdna.all.fa"
)
gencode_file = os.path.join(BASE_DIR, "gencode", r"gencode.vM38.basic.annotation.gtf")

# Which transcripts of a gene are considered when collecting its variants
# (io/retrieveseq.load_gencode). Only transcripts carrying this GENCODE tag are
# kept:
#   "basic"             - GENCODE Basic
#   "GENCODE_Primary"   - GENCODE Primary
#   "Ensembl_canonical" - Ensembl canonical
#   None                - no tag filter, every transcript in gencode_file
# Note gencode_file above is the *basic* annotation, in which all 127867
# transcripts already carry "basic", and
# GENCODE_Primary and Ensembl_canonical select the same 72108 of them. Point
# gencode_file at the comprehensive GTF if you need anything broader than Basic.
gencode_transcript_tag = "GENCODE_Primary"

# When no variant of a gene carries gencode_transcript_tag, widen the tag for
# that gene alone (Ensembl_canonical -> GENCODE_Primary -> basic) instead of
# leaving it with no variants and no probes. 6167 of the 78275 genes in the
# basic GTF have no GENCODE_Primary transcript, so with fallback disabled they
# are silently dropped. Either way the outcome is logged per gene.
gencode_tag_fallback = True

# cds_file = os.path.join(
#     BASE_DIR, reference_transcriptome, r"Homo_sapiens.GRCh38.release-115.cds.all.fa"
# )
# cdna_file = os.path.join(
#     BASE_DIR, reference_transcriptome, r"Homo_sapiens.GRCh38.release-115.cdna.all.fa"
# )
# gencode_file = os.path.join(BASE_DIR, "gencode", r"gencode.v49.basic.annotation.gtf")
# extra_files = [r"olfr_transcripts.fa"]

# Aggregated BLAST file
blast_db_file = os.path.join(
    BASE_DIR, reference_transcriptome, f"{species}.selected.fasta"
)

# mRNA regions to target for probe binding
binding_regions = ["CDS", "3'UTR"]
# Use melting temperature for BLAST specificity checking
specificity_by_tm = True

# Probe chemistry. This selects the model used to judge BLAST hits:
#   "BARseq"     - one padlock, ligated on the target at the middle junction.
#                  DNA/DNA duplex; a hit is only a risk if both arms bind AND
#                  the junction is clean enough to ligate.
#   "STARBARseq" - SNAIL/STARmap padlock + primer. Two DNA oligos hybridizing
#                  independently to an RNA target, no ligation on the target,
#                  so a hit is a risk only if both oligos could bind at once.
mode = "BARseq"

# --- BARseq specificity model ---------------------------------------------
# Minimum melting temperature (deg C) of each padlock arm on an off-target
# BLAST hit for that hit to count against a target. A hit is a risk only if
# its ligation junction is clean (no gap or mismatch within 3 nt) AND both arms
# reach this Tm; raise it to tolerate weaker off-target binding, lower it to be
# stricter. The Tm is the DNA/DNA duplex of the arm with the hit, mismatches
# included, under the conditions in blast/readblast.calc_tm_NN. Only used when
# specificity_by_tm is True.
barseq_tm_cutoff = 37.0

# --- STARBARseq (SNAIL) arm geometry --------------------------------------
# The padlock and the primer bind adjacent stretches of the target, separated
# by a deliberately unpaired gap. snail_probes.makesnails.assemble_probes reads
# these to slice the target:
#   padlock target_seq = revcomp(target[0:snail_padlock_len])
#   primer  target_seq = revcomp(target[snail_padlock_len + snail_arm_gap:])
# so the target windows handed to it must be snail_target_len long.
#
# Calibrated against the published BARseq3 SNAIL probes in benchmark_data/
# (see benchmark_data/barseq3_probe_analysis.md): those use 18-25nt padlock
# arms, 19-23nt primer arms and a 1-2nt gap, i.e. roughly balanced arms, not
# the 22+1+17 split this pipeline started with. snail_padlock_len stays at 22
# because the padlock's total length is constrained by what is optimal for RCA;
# only the primer arm and the gap grow.
snail_padlock_len = 22
snail_arm_gap = 2
snail_primer_len = 22
snail_target_len = snail_padlock_len + snail_arm_gap + snail_primer_len

# --- STARBARseq candidate screening ---------------------------------------
# Minimum on-target duplex Tm for each arm, applied when choosing which target
# windows are worth BLASTing. Floors are the weakest published BARseq3 arm of
# each kind under snail_tm_conditions (padlock 47.4 C, primer 43.1 C).
# These replace the t1/t2 window in STARBARseq mode, which described a
# whole-window DNA/DNA duplex that SNAIL chemistry never forms.
snail_screen_tm_padlock = 47.0
snail_screen_tm_primer = 43.0

# --- STARBARseq specificity model -----------------------------------------
# An off-target hit only produces signal if BOTH oligos bind, so it counts as
# dangerous only when both arms clear their cutoff. Hybridization is done at
# 40 C, so an arm below these cutoffs is under half duplexed and cannot compete.
# Distinct from the screening floors above: these ask "could an off-target arm
# hold on at all", not "is this a good on-target arm".
snail_tm_cutoff_padlock = 37.0
snail_tm_cutoff_primer = 37.0
# Hybridization conditions for the DNA(probe)/RNA(target) melting temperature.
# Concentrations in mM except dnac1/dnac2 (nM, individual oligo) and fmd
# (formamide, % v/v). Note Mg is folded into the monovalent concentration as a
# Na equivalent (von Ahsen 2001) by the saltcorr=5 correction, so it is not a
# free parameter of its own.
snail_tm_conditions = {
    "dnac1": 2,
    "dnac2": 0,
    "Na": 390.77,
    "K": 0.02,
    "Tris": 0.08,
    "Mg": 0,
    "dNTPs": 0,
    "fmd": 10,
}

# Per-probe (padlock-specific) identifiers
# When enabled, each padlock within a gene carries a short identifier inserted
# between the barcode and the downstream linker, so individual probes of the same
# gene can be told apart in the readout. Applied to the final random-subset
# deliverable only (requires a per-gene probe count, i.e. "Number of probes per
# gene" must be set).
use_padlock_identifiers = False
padlock_identifier_file = os.path.join(
    REPO_ROOT, "multi_padlock_design", "barcodes", "padlock_identifiers_3bp.txt"
)
# Minimum Hamming distance defining the error-robust tier of the identifier set.
# The leading codes meeting this distance are used first; codes beyond the robust
# tier are still unique but only distance-1 (a warning is emitted when used).
padlock_identifier_min_distance = 2

# Default CLI parameters for slurm probe design submissions.
# In STARBARseq mode the target window must fit the SNAIL arm geometry, and
# tm_low/tm_high are ignored in favour of the per-arm floors above.
probe_design_defaults = {
    "species": species,
    "arm_len": 20,
    "total_len": snail_target_len if mode == "STARBARseq" else 40,
    "interval": 5,
    "tm_low": 60,
    "tm_high": 78,
    "n_probes": 100,
}

# OLFR annotation file for custom olfr probe design
# annotation_file = os.path.join(
#    BASE_DIR, "olfr_annotations", "olfr_consensus_cds_3utr_annotations.csv"
# )

# Variants to blacklist for probe design: a YAML file mapping gene symbol to the
# transcript ids to leave out of that gene's design sequence (see README,
# "Transcript Blacklist"). Off by default; uncomment and point it at your
# panel's file to use one.
# blacklist_variant_path = "/nemo/lab/znamenskiyp/home/shared/projects/colasa_MOs_panel/panels/MOs_v5_1/blacklisted_variants.yaml"
