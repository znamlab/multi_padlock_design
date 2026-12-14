#!/usr/bin/env python3
"""Check BLAST specificity of unique probe targets against the transcriptome.

Judges each off-target BLAST hit by predicted melting temperature (Tm), not
a blanket %identity/length filter, so a hit only counts against a probe if
it could plausibly out-compete the real target for binding. The arm
geometry and combination rule depend on the probe chemistry:

BARseq (standard ligated padlock probes): the probe is one continuous
40bp-target duplex, ligated at a single junction in the middle
(arm_len + 1). A gap or mismatch within 3bp of that junction blocks
ligation there regardless of how well the rest of the probe binds, so that
hit isn't a threat (the same shortcut readblast.readblastout takes). Both
halves have to bind simultaneously for ligation to happen, so a hit is only
dangerous if *every* arm it covers clears the Tm cutoff.

STARBARseq (SNAIL/STARmap probes): there is no ligation at the target
site. Per multi_padlock_design.snail_probes.makesnails.assemble_probes, the
padlock and primer are two separate oligos that each independently
hybridize to their own stretch of the same 40bp target --
target_seq = revcomp(target[0:22]) for the padlock and
revcomp(target[23:]) for the primer, with the base at position 23 left
deliberately unpaired (a 1-base gap between the two arms). Because the two
oligos act independently, a junction-adjacent mismatch doesn't protect
against anything and is not checked. Both oligos still have to be bound for
a hit to produce signal (the padlock circularizes on the primer's overlap
and the primer seeds the RCA), so a hit is dangerous only if *both* arms
clear the Tm cutoff. These arms are DNA on RNA, so they are scored with
RNA/DNA nearest-neighbour values under config.snail_tm_conditions, unlike
BARseq's DNA/DNA duplex.
"""
import argparse
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import pandas as pd

try:
    import multi_padlock_design.config as config
except ModuleNotFoundError:
    from multi_padlock_design import config

from multi_padlock_design.blast.readblast import (
    MODES,
    calc_tm_NN,
    fill_gaps,
    has_gap_or_mismatch,
    snail_hit_is_dangerous,
    split_arms,
)
from multi_padlock_design.io.gene_utils import resolve_to_reference_symbols

BLAST_COLUMNS = [
    "qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
    "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qseq", "sseq",
]

GENE_SYMBOL_RE = re.compile(r"gene_symbol:(\S+)")


def _find_blastn():
    """Locate the blastn binary, loading the BLAST+ module if it isn't already on PATH."""
    path = shutil.which("blastn")
    if path:
        return path
    result = subprocess.run(
        ["bash", "-lc", "module load BLAST+ >/dev/null 2>&1; command -v blastn"],
        capture_output=True, text=True,
    )
    path = result.stdout.strip()
    if not path:
        raise RuntimeError("blastn not found on PATH; run `module load BLAST+` first")
    return path


def build_transcript_to_gene(cdna_fasta):
    """Parse an Ensembl cdna FASTA's headers into a {transcript_id: gene_symbol} dict."""
    mapping = {}
    with open(cdna_fasta) as f:
        for line in f:
            if not line.startswith(">"):
                continue
            transcript_id = line[1:].split(" ", 1)[0]
            match = GENE_SYMBOL_RE.search(line)
            if match:
                mapping[transcript_id] = match.group(1)
    return mapping


def _arm_tm(q_seg, s_seg):
    """Tm of one arm, or None if the alignment barely touches it."""
    q_seg, s_seg = q_seg.strip(), s_seg.strip()
    if len(q_seg) < 2:
        return None
    q_seg, s_seg = fill_gaps(q_seg, s_seg)
    return calc_tm_NN(seq=q_seg, cseq=s_seg)


def hit_is_dangerous(
    qseq,
    sseq,
    qstart,
    mode,
    tm_cutoff,
    ligation_site=None,
    padlock_len=None,
    tm_cutoff_primer=None,
):
    """
    Decide whether one BLAST hit is a plausible off-target binding risk.

    qseq/sseq are the aligned (possibly gapped) query/subject substrings
    from this BLAST hit; qstart is where that alignment begins in the
    original probe target (BLAST's 1-based qstart column).

    mode == "BARseq": split at the ligation junction (split_arms using
    ligation_site) and require ALL arms the alignment covers to clear
    tm_cutoff (min) -- both halves must bind simultaneously for ligation.
    A gap/mismatch within 3bp of ligation_site short-circuits this to
    "not dangerous", matching readblast.readblastout. DNA/DNA duplex.

    mode == "STARBARseq": delegates to readblast.snail_hit_is_dangerous --
    split into the SNAIL padlock/primer arms and require BOTH to clear
    their cutoff (tm_cutoff for the padlock, tm_cutoff_primer for the
    primer, defaulting to tm_cutoff), scored as a DNA/RNA hybrid. The two
    oligos bind independently but both are needed for signal.
    """
    if mode == "STARBARseq":
        return snail_hit_is_dangerous(
            qseq,
            sseq,
            qstart,
            padlock_len=padlock_len,
            tm_cutoff_padlock=tm_cutoff,
            tm_cutoff_primer=(
                tm_cutoff if tm_cutoff_primer is None else tm_cutoff_primer
            ),
        )

    if has_gap_or_mismatch(qseq, sseq, ligation_site, qstart):
        return False
    q_left, q_right, s_left, s_right = split_arms(qseq, sseq, ligation_site, qstart)
    segments = ((q_left, s_left), (q_right, s_right))

    tms = [tm for tm in (_arm_tm(q, s) for q, s in segments) if tm is not None]
    if not tms:
        # Alignment doesn't cover enough of either arm to say anything --
        # can't call it a stable competing duplex.
        return False

    return min(tms) >= tm_cutoff


def check_specificity(
    probes_csv, out_csv=None, limit=None, keep_tmp=False,
    mode="BARseq", arm_len=None, padlock_len=None, tm_cutoff=None,
    tm_cutoff_primer=None,
):
    """
    For every unique target sequence in probes_csv, BLAST it against the
    configured transcriptome and record whether any off-target hit (a hit
    to a gene other than the probe's own, per config.cdna_file's
    `gene_symbol:` headers) is a real competing risk under the Tm-based
    model for the given probe chemistry (see hit_is_dangerous).

    Writes a (gene, target, specificity) CSV to out_csv and returns it as a
    DataFrame.
    """
    if mode not in MODES:
        raise ValueError(f"mode must be one of {MODES}, got {mode!r}")
    # Cutoffs left unset come from config, the same values probe design uses.
    # An explicit tm_cutoff with no tm_cutoff_primer applies to both SNAIL arms.
    if tm_cutoff is None:
        if mode == "BARseq":
            tm_cutoff = config.barseq_tm_cutoff
        else:
            tm_cutoff = config.snail_tm_cutoff_padlock
            if tm_cutoff_primer is None:
                tm_cutoff_primer = config.snail_tm_cutoff_primer

    probes_csv = Path(probes_csv)
    probes_df = pd.read_csv(probes_csv)

    unique_df = (
        probes_df[["gene", "target"]]
        .drop_duplicates(subset="target")
        .reset_index(drop=True)
    )
    if limit is not None:
        unique_df = unique_df.iloc[:limit].reset_index(drop=True)

    if out_csv is None:
        suffix = f"_test{limit}" if limit is not None else ""
        out_csv = probes_csv.parent / f"specificity_{mode.lower()}{suffix}.csv"
    out_csv = Path(out_csv)

    if mode == "BARseq":
        print(f"Mode: {mode} (tm_cutoff={tm_cutoff})")
    else:
        primer = tm_cutoff if tm_cutoff_primer is None else tm_cutoff_primer
        print(
            f"Mode: {mode} (padlock tm_cutoff={tm_cutoff}, "
            f"primer tm_cutoff={primer})"
        )
    print(f"Building transcript->gene map from {config.cdna_file}")
    transcript_to_gene = build_transcript_to_gene(config.cdna_file)

    # The panel may use an older symbol than the reference (Ctgf vs Ccn2). Left
    # as it is, a probe's own transcripts would not be recognised as its own
    # and would be scored as off-targets, so every probe of a renamed gene
    # would be reported as non-specific.
    resolved, unresolved = resolve_to_reference_symbols(
        unique_df["gene"], set(transcript_to_gene.values())
    )
    renamed = {k: v for k, v in resolved.items() if k != v}
    if renamed:
        print(f"Resolved {len(renamed)} renamed symbol(s): {renamed}")
    if unresolved:
        print(
            f"WARNING: {len(unresolved)} gene(s) absent from the reference, so "
            f"hits to their own transcripts cannot be told apart from "
            f"off-targets and their probes will be reported as non-specific: "
            f"{unresolved}"
        )
    # an unresolved gene keeps its own name, which matches no reference symbol
    reference_gene = [resolved.get(gene, gene) for gene in unique_df["gene"]]

    blastn = _find_blastn()
    db_path = str(
        Path(config.BASE_DIR) / config.reference_transcriptome / f"{config.species}.transcriptome"
    )

    tmp_dir = Path(tempfile.mkdtemp(prefix="specificity_", dir=config.probe_output_root))
    print(f"Working in temp folder {tmp_dir} ({len(unique_df)} targets)")
    query_fasta = tmp_dir / "targets.fasta"
    blast_out = tmp_dir / "targets_blast.csv"

    with open(query_fasta, "w") as f:
        for idx, target in zip(unique_df.index, unique_df["target"]):
            f.write(f">{idx}\n{target}\n")

    try:
        subprocess.run(
            [
                blastn,
                "-query", str(query_fasta),
                "-db", db_path,
                "-outfmt", "10 std qseq sseq",
                "-out", str(blast_out),
                "-word_size", "7",
                "-strand", "plus",
            ],
            check=True,
        )

        try:
            hits = pd.read_csv(
                blast_out, header=None, names=BLAST_COLUMNS,
                dtype={"qseqid": str, "sseqid": str},
            )
        except pd.errors.EmptyDataError:
            hits = pd.DataFrame(columns=BLAST_COLUMNS)
    finally:
        if keep_tmp:
            print(f"Kept temp folder: {tmp_dir}")
        else:
            shutil.rmtree(tmp_dir, ignore_errors=True)

    # Any hit at all counts as "found" for the no-hits warning below, even
    # before we know which gene it belongs to.
    hit_queries = set(hits["qseqid"])

    hits["hit_gene"] = hits["sseqid"].map(transcript_to_gene)
    unmapped = hits[hits["hit_gene"].isna()]
    if not unmapped.empty:
        print(
            f"Warning: {unmapped['sseqid'].nunique()} BLAST subject id(s) not found "
            f"in cdna_file headers, e.g. {unmapped['sseqid'].unique()[:5].tolist()}"
        )
    hits = hits[hits["hit_gene"].notna()]

    target_len_by_query = {
        str(idx): len(target) for idx, target in zip(unique_df.index, unique_df["target"])
    }
    # keyed by the symbol the reference uses, which is what hit_gene holds
    target_gene_by_query = {
        str(idx): gene for idx, gene in zip(unique_df.index, reference_gene)
    }

    # Same-gene hits are the intended target, never a specificity risk --
    # only score hits to a different gene against the Tm model.
    hits["own_gene"] = hits["qseqid"].map(target_gene_by_query)
    offtarget_hits = hits[hits["hit_gene"] != hits["own_gene"]]

    dangerous_queries = set()
    for row in offtarget_hits.itertuples():
        if mode == "BARseq":
            target_len = target_len_by_query[row.qseqid]
            arm = arm_len if arm_len is not None else target_len // 2
            ligation_site = arm + 1
        else:
            ligation_site = None
        if hit_is_dangerous(
            row.qseq, row.sseq, row.qstart, mode, tm_cutoff,
            ligation_site=ligation_site, padlock_len=padlock_len,
            tm_cutoff_primer=tm_cutoff_primer,
        ):
            dangerous_queries.add(row.qseqid)

    specificity = []
    for idx, gene in zip(unique_df.index, unique_df["gene"]):
        qid = str(idx)
        if qid not in hit_queries:
            print(f"Warning: no BLAST hits for {gene} ({unique_df.loc[idx, 'target']})")
            specificity.append(False)
        else:
            specificity.append(qid not in dangerous_queries)

    result = unique_df.copy()
    result["specificity"] = specificity
    result.to_csv(out_csv, index=False)
    print(
        f"Wrote {len(result)} rows to {out_csv} "
        f"({result['specificity'].sum()} specific)"
    )
    return result


def main():
    ap = argparse.ArgumentParser(
        description="Check probe target specificity via BLAST, using a Tm-based model matched to the probe chemistry."
    )
    ap.add_argument("probes_csv", help="Path to a probes_df.csv (needs 'gene' and 'target' columns).")
    ap.add_argument(
        "--mode", choices=MODES, required=True,
        help=(
            "Probe chemistry. 'BARseq': ligated padlock probes, split at the "
            "middle ligation junction -- a junction-adjacent mismatch blocks an "
            "off-target on its own, and otherwise BOTH arms must clear the Tm "
            "cutoff to count as dangerous. 'STARBARseq': SNAIL/STARmap "
            "padlock+primer pairs with no ligation at the target site, split "
            "per makesnails.py's target[0:padlock_len] / target[padlock_len+1:] "
            "geometry and scored as DNA/RNA -- the junction is not checked, and "
            "BOTH arms must clear their Tm cutoff to count as dangerous, since "
            "both oligos have to be bound to produce signal."
        ),
    )
    ap.add_argument(
        "--out", default=None,
        help="Output CSV path (default: <probes_csv dir>/specificity_<mode>.csv).",
    )
    ap.add_argument(
        "--limit", type=int, default=None,
        help="Only check the first N unique targets (for testing).",
    )
    ap.add_argument(
        "--keep-tmp", action="store_true",
        help="Don't delete the temp BLAST working folder.",
    )
    ap.add_argument(
        "--arm-len", type=int, default=None,
        help="BARseq mode only: padlock arm length in nt, split at arm_len + 1 "
        "(default: half the target length).",
    )
    ap.add_argument(
        "--padlock-len", type=int, default=config.snail_padlock_len,
        help="STARBARseq mode only: length of the padlock's target-binding arm "
        "(target[0:padlock_len]); the primer arm is target[padlock_len + 1:], "
        "leaving a 1-base gap, matching makesnails.assemble_probes (default: 22).",
    )
    ap.add_argument(
        "--tm-cutoff", type=float, default=None,
        help="Minimum predicted duplex Tm in deg C for an arm to be considered "
        "stable enough to bind (default: config.barseq_tm_cutoff = "
        f"{config.barseq_tm_cutoff} in BARseq mode, config.snail_tm_cutoff_padlock "
        f"= {config.snail_tm_cutoff_padlock} in STARBARseq mode).",
    )
    ap.add_argument(
        "--tm-cutoff-primer", type=float, default=None,
        help="STARBARseq mode only: separate cutoff for the primer arm "
        "(default: same as --tm-cutoff if that is given, otherwise "
        f"config.snail_tm_cutoff_primer = {config.snail_tm_cutoff_primer}).",
    )
    args = ap.parse_args()

    check_specificity(
        args.probes_csv, out_csv=args.out, limit=args.limit, keep_tmp=args.keep_tmp,
        mode=args.mode, arm_len=args.arm_len, padlock_len=args.padlock_len,
        tm_cutoff=args.tm_cutoff, tm_cutoff_primer=args.tm_cutoff_primer,
    )


if __name__ == "__main__":
    main()
