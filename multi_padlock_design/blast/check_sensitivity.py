#!/usr/bin/env python3
"""Check whether probe targets actually bind the transcripts they are meant to.

The mirror image of check_specificity.py. That script asks whether a target
binds something it shouldn't; this one asks whether it binds what it should,
using the same BLAST run, the same arm geometry and the same melting
temperature model -- only the hits it looks at and the sense of the verdict
differ.

A hit counts as detected under exactly the rule check_specificity uses to call
an off-target hit dangerous, because it is the same physical question. For
STARBARseq the padlock and the primer are separate oligos that hybridize
independently to the RNA, and both must be bound for rolling circle
amplification to happen, so BOTH arms have to clear their own cutoff (an AND
gate on two independent DNA/RNA duplex Tms). For BARseq the single padlock must
bind on both sides of a ligatable junction.

The cutoffs default to the *screening* floors in config
(snail_screen_tm_padlock / snail_screen_tm_primer, 47/43 C), not the
specificity cutoffs (37 C). The question here is "is this a good on-target
arm", not "could an off-target arm hold on at all".

This is worth running because targets are not always drawn from a real
transcript: a gene whose variants only agree in patches is designed against a
ClustalW consensus, so a window can span two conserved blocks and match no
actual molecule. It also reports isoform coverage -- how many of the gene's
transcripts each probe pair would fire on.
"""
import argparse
import shutil
import subprocess
import tempfile
from collections import Counter
from pathlib import Path

import pandas as pd

try:
    import multi_padlock_design.config as config
except ModuleNotFoundError:
    from multi_padlock_design import config

from multi_padlock_design.blast import readblast
from multi_padlock_design.blast.check_specificity import (
    BLAST_COLUMNS,
    _arm_tm,
    _find_blastn,
    build_transcript_to_gene,
)
from multi_padlock_design.blast.readblast import (
    MODES,
    has_gap_or_mismatch,
    split_arms,
)
from multi_padlock_design.io.gene_utils import resolve_to_reference_symbols


def arm_tms(qseq, sseq, qstart, mode, ligation_site=None, padlock_len=None):
    """Predicted Tm of each arm of one hit, as (padlock, primer) for
    STARBARseq or (left, right) for BARseq.

    An arm the alignment doesn't reach is None -- it isn't binding. For BARseq
    a gap or mismatch within 3bp of the junction blocks ligation, which stops
    the probe firing at all, so both arms are reported as None.
    """
    if mode == "STARBARseq":
        padlock_q, padlock_s, primer_q, primer_s = readblast.split_snail_arms(
            qseq, sseq, qstart, padlock_len
        )
        return (
            readblast.snail_arm_tm(padlock_q, padlock_s),
            readblast.snail_arm_tm(primer_q, primer_s),
        )

    if has_gap_or_mismatch(qseq, sseq, ligation_site, qstart):
        return None, None
    q_left, q_right, s_left, s_right = split_arms(qseq, sseq, ligation_site, qstart)
    return _arm_tm(q_left, s_left), _arm_tm(q_right, s_right)


def probe_binds(tms, tm_cutoff, tm_cutoff_primer):
    """AND gate: every arm must be reached by the alignment and clear its cutoff."""
    first, second = tms
    if first is None or second is None:
        return False
    return first >= tm_cutoff and second >= tm_cutoff_primer


def check_sensitivity(
    probes_csv, out_csv=None, limit=None, keep_tmp=False,
    mode="STARBARseq", arm_len=None, padlock_len=None,
    tm_cutoff=None, tm_cutoff_primer=None, min_transcripts=1,
):
    """
    For every unique target in probes_csv, BLAST it against the configured
    transcriptome and report how many of its *own* gene's transcripts the probe
    pair would actually fire on.

    A target is sensitive when it detects at least min_transcripts of them.
    Writes a CSV and returns it as a DataFrame.
    """
    if mode not in MODES:
        raise ValueError(f"mode must be one of {MODES}, got {mode!r}")
    if tm_cutoff is None:
        tm_cutoff = config.snail_screen_tm_padlock
    if tm_cutoff_primer is None:
        tm_cutoff_primer = config.snail_screen_tm_primer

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
        out_csv = probes_csv.parent / f"sensitivity_{mode.lower()}{suffix}.csv"
    out_csv = Path(out_csv)

    print(f"Mode: {mode} (padlock >= {tm_cutoff} C, primer >= {tm_cutoff_primer} C)")
    print(f"Building transcript->gene map from {config.cdna_file}")
    transcript_to_gene = build_transcript_to_gene(config.cdna_file)

    # The panel may use an older symbol than the reference; an unresolved name
    # would look like zero detection rather than a naming problem.
    resolved, unresolved = resolve_to_reference_symbols(
        unique_df["gene"], set(transcript_to_gene.values())
    )
    renamed = {k: v for k, v in resolved.items() if k != v}
    if renamed:
        print(f"Resolved {len(renamed)} renamed symbol(s): {renamed}")
    if unresolved:
        print(f"WARNING: {len(unresolved)} gene(s) absent from the reference, so "
              f"none of their transcripts can be found: {unresolved}")
    unique_df["reference_gene"] = unique_df["gene"].map(resolved)

    # how many transcripts each gene has in the database at all
    transcripts_per_gene = Counter(transcript_to_gene.values())

    blastn = _find_blastn()
    db_path = str(
        Path(config.BASE_DIR) / config.reference_transcriptome
        / f"{config.species}.transcriptome"
    )
    tmp_dir = Path(
        tempfile.mkdtemp(prefix="sensitivity_", dir=config.probe_output_root)
    )
    print(f"Working in temp folder {tmp_dir} ({len(unique_df)} targets)")
    query_fasta = tmp_dir / "targets.fasta"
    blast_out = tmp_dir / "targets_blast.csv"

    with open(query_fasta, "w") as f:
        for idx, target in zip(unique_df.index, unique_df["target"]):
            f.write(f">{idx}\n{target}\n")

    try:
        subprocess.run(
            [blastn, "-query", str(query_fasta), "-db", db_path,
             "-outfmt", "10 std qseq sseq", "-out", str(blast_out),
             "-word_size", "7", "-strand", "plus"],
            check=True,
        )
        try:
            hits = pd.read_csv(blast_out, header=None, names=BLAST_COLUMNS,
                               dtype={"qseqid": str, "sseqid": str})
        except pd.errors.EmptyDataError:
            hits = pd.DataFrame(columns=BLAST_COLUMNS)
    finally:
        if keep_tmp:
            print(f"Kept temp folder: {tmp_dir}")
        else:
            shutil.rmtree(tmp_dir, ignore_errors=True)

    hits["hit_gene"] = hits["sseqid"].map(transcript_to_gene)
    own_gene_by_query = {
        str(idx): g for idx, g in zip(unique_df.index, unique_df["reference_gene"])
    }
    hits["own_gene"] = hits["qseqid"].map(own_gene_by_query)
    # the mirror of check_specificity: keep the SAME-gene hits
    ontarget = hits[hits["hit_gene"].notna() & (hits["hit_gene"] == hits["own_gene"])]

    target_len_by_query = {
        str(idx): len(t) for idx, t in zip(unique_df.index, unique_df["target"])
    }

    detected = {}   # qseqid -> set of transcripts the probe pair would fire on
    best_tms = {}   # qseqid -> (padlock, primer) of the strongest binding
    for row in ontarget.itertuples():
        if mode == "BARseq":
            arm = (arm_len if arm_len is not None
                   else target_len_by_query[row.qseqid] // 2)
            ligation_site = arm + 1
        else:
            ligation_site = None
        tms = arm_tms(row.qseq, row.sseq, row.qstart, mode,
                      ligation_site=ligation_site, padlock_len=padlock_len)
        binds = probe_binds(tms, tm_cutoff, tm_cutoff_primer)
        if binds:
            detected.setdefault(row.qseqid, set()).add(row.sseqid)
        if None in tms:
            # the alignment covers only one arm, so there is no arm pair to
            # report -- ranking it would let a partial hit outscore a real one
            continue
        # report the strongest transcript, preferring one the probe binds over
        # one it merely aligns to, then the stronger limiting arm
        rank = (binds, min(tms))
        if row.qseqid not in best_tms or rank > best_tms[row.qseqid][0]:
            best_tms[row.qseqid] = (rank, tms)

    result = unique_df.copy()
    qids = [str(i) for i in unique_df.index]
    result["n_transcripts"] = [
        transcripts_per_gene.get(g, 0) for g in unique_df["reference_gene"]
    ]
    result["n_detected"] = [len(detected.get(q, ())) for q in qids]
    result["fraction_detected"] = [
        (d / n if n else 0.0)
        for d, n in zip(result["n_detected"], result["n_transcripts"])
    ]
    result["tm_padlock"] = [
        None if q not in best_tms else best_tms[q][1][0] for q in qids
    ]
    result["tm_primer"] = [
        None if q not in best_tms else best_tms[q][1][1] for q in qids
    ]
    result["sensitivity"] = result["n_detected"] >= min_transcripts

    for q, gene in zip(qids, unique_df["gene"]):
        if q not in detected:
            print(f"Warning: no transcript of {gene} is bound by "
                  f"{unique_df.loc[int(q), 'target']}")

    result.to_csv(out_csv, index=False)
    print(f"Wrote {len(result)} rows to {out_csv} "
          f"({int(result['sensitivity'].sum())} sensitive, "
          f"median isoform coverage {result['fraction_detected'].median():.0%})")
    return result


def main():
    ap = argparse.ArgumentParser(
        description="Check that probe targets bind their own gene's transcripts, "
                    "using the Tm model matched to the probe chemistry."
    )
    ap.add_argument("probes_csv",
                    help="Path to a probes_df.csv (needs 'gene' and 'target' columns).")
    ap.add_argument("--mode", choices=MODES, default=None,
                    help="Probe chemistry (default: config.mode). 'STARBARseq': both "
                         "SNAIL arms must clear their DNA/RNA Tm cutoff. 'BARseq': "
                         "both padlock arms must bind across a ligatable junction.")
    ap.add_argument("--out", default=None,
                    help="Output CSV (default: "
                         "<probes_csv dir>/sensitivity_<mode>.csv).")
    ap.add_argument("--limit", type=int, default=None,
                    help="Only check the first N unique targets (for testing).")
    ap.add_argument("--keep-tmp", action="store_true",
                    help="Don't delete the temp BLAST working folder.")
    ap.add_argument("--arm-len", type=int, default=None,
                    help="BARseq mode only: padlock arm length "
                         "(default: half the target).")
    ap.add_argument("--padlock-len", type=int, default=None,
                    help="STARBARseq mode only: padlock target-binding arm length "
                         f"(default: config.snail_padlock_len = "
                         f"{config.snail_padlock_len}).")
    ap.add_argument("--tm-cutoff", type=float, default=None,
                    help="Minimum Tm for the padlock arm in deg C "
                         f"(default: config.snail_screen_tm_padlock = "
                         f"{config.snail_screen_tm_padlock}).")
    ap.add_argument("--tm-cutoff-primer", type=float, default=None,
                    help="Minimum Tm for the primer arm in deg C "
                         f"(default: config.snail_screen_tm_primer = "
                         f"{config.snail_screen_tm_primer}).")
    ap.add_argument("--min-transcripts", type=int, default=1,
                    help="How many of the gene's transcripts a target must bind to "
                         "count as sensitive (default: 1).")
    args = ap.parse_args()

    check_sensitivity(
        args.probes_csv, out_csv=args.out, limit=args.limit, keep_tmp=args.keep_tmp,
        mode=args.mode or config.mode, arm_len=args.arm_len,
        padlock_len=args.padlock_len, tm_cutoff=args.tm_cutoff,
        tm_cutoff_primer=args.tm_cutoff_primer, min_transcripts=args.min_transcripts,
    )


if __name__ == "__main__":
    main()
