#!/usr/bin/env python3
"""Check BLAST specificity of unique probe targets against the transcriptome."""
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


def check_specificity(
    probes_csv, out_csv=None, limit=None, keep_tmp=False,
    min_pident=90.0, min_length_frac=0.75,
):
    """
    For every unique target sequence in probes_csv, BLAST it against the
    configured transcriptome and record whether every meaningful hit maps
    back to the probe's own gene (via config.cdna_file's `gene_symbol:`
    headers).

    With -word_size 7, blastn also reports short, low-quality local
    alignments (a handful of bases at borderline identity) alongside the
    real hit for a 40bp target; these are noise, not off-targets, so hits
    are first filtered to pident >= min_pident and length >= min_length_frac
    * len(target) before checking which gene(s) they belong to.

    Writes a (gene, target, specificity) CSV to out_csv and returns it as a
    DataFrame.
    """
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
        out_csv = probes_csv.parent / f"specificity{suffix}.csv"
    out_csv = Path(out_csv)

    print(f"Building transcript->gene map from {config.cdna_file}")
    transcript_to_gene = build_transcript_to_gene(config.cdna_file)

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

    target_len_by_query = {
        str(idx): len(target) for idx, target in zip(unique_df.index, unique_df["target"])
    }
    min_length = hits["qseqid"].map(target_len_by_query) * min_length_frac
    hits = hits[(hits["pident"] >= min_pident) & (hits["length"] >= min_length)]

    hits["hit_gene"] = hits["sseqid"].map(transcript_to_gene)
    unmapped = hits[hits["hit_gene"].isna()]
    if not unmapped.empty:
        print(
            f"Warning: {unmapped['sseqid'].nunique()} BLAST subject id(s) not found "
            f"in cdna_file headers, e.g. {unmapped['sseqid'].unique()[:5].tolist()}"
        )

    hits_by_query = hits.groupby("qseqid")["hit_gene"].apply(set)

    specificity = []
    for idx, gene in zip(unique_df.index, unique_df["gene"]):
        hit_genes = hits_by_query.get(str(idx), set())
        hit_genes.discard(None)
        if not hit_genes:
            print(f"Warning: no BLAST hits for {gene} ({unique_df.loc[idx, 'target']})")
            specificity.append(False)
        else:
            specificity.append(hit_genes == {gene})

    result = unique_df.copy()
    result["specificity"] = specificity
    result.to_csv(out_csv, index=False)
    print(
        f"Wrote {len(result)} rows to {out_csv} "
        f"({result['specificity'].sum()} specific)"
    )
    return result


def main():
    ap = argparse.ArgumentParser(description="Check probe target specificity via BLAST.")
    ap.add_argument("probes_csv", help="Path to a probes_df.csv (needs 'gene' and 'target' columns).")
    ap.add_argument(
        "--out", default=None,
        help="Output CSV path (default: <probes_csv dir>/specificity.csv).",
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
        "--min-pident", type=float, default=90.0,
        help="Minimum %% identity for a BLAST hit to count (default: 90).",
    )
    ap.add_argument(
        "--min-length-frac", type=float, default=0.75,
        help="Minimum hit length, as a fraction of the target length, to count (default: 0.75).",
    )
    args = ap.parse_args()

    check_specificity(
        args.probes_csv, out_csv=args.out, limit=args.limit, keep_tmp=args.keep_tmp,
        min_pident=args.min_pident, min_length_frac=args.min_length_frac,
    )


if __name__ == "__main__":
    main()
