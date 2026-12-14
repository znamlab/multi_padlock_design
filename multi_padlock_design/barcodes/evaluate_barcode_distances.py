"""Evaluate the distribution of pairwise distances for a set of barcodes, and plot
a sequence logo of the same barcodes.

Four distance metrics are evaluated (see barcodes.get_distance_fns):
  - "hamming": plain 0/1 mismatch count.
  - "weighted_hamming": each position's mismatch cost is the Euclidean distance
    between the two bases' predicted fluorescence at that round (see
    barcodes.base_pair_distance_table and barcode_distances.ipynb).
  - "cosine_similarity": each position's mismatch cost is 1 - cosine similarity
    between the two bases' predicted fluorescence at that round (see
    barcodes.base_pair_cosine_distance_table).
  - "omp": 1 - cosine similarity between the two barcodes' FULL concatenated
    (n_rounds * n_channels)-D fluorescence trace, rather than comparing per
    round -- so fluorescence decay across rounds is preserved (see
    barcodes.base_pair_omp_dot_table).

This script loads a barcode list, computes the full pairwise distance matrix
under each metric, and reports/plots each distribution plus each barcode's
nearest-neighbour ("weakest link") distance, together with a sequence logo
(base frequency per round) of the barcode set, all as a single figure.

Input can be either:
  - a CSV with a barcode column (see --barcode-column), e.g. barcodes_20251109.csv
  - a plain text file, one barcode per line, optionally prefixed with "index,"
    (the format written by weighted_barcode_script.py / barcodes.py), e.g.
    2343_dglobal3_10bp_barcodes_improved.txt

Output (saved next to barcodes_path, or under --output-dir if given):
  - {name}_barcode_evaluation.png

Usage:
    python evaluate_barcode_distances.py path/to/barcodes.csv
    python evaluate_barcode_distances.py path/to/barcodes.txt --output-dir results/
"""

import argparse
import os

import logomaker
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from multi_padlock_design.barcodes import barcodes as bar

FLUORESCENCE_PATH = os.path.join(
    os.path.dirname(__file__), "barcode_cluster_means_denoised_normalised.npy"
)
# cosine_similarity compares each base's fluorescence vector *before* per-round
# normalisation (see barcodes.base_pair_cosine_distance_table), so it needs the
# denoised-but-not-normalised fluorescence.
FLUORESCENCE_PATH_COSINE = os.path.join(
    os.path.dirname(__file__), "barcode_cluster_means_denoised.npy"
)


def load_barcodes(path, barcode_column="barcode"):
    """Load a barcode list from either a CSV (with a `barcode_column` column) or
    a plain text file (one barcode per line, optionally as "index,barcode")."""
    if path.endswith(".csv"):
        return pd.read_csv(path)[barcode_column].tolist()

    barcodes = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            seq = line.split(",")[-1].strip() if "," in line else line
            barcodes.append(seq)
    return barcodes


def pairwise_distances(encoded, dist_table=None):
    """encoded: (N, L) int array (BASE2INT-encoded).
    dist_table: (4, 4, L), or None for plain (unweighted) hamming distance.
    Returns the (N, N) pairwise distance matrix."""
    n_barcodes, n_positions = encoded.shape
    pairwise = np.zeros((n_barcodes, n_barcodes))
    for p in range(n_positions):
        col = encoded[:, p]
        if dist_table is None:
            pairwise += col[:, None] != col[None, :]
        else:
            pairwise += dist_table[col[:, None], col[None, :], p]
    return pairwise


def pairwise_omp_distances(encoded, dot_table):
    """encoded: (N, L) int array (BASE2INT-encoded).
    dot_table: (4, 4, L) raw per-round dot products (see
    barcodes.base_pair_omp_dot_table), NOT a distance table -- unlike the other
    metrics, OMP distance isn't a plain per-position sum: it's 1 - cosine
    similarity between each pair's full concatenated fluorescence vector, so
    the per-round dot products are accumulated first and only normalised by
    each barcode's full-length norm at the very end.
    Returns the (N, N) pairwise OMP distance matrix."""
    n_barcodes, n_positions = encoded.shape
    dot = np.zeros((n_barcodes, n_barcodes))
    sq_norm = np.zeros(n_barcodes)
    for p in range(n_positions):
        col = encoded[:, p]
        dot += dot_table[col[:, None], col[None, :], p]
        sq_norm += dot_table[col, col, p]
    norm = np.sqrt(sq_norm)
    cosine_similarity = dot / (norm[:, None] * norm[None, :])
    return 1.0 - cosine_similarity


def distance_distribution(pairwise):
    """pairwise: (N, N) distance matrix. Returns (pairwise distances, per-barcode
    nearest-neighbour distance)."""
    iu = np.triu_indices(pairwise.shape[0], k=1)
    distances = pairwise[iu]

    pairwise = pairwise.copy()
    np.fill_diagonal(pairwise, np.inf)
    nearest_neighbor = pairwise.min(axis=1)
    return distances, nearest_neighbor


def plot_distance_distribution(distances, nearest_neighbor, metric_name, ax_dist, ax_nn):
    print(
        f"[{metric_name}] Pairs: {len(distances)}  "
        f"min={distances.min():.3f}  mean={distances.mean():.3f}  "
        f"median={np.median(distances):.3f}  max={distances.max():.3f}"
    )
    print(
        f"[{metric_name}] Nearest-neighbour distance per barcode: "
        f"min={nearest_neighbor.min():.3f}  mean={nearest_neighbor.mean():.3f}"
    )

    ax_dist.hist(distances, bins=50)
    ax_dist.set_title(f"Pairwise {metric_name} distances")
    ax_dist.set_xlabel("distance")
    ax_dist.set_ylabel("count")

    ax_nn.hist(nearest_neighbor, bins=50)
    ax_nn.set_title(f"Nearest-neighbour {metric_name} distance per barcode")
    ax_nn.set_xlabel("distance")


def plot_logoplot(barcodes, ax):
    """Plot a sequence logo (base frequency per round) for the given barcodes."""
    counts_df = logomaker.alignment_to_matrix(barcodes)
    logomaker.Logo(counts_df, ax=ax)
    ax.set_xlabel("round")
    ax.set_ylabel("count")
    ax.set_title(f"Sequence logo ({len(barcodes)} barcodes)")


def main():
    ap = argparse.ArgumentParser(
        description="Evaluate the distribution of pairwise hamming/weighted_hamming distances "
        "for a set of barcodes, and plot a sequence logo."
    )
    ap.add_argument(
        "barcodes_path",
        nargs="?",
        default="/nemo/lab/znamenskiyp/home/shared/resources/barcodes/antonio/barcodes_20251109.csv",
        help="CSV (with --barcode-column) or plain text file (one barcode, or "
        "'index,barcode', per line).",
    )
    ap.add_argument(
        "--barcode-column", default="barcode", help="Column name to read when barcodes_path is a CSV."
    )
    ap.add_argument("--n-rounds", type=int, default=10, help="Barcode length / number of imaging rounds.")
    ap.add_argument(
        "--output-dir",
        default=None,
        help="Directory to save output plots (default: same directory as barcodes_path).",
    )
    args = ap.parse_args()

    barcodes = load_barcodes(args.barcodes_path, barcode_column=args.barcode_column)
    print(f"Loaded {len(barcodes)} barcodes from {args.barcodes_path}")

    output_dir = args.output_dir or os.path.dirname(os.path.abspath(args.barcodes_path))
    name = os.path.splitext(os.path.basename(args.barcodes_path))[0]

    fit_norm_a = np.load(FLUORESCENCE_PATH)
    weighted_dist_table = bar.base_pair_distance_table(fit_norm_a, n_rounds=args.n_rounds)

    fit_denoised_a = np.load(FLUORESCENCE_PATH_COSINE)
    cosine_dist_table = bar.base_pair_cosine_distance_table(fit_denoised_a, n_rounds=args.n_rounds)
    omp_dot_table = bar.base_pair_omp_dot_table(fit_denoised_a, n_rounds=args.n_rounds)

    encoded = bar.encode_list(barcodes)

    metrics = [
        ("hamming", None),
        ("weighted_hamming", weighted_dist_table),
        ("cosine_similarity", cosine_dist_table),
        ("omp", omp_dot_table),
    ]

    fig = plt.figure(figsize=(11, 3.5 * len(metrics) + 3.5))
    gs = fig.add_gridspec(len(metrics) + 1, 2, height_ratios=[1] * len(metrics) + [1.2])

    for row, (metric_name, dist_table) in enumerate(metrics):
        if metric_name == "omp":
            pairwise = pairwise_omp_distances(encoded, dist_table)
        else:
            pairwise = pairwise_distances(encoded, dist_table)
        distances, nearest_neighbor = distance_distribution(pairwise)
        plot_distance_distribution(
            distances,
            nearest_neighbor,
            metric_name,
            fig.add_subplot(gs[row, 0]),
            fig.add_subplot(gs[row, 1]),
        )

    plot_logoplot(barcodes, fig.add_subplot(gs[len(metrics), :]))

    fig.suptitle(f"{name} ({len(barcodes)} barcodes)")
    fig.tight_layout()
    output_path = os.path.join(output_dir, f"{name}_barcode_evaluation.png")
    fig.savefig(output_path, dpi=150)
    plt.close(fig)
    print(f"Saved plot to {output_path}")


if __name__ == "__main__":
    main()
