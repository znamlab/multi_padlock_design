"""Evaluate the distribution of pairwise weighted_hamming distances for a set of barcodes.

"weighted_hamming" scores each position by the Euclidean distance between the two
bases' predicted fluorescence at that round (see barcodes.base_pair_distance_table
and barcode_distances.ipynb), rather than a plain 0/1 mismatch. This script loads a
barcode list, builds that per-round distance table, computes the full pairwise
distance matrix, and reports/plots its distribution plus each barcode's
nearest-neighbour ("weakest link") distance.

Input can be either:
  - a CSV with a barcode column (see --barcode-column), e.g. barcodes_20251109.csv
  - a plain text file, one barcode per line, optionally prefixed with "index,"
    (the format written by weighted_barcode_script.py / barcodes.py), e.g.
    2343_dglobal3_10bp_barcodes_improved.txt

Usage:
    python evaluate_barcode_distances.py path/to/barcodes.csv
    python evaluate_barcode_distances.py path/to/barcodes.txt --output dist.png
"""

import argparse
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from multi_padlock_design.barcodes import barcodes as bar

FLUORESCENCE_PATH = os.path.join(
    os.path.dirname(__file__), "barcode_cluster_means_denoised_normalised.npy"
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


def pairwise_weighted_distances(encoded, dist_table):
    """encoded: (N, L) int array (BASE2INT-encoded). dist_table: (4, 4, L).
    Returns the (N, N) pairwise weighted_hamming distance matrix."""
    n_barcodes, n_positions = encoded.shape
    pairwise = np.zeros((n_barcodes, n_barcodes))
    for p in range(n_positions):
        col = encoded[:, p]
        pairwise += dist_table[col[:, None], col[None, :], p]
    return pairwise


def main():
    ap = argparse.ArgumentParser(
        description="Evaluate the distribution of pairwise weighted_hamming distances for a set of barcodes."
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
    ap.add_argument("--output", default="weighted_distance_distribution.png", help="Path to save the histogram plot.")
    args = ap.parse_args()

    barcodes = load_barcodes(args.barcodes_path, barcode_column=args.barcode_column)
    print(f"Loaded {len(barcodes)} barcodes from {args.barcodes_path}")

    fit_norm_a = np.load(FLUORESCENCE_PATH)
    dist_table = bar.base_pair_distance_table(fit_norm_a, n_rounds=args.n_rounds)

    encoded = bar.encode_list(barcodes)
    pairwise = pairwise_weighted_distances(encoded, dist_table)

    iu = np.triu_indices(len(barcodes), k=1)
    distances = pairwise[iu]
    print(
        f"Pairs: {len(distances)}  "
        f"min={distances.min():.3f}  mean={distances.mean():.3f}  "
        f"median={np.median(distances):.3f}  max={distances.max():.3f}"
    )

    np.fill_diagonal(pairwise, np.inf)
    nearest_neighbor = pairwise.min(axis=1)
    print(
        f"Nearest-neighbour distance per barcode: "
        f"min={nearest_neighbor.min():.3f}  mean={nearest_neighbor.mean():.3f}"
    )

    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    axes[0].hist(distances, bins=50)
    axes[0].set_title("Pairwise weighted_hamming distances")
    axes[0].set_xlabel("distance")
    axes[0].set_ylabel("count")

    axes[1].hist(nearest_neighbor, bins=50)
    axes[1].set_title("Nearest-neighbour distance per barcode")
    axes[1].set_xlabel("distance")

    fig.tight_layout()
    fig.savefig(args.output, dpi=150)
    print(f"Saved plot to {args.output}")


if __name__ == "__main__":
    main()
