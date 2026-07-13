import argparse
import os
import time

import numpy as np

from multi_padlock_design.barcodes import barcodes as bar

FLUORESCENCE_PATH = os.path.join(
    os.path.dirname(__file__), "barcode_cluster_means_denoised_normalised.npy"
)


def run(d_global, d_prefix):
    print(f"Running weighted greedy + local improvement for d_global={d_global}, d_prefix={d_prefix}...")

    start_time = time.time()

    savedir = f"10-mer-weighted_panel_{d_global}_no_prefix_optimisation"
    os.makedirs(savedir, exist_ok=True)

    n = 10
    prefix_len = 7

    fit_norm_a = np.load(FLUORESCENCE_PATH)
    dist_table = bar.base_pair_distance_table(fit_norm_a, n_rounds=n)
    prefix_dist_table = dist_table[:, :, :prefix_len]

    candidates = bar.make_constrained_library(n)

    greedy_panel, distribution = bar.parallel_greedy(
        n=n,
        d=d_global,
        restarts=20,
        candidates=candidates,
        metric="weighted_hamming",
        dist_table=dist_table,
    )

    greedytime = time.time()
    print(f"elapsed for greedy: {greedytime - start_time:.2f} seconds")
    print(distribution)

    with open(
        os.path.join(savedir, f"{len(greedy_panel)}_dglobal{d_global}_10bp_barcodes.txt"),
        "w",
    ) as f:
        for i, code in enumerate(greedy_panel):
            f.write(f"{i},{code}\n")

    all_code, subset, score = bar.local_improve_simple_fast(
        greedy_panel,
        d_global=d_global,
        d_prefix=d_prefix,
        prefix_len=prefix_len,
        alpha=0,
        iters=5000,
        seed=123,
        subset_restarts=8,
        constraints=True,
        metric="weighted_hamming",
        dist_table=dist_table,
        prefix_dist_table=prefix_dist_table,
    )

    improtime = time.time()
    print(f"elapsed for local improvement: {improtime - greedytime:.2f} seconds")
    print(f"codebook size: {len(all_code)}, prefix-distinct subset size: {len(subset)}, score: {score}")

    with open(
        os.path.join(savedir, f"{len(all_code)}_dglobal{d_global}_10bp_barcodes_improved.txt"),
        "w",
    ) as f:
        for i, code in enumerate(all_code):
            f.write(f"{i},{code}\n")

    with open(
        os.path.join(
            savedir, f"{len(subset)}_subset_prefix{prefix_len}_dprefix{d_prefix}.txt"
        ),
        "w",
    ) as f:
        for i, code in enumerate(subset):
            f.write(f"{i},{code}\n")


def main():
    ap = argparse.ArgumentParser(
        description="Weighted-hamming nested 10-mer barcode search for one d_global value."
    )
    ap.add_argument(
        "--d-global", type=int, required=True, help="Global weighted_hamming distance threshold."
    )
    ap.add_argument(
        "--d-prefix",
        type=int,
        default=None,
        help="Prefix (first 7 bases) distance threshold. Defaults to d_global - 1.",
    )
    args = ap.parse_args()
    d_prefix = args.d_prefix if args.d_prefix is not None else args.d_global - 1
    run(args.d_global, d_prefix)


if __name__ == "__main__":
    main()
