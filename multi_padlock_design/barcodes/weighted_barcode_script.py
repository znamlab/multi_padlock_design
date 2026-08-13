import argparse
import csv
import os
import time

import numpy as np

from multi_padlock_design.barcodes import barcodes as bar

NORMALISED_FLUORESCENCE_PATH = os.path.join(
    os.path.dirname(__file__), "barcode_cluster_means_denoised_normalised.npy"
)
DENOISED_FLUORESCENCE_PATH = os.path.join(
    os.path.dirname(__file__), "barcode_cluster_means_denoised.npy"
)


def run(
    d_global,
    d_prefix,
    method="farthest_first_greedy",
    metric="cosine_similarity",
    restarts=60,
    max_passes=3,
    subset_restarts=8,
):
    print(
        f"Running {metric} {method} for d_global={d_global}, d_prefix={d_prefix}..."
    )

    start_time = time.time()

    savedir = f"10-mer-weighted_panel_{d_global}_{method}_{metric}"
    os.makedirs(savedir, exist_ok=True)

    n = 10
    prefix_len = 7

    if metric == "cosine_similarity":
        fit_norm_a = np.load(DENOISED_FLUORESCENCE_PATH)
        dist_table = bar.base_pair_cosine_distance_table(fit_norm_a, n_rounds=n)
    elif metric == "omp":
        fit_norm_a = np.load(DENOISED_FLUORESCENCE_PATH)
        dist_table = bar.base_pair_omp_dot_table(fit_norm_a, n_rounds=n)
    else:
        fit_norm_a = np.load(NORMALISED_FLUORESCENCE_PATH)
        dist_table = bar.base_pair_distance_table(fit_norm_a, n_rounds=n)
    prefix_dist_table = dist_table[:, :, :prefix_len]

    candidates = bar.make_constrained_library(n)

    if method == "hillclimb":
        greedy_panel, distribution = bar.parallel_greedy(
            n=n,
            d=d_global,
            restarts=restarts,
            candidates=candidates,
            metric=metric,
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
            subset_restarts=subset_restarts,
            constraints=True,
            metric=metric,
            dist_table=dist_table,
            prefix_dist_table=prefix_dist_table,
            log_dir=savedir,
        )

        improtime = time.time()
        print(f"elapsed for local improvement: {improtime - greedytime:.2f} seconds")
        print(f"codebook size: {len(all_code)}, prefix-distinct subset size: {len(subset)}, score: {score}")
    else:
        all_code, distribution, selection_history = bar.parallel_selection_with_refinement(
            candidates,
            d=d_global,
            method=method,
            restarts=restarts,
            max_passes=max_passes,
            metric=metric,
            dist_table=dist_table,
        )

        selectiontime = time.time()
        print(f"elapsed for {method} + refinement: {selectiontime - start_time:.2f} seconds")
        print(distribution)

        if selection_history is not None:
            history_path = os.path.join(
                savedir, f"selection_order_{method}_{metric}.csv"
            )
            with open(history_path, "w", newline="") as f:
                writer = csv.writer(f)
                writer.writerow(["order", "barcode", f"{metric}_distance_to_nearest_neighbour"])
                for i, (barcode, dist) in enumerate(selection_history):
                    writer.writerow([i, barcode, "" if np.isnan(dist) else dist])
            print(f"wrote incorporation-order log to {history_path}")

        subset = bar.maximize_prefix_subset(
            all_code,
            d_prefix=d_prefix,
            prefix_len=prefix_len,
            restarts=subset_restarts,
            metric=metric,
            dist_table=prefix_dist_table,
        )

        subsettime = time.time()
        print(f"elapsed for prefix subset: {subsettime - selectiontime:.2f} seconds")
        print(f"codebook size: {len(all_code)}, prefix-distinct subset size: {len(subset)}")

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
        "--d-global", type=float, required=True, help="Global distance threshold."
    )
    ap.add_argument(
        "--d-prefix",
        type=float,
        default=None,
        help="Prefix (first 7 bases) distance threshold. Defaults to d_global - 1.",
    )
    ap.add_argument(
        "--method",
        choices=[
            "farthest_first_greedy",
            "min_distance_greedy",
            "furthest_first_hamming_threshold",
            "hillclimb",
        ],
        default="farthest_first_greedy",
        help="Codebook-construction strategy. 'farthest_first_greedy' (default) "
        "and 'min_distance_greedy' build the codebook with randomized-restart "
        "greedy/farthest-first selection plus swap-based local refinement "
        "(bar.parallel_selection_with_refinement), thresholding d_global on "
        "--metric's own distance scale. 'furthest_first_hamming_threshold' "
        "also does farthest-first selection ordered by --metric, but "
        "thresholds d_global on pure Hamming distance instead, so d_global "
        "stays interpretable in base-pair-mismatch terms regardless of "
        "--metric. 'hillclimb' is the original pipeline: ordered greedy "
        "(bar.parallel_greedy) followed by random insertion/swap "
        "hill-climbing (bar.local_improve_simple_fast).",
    )
    ap.add_argument(
        "--restarts",
        type=int,
        default=20,
        help="Randomized restarts for codebook construction.",
    )
    ap.add_argument(
        "--max-passes",
        type=int,
        default=3,
        help="Local-refinement passes per restart "
        "(farthest_first_greedy/min_distance_greedy only).",
    )
    ap.add_argument(
        "--subset-restarts",
        type=int,
        default=8,
        help="Greedy restarts when selecting the prefix-distinct subset.",
    )
    ap.add_argument(
        "--metric",
        choices=["weighted_hamming", "cosine_similarity", "omp"],
        default="weighted_hamming",
        help="Distance metric. 'weighted_hamming' (default) uses per-round-"
        "normalised predicted fluorescence and Euclidean distance between "
        "bases (bar.base_pair_distance_table). 'cosine_similarity' uses "
        "unnormalised fluorescence and 1 - cosine_similarity between each "
        "base's unit-scaled fluorescence vector "
        "(bar.base_pair_cosine_distance_table). 'omp' also uses unnormalised "
        "fluorescence, but takes 1 - cosine_similarity between each barcode's "
        "FULL concatenated (n_rounds * n_channels)-D fluorescence trace "
        "instead of comparing per-round, so fluorescence decay across rounds "
        "is preserved (bar.base_pair_omp_dot_table).",
    )
    args = ap.parse_args()
    d_prefix = args.d_prefix if args.d_prefix is not None else args.d_global - 1
    run(
        args.d_global,
        d_prefix,
        method=args.method,
        metric=args.metric,
        restarts=args.restarts,
        max_passes=args.max_passes,
        subset_restarts=args.subset_restarts,
    )


if __name__ == "__main__":
    main()
