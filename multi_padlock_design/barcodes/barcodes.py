#!/usr/bin/env python3
import argparse
import multiprocessing as mp
import os
import random
import time
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd

BASE2INT = {"A": 0, "C": 1, "G": 2, "T": 3}
INT2BASE = np.array(["A", "C", "G", "T"])

# base<->index order used by the fluorescence npy files (e.g.
# barcode_cluster_means_denoised_normalised.npy), see barcode_distances.ipynb
FLUORESCENCE_BASE_ORDER = ["G", "T", "A", "C"]


def base_pair_distance_table(
    fit_norm_a, n_rounds=None, base_order=FLUORESCENCE_BASE_ORDER, target_order=BASE2INT
):
    """
    Precompute the pairwise Euclidean distance between every pair of bases'
    predicted fluorescence, per round.

    fit_norm_a: (n_total_rounds, n_bases, n_channels) predicted normalised
                fluorescence per base per round.
    n_rounds:   number of rounds to keep (defaults to all rounds in fit_norm_a).
    base_order: the base<->index mapping used by fit_norm_a's base axis.
    target_order: the base<->index mapping the returned table should be indexed
                  with (defaults to BASE2INT, so it lines up with
                  encode_str/encode_list and the weighted_hamming_* functions).

    Returns dist_table: (4, 4, n_rounds) array where dist_table[i, j, r] is the
    distance between base i and base j (indexed per `target_order`) at round r.
    """
    if n_rounds is None:
        n_rounds = fit_norm_a.shape[0]
    fluor = fit_norm_a[:n_rounds]  # (n_rounds, n_bases, n_channels)

    bases_sorted = sorted(target_order, key=target_order.get)
    perm = [base_order.index(b) for b in bases_sorted]
    fluor = fluor[:, perm, :]  # reindex base axis to match target_order

    diff = fluor[:, :, None, :] - fluor[:, None, :, :]  # (n_rounds, 4, 4, n_channels)
    dist_per_round = np.linalg.norm(diff, axis=-1)  # (n_rounds, 4, 4)
    return np.moveaxis(dist_per_round, 0, -1)  # (4, 4, n_rounds)


def base_pair_cosine_distance_table(
    fit_norm_a, n_rounds=None, base_order=FLUORESCENCE_BASE_ORDER, target_order=BASE2INT
):
    """
    Precompute a per-round distance table from the cosine similarity between
    every pair of bases' predicted fluorescence. Unlike base_pair_distance_table,
    this expects fluorescence that has NOT been normalised across bases per
    round (e.g. barcode_cluster_means_denoised.npy rather than the
    "_normalised" variant), since each base's vector is unit-normalised here
    before comparison.

    Each pair's cosine similarity (dot product of the two fluorescence vectors
    after scaling each to unit length) is converted to a distance via
    1 - cosine_similarity, so -- like base_pair_distance_table -- larger
    values mean more distinguishable bases, and the result is a drop-in
    dist_table for weighted_hamming_vectorized/weighted_hamming_distance.

    fit_norm_a: (n_total_rounds, n_bases, n_channels) predicted fluorescence
                per base per round (not per-round-normalised).
    n_rounds:   number of rounds to keep (defaults to all rounds in fit_norm_a).
    base_order: the base<->index mapping used by fit_norm_a's base axis.
    target_order: the base<->index mapping the returned table should be indexed
                  with (defaults to BASE2INT).

    Returns dist_table: (4, 4, n_rounds) array where dist_table[i, j, r] is
    1 - cosine_similarity between base i and base j (indexed per
    `target_order`) at round r.
    """
    if n_rounds is None:
        n_rounds = fit_norm_a.shape[0]
    fluor = fit_norm_a[:n_rounds]  # (n_rounds, n_bases, n_channels)

    bases_sorted = sorted(target_order, key=target_order.get)
    perm = [base_order.index(b) for b in bases_sorted]
    fluor = fluor[:, perm, :]  # reindex base axis to match target_order

    unit_fluor = fluor / np.linalg.norm(fluor, axis=-1, keepdims=True)  # (n_rounds, 4, n_channels)
    prod = unit_fluor[:, :, None, :] * unit_fluor[:, None, :, :]  # (n_rounds, 4, 4, n_channels)
    cosine_sim = prod.sum(axis=-1)  # (n_rounds, 4, 4)
    cosine_dist_per_round = 1.0 - cosine_sim
    return np.moveaxis(cosine_dist_per_round, 0, -1)  # (4, 4, n_rounds)


def base_pair_omp_dot_table(
    fit_norm_a, n_rounds=None, base_order=FLUORESCENCE_BASE_ORDER, target_order=BASE2INT
):
    """
    Precompute the raw (unnormalised) per-round dot product between every pair
    of bases' predicted fluorescence, for the "OMP distance" metric.

    Unlike base_pair_cosine_distance_table, this does NOT unit-normalise each
    base's fluorescence vector per round -- so it should be built from
    unnormalised fluorescence (e.g. barcode_cluster_means_denoised.npy), and
    magnitude differences across rounds (fluorescence decay) are preserved.

    A barcode's full fluorescence "trace" is the concatenation of its
    per-round vectors into one (n_rounds * n_channels)-D vector. Because dot
    products and squared norms of concatenated vectors decompose into sums of
    the per-piece dot products/squared norms (concatenation never mixes
    components across pieces), the full-barcode dot product and squared norm
    can both be recovered by summing this table's per-round entries:

        A_full . B_full   = sum_r table[a_r, b_r, r]
        ||A_full||^2       = sum_r table[a_r, a_r, r]   (diagonal lookup)

    which is exactly what omp_vectorized/omp_distance do with this table.

    fit_norm_a: (n_total_rounds, n_bases, n_channels) predicted fluorescence
                per base per round (not per-round-normalised).
    n_rounds:   number of rounds to keep (defaults to all rounds in fit_norm_a).
    base_order: the base<->index mapping used by fit_norm_a's base axis.
    target_order: the base<->index mapping the returned table should be indexed
                  with (defaults to BASE2INT).

    Returns dot_table: (4, 4, n_rounds) array where dot_table[i, j, r] is the
    raw dot product between base i's and base j's fluorescence (indexed per
    `target_order`) at round r.
    """
    if n_rounds is None:
        n_rounds = fit_norm_a.shape[0]
    fluor = fit_norm_a[:n_rounds]  # (n_rounds, n_bases, n_channels)

    bases_sorted = sorted(target_order, key=target_order.get)
    perm = [base_order.index(b) for b in bases_sorted]
    fluor = fluor[:, perm, :]  # reindex base axis to match target_order

    prod = fluor[:, :, None, :] * fluor[:, None, :, :]  # (n_rounds, 4, 4, n_channels)
    dot_per_round = prod.sum(axis=-1)  # (n_rounds, 4, 4)
    return np.moveaxis(dot_per_round, 0, -1)  # (4, 4, n_rounds)


def _load_indexed_barcodes(path):
    """Read a "index,barcode" (or plain one-barcode-per-line) txt file, as
    written by weighted_barcode_script.run / barcode_script.py."""
    with open(path) as f:
        return [line.split(",")[-1].strip() for line in f if line.strip()]


def panel_dir_to_csv(panel_dir, output_path=None):
    """Build a barcode CSV (columns: barcode, is_7mer, gene, panel) from a
    pipeline output directory, such as the "10-mer-weighted_panel_*"
    directories written by weighted_barcode_script.run.

    panel_dir is expected to contain exactly one "*barcodes_improved.txt" file
    (the full codebook) and one "*subset_prefix*.txt" file (the codebook's
    prefix-distinct subset). Barcodes in the subset get is_7mer=True; the
    remaining codebook barcodes get is_7mer=False. gene and panel are left
    empty for the caller to fill in.

    output_path: where to write the CSV (defaults to "{panel_dir.name}.csv"
    inside panel_dir).

    Returns the written DataFrame.
    """
    panel_dir = Path(panel_dir)

    improved_matches = list(panel_dir.glob("*barcodes_improved.txt"))
    if len(improved_matches) != 1:
        raise ValueError(
            f"Expected exactly one '*barcodes_improved.txt' file in {panel_dir}, "
            f"found {len(improved_matches)}"
        )
    subset_matches = list(panel_dir.glob("*subset_prefix*.txt"))
    if len(subset_matches) != 1:
        raise ValueError(
            f"Expected exactly one '*subset_prefix*.txt' file in {panel_dir}, "
            f"found {len(subset_matches)}"
        )

    all_barcodes = _load_indexed_barcodes(improved_matches[0])
    subset_barcodes = _load_indexed_barcodes(subset_matches[0])
    subset_set = set(subset_barcodes)
    extra_barcodes = [b for b in all_barcodes if b not in subset_set]

    barcodes = subset_barcodes + extra_barcodes
    is_7mer = [True] * len(subset_barcodes) + [False] * len(extra_barcodes)

    df = pd.DataFrame(
        {
            "barcode": barcodes,
            "is_7mer": is_7mer,
            "gene": [""] * len(barcodes),
            "panel": [""] * len(barcodes),
        }
    )

    if output_path is None:
        output_path = panel_dir / f"{panel_dir.name}.csv"
    df.to_csv(output_path, index=False)
    print(f"Saved {len(df)} barcodes ({len(subset_barcodes)} is_7mer) to {output_path}")
    return df


# ---- Globals to avoid re-sending big data to workers ----
_GLOBAL_ENCODED = None
_GLOBAL_METRIC = "hamming"
_GLOBAL_DIST_TABLE = None


## Helpers
def encode_str(s: str) -> np.ndarray:
    return np.fromiter((BASE2INT[ch] for ch in s), dtype=np.uint8)


def encode_list(strs) -> np.ndarray:
    if len(strs) == 0:
        return np.empty((0, 0), dtype=np.uint8)
    encoded = []
    for s in strs:
        if isinstance(s, str):
            encoded.append(encode_str(s))
        else:
            encoded.append(np.asarray(s, dtype=np.uint8))
    return np.vstack(encoded)


def decode_arr(arr: np.ndarray) -> str:
    arr = np.asarray(arr, dtype=np.uint8)  # make sure it’s an array
    return "".join(INT2BASE[arr.tolist()])  # convert safely


def hamming_vectorized(X, y):
    return (X != y).sum(axis=-1)


def hamming_distance(a: np.ndarray, b: np.ndarray) -> int:
    return np.count_nonzero(a != b)


def weighted_hamming_vectorized(X, y, dist_table=None):
    """Like hamming_vectorized, but each position's mismatch cost is looked up
    from dist_table (shape (4, 4, n_positions), indexed with BASE2INT indices)
    instead of counting 0/1 mismatches."""
    if dist_table is None:
        raise ValueError("weighted_hamming_vectorized requires a dist_table")
    positions = np.arange(X.shape[-1])
    return dist_table[X, y, positions].sum(axis=-1)


def weighted_hamming_distance(a: np.ndarray, b: np.ndarray, dist_table=None) -> float:
    if dist_table is None:
        raise ValueError("weighted_hamming_distance requires a dist_table")
    positions = np.arange(len(a))
    return dist_table[a, b, positions].sum()


def omp_vectorized(X, y, dist_table=None):
    """OMP distance: 1 - cosine_similarity between two barcodes' full
    concatenated (n_positions * n_channels)-D fluorescence traces, computed
    without ever building those traces -- see base_pair_omp_dot_table for the
    per-round-dot-product decomposition this relies on.

    dist_table here is a *dot* table (see base_pair_omp_dot_table), not a
    distance table like weighted_hamming_vectorized expects."""
    if dist_table is None:
        raise ValueError("omp_vectorized requires a dist_table")
    positions = np.arange(X.shape[-1])
    num = dist_table[X, y, positions].sum(axis=-1)  # (m,) full-barcode dot products
    norm_X = np.sqrt(dist_table[X, X, positions].sum(axis=-1))  # (m,) full-barcode norms
    norm_y = np.sqrt(dist_table[y, y, positions].sum())  # scalar
    cosine_similarity = num / (norm_X * norm_y)
    return 1.0 - cosine_similarity


def omp_distance(a: np.ndarray, b: np.ndarray, dist_table=None) -> float:
    if dist_table is None:
        raise ValueError("omp_distance requires a dist_table")
    positions = np.arange(len(a))
    num = dist_table[a, b, positions].sum()
    norm_a = np.sqrt(dist_table[a, a, positions].sum())
    norm_b = np.sqrt(dist_table[b, b, positions].sum())
    cosine_similarity = num / (norm_a * norm_b)
    return 1.0 - cosine_similarity


def get_distance_fns(metric="hamming", dist_table=None):
    """Return (pairwise_fn, vectorized_fn) for the chosen metric.

    metric: "hamming", "weighted_hamming", "cosine_similarity", or "omp".
    All but "hamming" require dist_table, a (4, 4, n_positions) array indexed
    with BASE2INT base indices -- see base_pair_distance_table (Euclidean,
    for "weighted_hamming"), base_pair_cosine_distance_table (for
    "cosine_similarity"), and base_pair_omp_dot_table (for "omp") for how to
    build one from predicted per-round fluorescence.
    """
    if metric == "hamming":
        return hamming_distance, hamming_vectorized
    if metric in ("weighted_hamming", "cosine_similarity"):
        if dist_table is None:
            raise ValueError(f"metric={metric!r} requires a dist_table")
        return (
            lambda a, b: weighted_hamming_distance(a, b, dist_table),
            lambda X, y: weighted_hamming_vectorized(X, y, dist_table),
        )
    if metric == "omp":
        if dist_table is None:
            raise ValueError("metric='omp' requires a dist_table")
        return (
            lambda a, b: omp_distance(a, b, dist_table),
            lambda X, y: omp_vectorized(X, y, dist_table),
        )
    raise ValueError(f"Unknown metric: {metric!r}")


## Library constrains


def make_constrained_library(repeat):
    # filtering
    # Ensure there are no runs of more than `max_homopolymer_length` consecutive bases
    # and at least three different bases

    # look at all 10_mers
    candidates = np.array(["".join(p) for p in product("ACGT", repeat=repeat)])
    print(f"Length before constraints {len(candidates)}")

    # homopolymer constraint
    def noHomo(barcode):
        if (
            ("AAA" in barcode)
            | ("TTT" in barcode)
            | ("CCC" in barcode)
            | ("GGG" in barcode)
        ):
            noHomo = False
        else:
            noHomo = True
        return noHomo

    noHomo_mask = [noHomo(barcode) for barcode in candidates]
    candidates = candidates[noHomo_mask]

    print(f"length after homopolymers: {len(candidates)}")

    diversity_mask = [(len(set(barcode)) >= 3) for barcode in candidates]
    candidates = candidates[diversity_mask]

    print(f"length after diversity: {len(candidates)}")

    return candidates


## Build first greedy panel


def greedy_once(candidates, d, metric="hamming", dist_table=None):
    """Greedy selection that enforces pairwise distance >= d."""
    pairwise_fn, _ = get_distance_fns(metric, dist_table)
    chosen = []
    encoded = encode_list(candidates)
    for cand in encoded:
        if all(pairwise_fn(cand, c) >= d for c in chosen):
            chosen.append(cand)
    return chosen


def farthest_first_once(encoded, d, metric="hamming", dist_table=None, start_idx=0):
    """Farthest-first selection that enforces pairwise distance >= d.

    Unlike greedy_once (which accepts candidates in whatever order they're
    given/shuffled), this starts from `start_idx` and repeatedly adds the
    remaining candidate with the largest minimum distance to the chosen set,
    stopping once that maximum distance drops below d. This tends to spread
    the chosen set out more evenly than a single random-order pass.

    encoded: (m, n) array of already base-encoded candidates (see encode_list).
    Returns a list of encoded rows (same convention as greedy_once).
    """
    _, vectorized_fn = get_distance_fns(metric, dist_table)
    encoded = np.asarray(encoded)
    n = len(encoded)
    if n == 0:
        return []

    chosen_idx = [start_idx]
    available = np.ones(n, dtype=bool)
    available[start_idx] = False
    min_dists = vectorized_fn(encoded, encoded[start_idx]).astype(np.float64)

    while available.any():
        candidate_dists = np.where(available, min_dists, -np.inf)
        idx = int(np.argmax(candidate_dists))
        if candidate_dists[idx] < d:
            break
        chosen_idx.append(idx)
        available[idx] = False
        new_dists = vectorized_fn(encoded, encoded[idx]).astype(np.float64)
        min_dists = np.minimum(min_dists, new_dists)

    return [encoded[i] for i in chosen_idx]


def furthest_first_hamming_threshold(
    encoded, d_global, metric="hamming", dist_table=None, start_idx=0, return_history=False
):
    """Farthest-first selection restricted to the pool of candidates that
    satisfy a pure Hamming-distance threshold.

    At each step, among the remaining candidates whose minimum *Hamming*
    distance to the chosen set is still >= d_global (the Hamming-feasible
    pool), the one with the largest minimum `metric` distance to the chosen
    set is picked next (so `metric`, e.g. "omp", governs the ordering among
    Hamming-feasible candidates). The traversal stops once no remaining
    candidate is Hamming-feasible -- it does NOT stop just because the
    single metric-farthest candidate overall happens to be Hamming-infeasible,
    as long as some other candidate still satisfies the Hamming threshold.

    encoded: (m, n) array of already base-encoded candidates (see encode_list).
    Returns a list of encoded rows (same convention as farthest_first_once),
    or, if return_history=True, a (chosen, history) tuple where history is a
    list of (barcode_str, metric_distance_to_nearest_chosen_neighbour) pairs
    in incorporation order -- the metric distance is the value the barcode
    was picked for, i.e. its distance to its nearest neighbour already in the
    set at the moment it was added. The first (start_idx) entry has no
    neighbour yet, so its distance is recorded as NaN.
    """
    _, vectorized_fn = get_distance_fns(metric, dist_table)
    encoded = np.asarray(encoded)
    n = len(encoded)
    if n == 0:
        return ([], []) if return_history else []

    chosen_idx = [start_idx]
    history = [(decode_arr(encoded[start_idx]), np.nan)]
    available = np.ones(n, dtype=bool)
    available[start_idx] = False
    min_dists_metric = vectorized_fn(encoded, encoded[start_idx]).astype(np.float64)
    min_dists_hamming = hamming_vectorized(encoded, encoded[start_idx]).astype(np.float64)

    while available.any():
        feasible = available & (min_dists_hamming >= d_global)
        if not feasible.any():
            break
        candidate_dists = np.where(feasible, min_dists_metric, -np.inf)
        idx = int(np.argmax(candidate_dists))
        chosen_idx.append(idx)
        history.append((decode_arr(encoded[idx]), float(min_dists_metric[idx])))
        available[idx] = False
        new_dists_metric = vectorized_fn(encoded, encoded[idx]).astype(np.float64)
        new_dists_hamming = hamming_vectorized(encoded, encoded[idx]).astype(np.float64)
        min_dists_metric = np.minimum(min_dists_metric, new_dists_metric)
        min_dists_hamming = np.minimum(min_dists_hamming, new_dists_hamming)

    chosen = [encoded[i] for i in chosen_idx]
    if return_history:
        return chosen, history
    return chosen


def multi_restart_greedy(
    n=7,
    alphabet="ACGT",
    d=3,
    restarts=20,
    seed=None,
    candidates=None,
    metric="hamming",
    dist_table=None,
):
    # really need to make this parallelizable, capitalise on the cluster ffs
    print(f"multi-restart greedy: {restarts} iterations")
    if candidates is None:
        print("no candidates were supplied, building complete library")
        candidates = [encode_str("".join(p)) for p in product(alphabet, repeat=n)]

    best = []
    rng = random.Random(seed)
    start = time.time()
    for _ in range(restarts):
        print(f"Iteration{_}, {start-time.time():.2f} s/it")
        rng.shuffle(candidates)
        chosen = greedy_once(candidates, d, metric=metric, dist_table=dist_table)
        if len(chosen) > len(best):
            best = chosen
        start = time.time()
    # decode back if you want strings
    return [decode_arr(c) for c in best]


def _init_candidates(encoded, metric="hamming", dist_table=None):
    # store a reference in each worker (cheap under fork; acceptable under spawn)
    global _GLOBAL_ENCODED, _GLOBAL_METRIC, _GLOBAL_DIST_TABLE
    _GLOBAL_ENCODED = encoded
    _GLOBAL_METRIC = metric
    _GLOBAL_DIST_TABLE = dist_table


def _worker_greedy(args):
    print(f"Worker starting seed {args[-1]}")
    # args: (d, seed)
    d, seed = args
    pairwise_fn, _ = get_distance_fns(_GLOBAL_METRIC, _GLOBAL_DIST_TABLE)
    rng = random.Random(seed)
    # shuffle indices instead of the objects
    idxs = list(range(len(_GLOBAL_ENCODED)))
    rng.shuffle(idxs)
    # greedy over the shuffled view without copying candidates
    chosen = []
    for i in idxs:
        cand = _GLOBAL_ENCODED[i]
        if all(pairwise_fn(cand, c) >= d for c in chosen):
            chosen.append(cand)
    return len(chosen), chosen  # length first to reduce parent work


def parallel_greedy(
    n=7,
    alphabet="ACGT",
    d=3,
    restarts=20,
    candidates=None,
    base_seed=123,
    metric="hamming",
    dist_table=None,
):
    """
    Run greedy in parallel across multiple random shuffles of the candidate list.
    Returns: (best_decoded_list, distribution_of_sizes)
    """
    # Prepare encoded candidates once in parent
    if candidates is None:
        # Full 4^n is gigantic when n=13; I assume your constrained builder is used.
        candidates = ["".join(p) for p in product(alphabet, repeat=n)]
    encoded = [encode_str(c) for c in candidates]

    # Pool size aligned to SLURM allocation
    slurm_cpus = int(os.environ.get("SLURM_CPUS_PER_TASK", "0")) or os.cpu_count() or 1
    pool_size = min(restarts, slurm_cpus)

    seeds = [base_seed + i for i in range(restarts)]
    worker_args = [(d, s) for s in seeds]

    # Prefer 'fork' on Linux to avoid copying big data; spawn is safer but slower
    # mp.set_start_method('fork', force=True)  # optional, Linux only

    t0 = time.time()
    print(f"multi-restart greedy: {restarts} iterations (pool={pool_size})")

    with mp.get_context("fork").Pool(
        processes=pool_size,
        initializer=_init_candidates,
        initargs=(encoded, metric, dist_table),
        maxtasksperchild=1,  # keeps memory tidy on long runs
    ) as pool:
        results = pool.map(_worker_greedy, worker_args)

    # pick best by length
    lengths = [r[0] for r in results]
    best_len, best_choice = max(results, key=lambda x: x[0])
    distribution = lengths

    mean_len = sum(lengths) / len(lengths)
    print(
        "Finished in %.2fs. Best=%s, mean=%.1f" % (time.time() - t0, best_len, mean_len)
    )

    # decode only the winning set
    best_decoded = [decode_arr(c) for c in best_choice]
    return best_decoded, distribution


## Hill climbing


def local_improvement_fast(
    chosen, candidates, d, max_passes=3, metric="hamming", dist_table=None
):
    print(f"Local improvement(hill-climbing). Max: {max_passes} passes")
    _, vectorized_fn = get_distance_fns(metric, dist_table)
    # Encode chosen and candidates
    chosen_enc = encode_list(chosen)
    cand_enc = encode_list(candidates)
    chosen_set = set(chosen)  # quick membership check
    start = time.time()

    for _ in range(max_passes):
        print(f"Pass {_}, at {time.time()-start} s/pass")
        improved = False
        for x_str, x_enc in zip(candidates, cand_enc):
            if x_str in chosen_set:
                continue
            # vectorized distance check
            dists = vectorized_fn(chosen_enc, x_enc)
            conflicts = np.where(dists < d)[0]

            if len(conflicts) == 0:
                chosen.append(x_str)
                chosen_enc = np.vstack([chosen_enc, x_enc])
                chosen_set.add(x_str)
                improved = True
            elif len(conflicts) == 1:
                # attempt swap
                idx = conflicts[0]
                tmp_enc = np.delete(chosen_enc, idx, axis=0)
                if (vectorized_fn(tmp_enc, x_enc) >= d).all():
                    # swap is valid
                    removed = chosen[idx]
                    chosen.pop(idx)
                    chosen_enc = tmp_enc
                    chosen.append(x_str)
                    chosen_enc = np.vstack([chosen_enc, x_enc])
                    chosen_set.discard(removed)
                    chosen_set.add(x_str)
                    improved = True
        if not improved:
            break

        start = time.time()

    return chosen


# ---- Greedy/farthest-first selection + swap refinement, randomized restarts ----
def _worker_selection_refine(args):
    """One restart: build an initial set (ordered greedy or farthest-first),
    then run swap-based local refinement. Runs in a worker process that
    already has _GLOBAL_ENCODED/_GLOBAL_METRIC/_GLOBAL_DIST_TABLE set via
    _init_candidates."""
    d, seed, method, max_passes = args
    print(f"Worker starting seed {seed} method={method}")
    pairwise_fn, _ = get_distance_fns(_GLOBAL_METRIC, _GLOBAL_DIST_TABLE)
    rng = random.Random(seed)
    n = len(_GLOBAL_ENCODED)
    selection_history = None

    if method == "min_distance_greedy":
        idxs = list(range(n))
        rng.shuffle(idxs)
        chosen = []
        for i in idxs:
            cand = _GLOBAL_ENCODED[i]
            if all(pairwise_fn(cand, c) >= d for c in chosen):
                chosen.append(cand)
    elif method == "farthest_first_greedy":
        chosen = farthest_first_once(
            _GLOBAL_ENCODED,
            d,
            metric=_GLOBAL_METRIC,
            dist_table=_GLOBAL_DIST_TABLE,
            start_idx=rng.randrange(n),
        )
    elif method == "furthest_first_hamming_threshold":
        chosen, selection_history = furthest_first_hamming_threshold(
            _GLOBAL_ENCODED,
            d,
            metric=_GLOBAL_METRIC,
            dist_table=_GLOBAL_DIST_TABLE,
            start_idx=rng.randrange(n),
            return_history=True,
        )
    else:
        raise ValueError(f"Unknown method: {method!r}")

    chosen_str = [decode_arr(c) for c in chosen]
    candidates_str = [decode_arr(c) for c in _GLOBAL_ENCODED]
    # furthest_first_hamming_threshold enforces d as a pure-Hamming threshold,
    # not a threshold on _GLOBAL_METRIC's own scale, so refinement must check
    # candidates against the same pure-Hamming distance to stay consistent.
    if method == "furthest_first_hamming_threshold":
        refine_metric, refine_dist_table = "hamming", None
    else:
        refine_metric, refine_dist_table = _GLOBAL_METRIC, _GLOBAL_DIST_TABLE
    refined = local_improvement_fast(
        chosen_str,
        candidates_str,
        d,
        max_passes=max_passes,
        metric=refine_metric,
        dist_table=refine_dist_table,
    )
    return len(refined), refined, selection_history


def parallel_selection_with_refinement(
    candidates,
    d,
    method="min_distance_greedy",
    restarts=20,
    max_passes=3,
    base_seed=123,
    metric="hamming",
    dist_table=None,
    processes=None,
):
    """Randomized-restart driver for the greedy-selection pipeline: build an
    initial set per restart (min_distance_greedy = shuffled ordered greedy,
    farthest_first_greedy = farthest-first traversal thresholded on `metric`,
    furthest_first_hamming_threshold = farthest-first traversal ordered by
    `metric` but thresholded on pure Hamming distance), refine it with
    swap-based local_improvement_fast, and keep the largest result.

    Returns (best_decoded_list, distribution_of_sizes, selection_history).
    selection_history is the (barcode, metric_distance_to_nearest_chosen_
    neighbour) incorporation-order log from the winning restart's initial
    farthest-first traversal (see furthest_first_hamming_threshold), or None
    for methods that don't produce one.
    """
    encoded = encode_list(candidates)
    encoded = [encoded[i] for i in range(len(encoded))]

    slurm_cpus = int(os.environ.get("SLURM_CPUS_PER_TASK", "0")) or os.cpu_count() or 1
    pool_size = min(restarts, processes or slurm_cpus)

    seeds = [base_seed + i for i in range(restarts)]
    worker_args = [(d, s, method, max_passes) for s in seeds]

    t0 = time.time()
    print(f"{method}: {restarts} restarts (pool={pool_size})")

    with mp.get_context("fork").Pool(
        processes=pool_size,
        initializer=_init_candidates,
        initargs=(encoded, metric, dist_table),
        maxtasksperchild=1,
    ) as pool:
        results = pool.map(_worker_selection_refine, worker_args)

    lengths = [r[0] for r in results]
    best_len, best_choice, best_history = max(results, key=lambda x: x[0])
    mean_len = sum(lengths) / len(lengths)
    print(
        "Finished in %.2fs. Best=%s, mean=%.1f" % (time.time() - t0, best_len, mean_len)
    )

    return best_choice, lengths, best_history


# parallelization


# ------------------- Subset selection (prefix 7, d>=3) -------------------
def maximize_prefix_subset(
    all_code,
    d_prefix=3,
    prefix_len=7,
    restarts=16,
    seed=123,
    metric="hamming",
    dist_table=None,
):
    """Return the largest subset (greedy w/ restarts) whose first prefix_len
    bases are pairwise distance >= d_prefix. For metric="weighted_hamming",
    dist_table must already be restricted to the first prefix_len positions."""
    _, vectorized_fn = get_distance_fns(metric, dist_table)
    rng = random.Random(seed)
    pref = np.vstack([encode_str(s[:prefix_len]) for s in all_code])  # (m, prefix_len)
    idxs = list(range(len(all_code)))
    best = []
    for _ in range(restarts):
        rng.shuffle(idxs)
        chosen_idx = []
        chosen_enc = np.empty((0, prefix_len), dtype=np.uint8)
        for i in idxs:
            y = pref[i]
            if chosen_enc.size == 0:
                chosen_idx.append(i)
                chosen_enc = y.reshape(1, prefix_len)
            else:
                # accept if min distance to chosen >= d_prefix
                if (vectorized_fn(chosen_enc, y) >= d_prefix).all():
                    chosen_idx.append(i)
                    chosen_enc = np.vstack([chosen_enc, y])
        if len(chosen_idx) > len(best):
            best = chosen_idx
    return [all_code[i] for i in best]


# ------------------- Simple hill-climber on global set -------------------
def local_improve_simple_fast(
    all_code,
    d_global=4,
    d_prefix=3,
    prefix_len=7,
    alpha=3.0,
    iters=3000,
    seed=123,
    subset_restarts=8,
    constraints=False,
    metric="hamming",
    dist_table=None,
    prefix_dist_table=None,
    log_dir=None,
    log_every=500,
):
    """
    Modifies all_code (10-mers) by random insertions or 1-for-1 swaps.
    Accepts a change only if it increases score = alpha*|subset| + |all|.
    If constraints=True, candidates are drawn from constrained library.
    Otherwise, propose fully random 10-mers.

    For metric="weighted_hamming", dist_table scores the full-length code
    and prefix_dist_table (restricted to the first prefix_len positions)
    scores the prefix subset; both are required in that case.

    If log_dir is given, the panel size (len(all_code)) is appended to
    "{log_dir}/panel_size_progress_seed{seed}.txt" right after the initial
    subset is built and then every log_every iterations -- one file per seed,
    so concurrent workers with different seeds don't collide.
    """
    _, vectorized_fn = get_distance_fns(metric, dist_table)
    rng = random.Random(seed)

    log_path = None
    if log_dir is not None:
        os.makedirs(log_dir, exist_ok=True)
        log_path = os.path.join(log_dir, f"panel_size_progress_seed{seed}.txt")

    # prepare candidate pool if constrained
    cand_pool = None
    if constraints:
        cand_pool = make_constrained_library(10)
        print(f"Constrained pool size: {len(cand_pool)}")

    # pre-encode and score
    all_enc = encode_list(all_code)
    all_set = set(all_code)

    subset = maximize_prefix_subset(
        all_code,
        d_prefix=d_prefix,
        prefix_len=prefix_len,
        restarts=subset_restarts,
        seed=seed,
        metric=metric,
        dist_table=prefix_dist_table,
    )
    cur_score = alpha * len(subset) + len(all_code)

    if log_path is not None:
        with open(log_path, "w") as log_f:
            log_f.write(f"0,{len(all_code)}\n")

    seen = set()

    for _ in range(iters):
        if log_path is not None and _ > 0 and _ % log_every == 0:
            with open(log_path, "a") as log_f:
                log_f.write(f"{_},{len(all_code)}\n")

        # --- candidate proposal ---
        if constraints:
            s = rng.choice(cand_pool)
            y = encode_str(s)
        else:
            y = np.fromiter((rng.randrange(4) for _ in range(10)), dtype=np.uint8)
            s = "".join("ACGT"[b] for b in y)

        if s in all_set or s in seen:
            continue
        seen.add(s)

        dists = vectorized_fn(all_enc, y)
        conflicts = np.where(dists < d_global)[0]

        # Try insertion (no conflicts)
        if conflicts.size == 0:
            trial_all = all_code + [s]
            trial_subset = maximize_prefix_subset(
                trial_all,
                d_prefix=d_prefix,
                prefix_len=prefix_len,
                restarts=subset_restarts,
                seed=rng.randrange(10**9),
                metric=metric,
                dist_table=prefix_dist_table,
            )
            new_score = alpha * len(trial_subset) + len(trial_all)
            if new_score > cur_score:
                # accept
                all_code = trial_all
                all_enc = np.vstack([all_enc, y])
                all_set.add(s)
                subset = trial_subset
                cur_score = new_score
            continue

        # Try simple 1-for-1 swap (exactly one conflict)
        if conflicts.size == 1:
            victim_idx = conflicts[0]
            victim = all_code[victim_idx]
            trial_all = all_code[:victim_idx] + [s] + all_code[victim_idx + 1 :]
            trial_subset = maximize_prefix_subset(
                trial_all,
                d_prefix=d_prefix,
                prefix_len=prefix_len,
                restarts=subset_restarts,
                seed=rng.randrange(10**9),
                metric=metric,
                dist_table=prefix_dist_table,
            )
            new_score = alpha * len(trial_subset) + len(trial_all)
            if new_score > cur_score:
                # accept swap
                all_code = trial_all
                all_enc[victim_idx, :] = y
                all_set.remove(victim)
                all_set.add(s)
                subset = trial_subset
                cur_score = new_score

    return all_code, subset, cur_score


# ------------------- Worker + Orchestration -------------------
def worker_run(args_tuple):
    """Run one hill-climb; return (score, all, subset, seed)."""
    (
        seed,
        all_code_init,
        d_global,
        d_prefix,
        alpha,
        iters,
        subset_restarts,
        metric,
        dist_table,
        prefix_dist_table,
        log_dir,
    ) = args_tuple

    # Avoid OpenMP/MKL oversubscription inside workers (one thread per proc)
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    os.environ.setdefault("MKL_NUM_THREADS", "1")

    # Copy the starting set so each worker starts identically
    all_code = list(all_code_init)
    improved_all, improved_subset, final_score = local_improve_simple_fast(
        all_code,
        d_global=d_global,
        d_prefix=d_prefix,
        alpha=alpha,
        iters=iters,
        seed=seed,
        subset_restarts=subset_restarts,
        metric=metric,
        dist_table=dist_table,
        prefix_dist_table=prefix_dist_table,
        log_dir=log_dir,
    )
    return (final_score, improved_all, improved_subset, seed)


def main():
    ap = argparse.ArgumentParser(
        description="Parallel nested barcode optimizer (8 processes, 8 seeds)."
    )
    ap.add_argument(
        "--input",
        required=True,
        help="Path to initial 10-mer list (CSV or txt). "
        "If CSV (id,seq), provide --col to pick the sequence column.",
    )
    ap.add_argument(
        "--col", default=None, help="Column name or index for sequence if input is CSV."
    )
    ap.add_argument("--delimiter", default=",", help="Delimiter for CSV (default ',').")
    ap.add_argument(
        "--outdir", default="nested_barcodes_parallel_out", help="Output directory."
    )
    ap.add_argument(
        "--processes",
        type=int,
        default=8,
        help="Number of parallel processes (default 8).",
    )
    ap.add_argument(
        "--base-seed",
        type=int,
        default=42,
        help="Base seed (each worker uses base+idx).",
    )
    ap.add_argument("--iters", type=int, default=5000, help="Iterations per worker.")
    ap.add_argument(
        "--subset-restarts",
        type=int,
        default=8,
        help="Greedy restarts when computing subset.",
    )
    ap.add_argument(
        "--alpha", type=float, default=3.0, help="Score weight: alpha*|subset| + |all|."
    )
    ap.add_argument(
        "--d-global",
        type=int,
        default=4,
        help="Global Hamming distance constraint (10-mers).",
    )
    ap.add_argument(
        "--d-prefix",
        type=int,
        default=3,
        help="Prefix (first 7) min distance for subset.",
    )
    ap.add_argument(
        "--is-csv",
        action="store_true",
        help="Treat input as CSV; otherwise read one sequence per line "
        "(or id,seq per line and take the second field).",
    )
    ap.add_argument(
        "--method",
        choices=["hillclimb", "min_distance_greedy", "farthest_first_greedy"],
        default="hillclimb",
        help="Optimization strategy. 'hillclimb' (default) is the existing "
        "random insertion/swap hill-climbing pipeline. 'min_distance_greedy' "
        "and 'farthest_first_greedy' instead build an initial set (shuffled "
        "ordered greedy, or farthest-first traversal, respectively) enforcing "
        "pairwise distance >= --d-global, apply swap-based local refinement, "
        "and repeat over --restarts randomized restarts, keeping the largest set.",
    )
    ap.add_argument(
        "--restarts",
        type=int,
        default=20,
        help="Randomized restarts for --method min_distance_greedy/farthest_first_greedy.",
    )
    ap.add_argument(
        "--max-passes",
        type=int,
        default=3,
        help="Max local-refinement passes per restart for --method "
        "min_distance_greedy/farthest_first_greedy.",
    )
    args = ap.parse_args()

    # Load initial all_code
    all_code = []
    if args.is_csv:
        import csv

        col = args.col
        with open(args.input, newline="") as f:
            reader = csv.reader(f, delimiter=args.delimiter)
            for row in reader:
                if not row:
                    continue
                if isinstance(col, str):
                    # Expect caller to use DictReader when addressing columns by name
                    raise ValueError(
                        "--col as name needs DictReader; either provide an index "
                        "or use a TSV with a known index."
                    )
                idx = int(col) if col is not None else 1  # default to second column
                seq = row[idx].strip()
                if seq:
                    all_code.append(seq)
    else:
        # text: allow "id,seq" or bare "seq"
        with open(args.input) as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                if args.delimiter in line:
                    parts = line.split(args.delimiter)
                    seq = parts[-1].strip()
                else:
                    seq = line
                if seq:
                    all_code.append(seq)

    if not all_code:
        raise ValueError("No sequences loaded from --input")

    # Prepare output dir
    os.makedirs(args.outdir, exist_ok=True)

    if args.method in ("min_distance_greedy", "farthest_first_greedy"):
        best_choice, distribution, _selection_history = parallel_selection_with_refinement(
            all_code,
            d=args.d_global,
            method=args.method,
            restarts=args.restarts,
            max_passes=args.max_passes,
            base_seed=args.base_seed,
            metric="hamming",
            dist_table=None,
            processes=args.processes,
        )

        selected_path = os.path.join(
            args.outdir,
            f"{len(best_choice)}_d{args.d_global}_{args.method}_barcodes.txt",
        )
        summary_path = os.path.join(args.outdir, "summary.txt")

        with open(selected_path, "w") as f:
            for i, code in enumerate(best_choice):
                f.write(f"{i},{code}\n")

        with open(summary_path, "w") as f:
            f.write(f"Method: {args.method}\n")
            f.write(f"Restarts: {args.restarts}\n")
            f.write(f"Selected |set|: {len(best_choice)}\n")
            f.write(f"Distribution across restarts: {distribution}\n")
            f.write(f"d_global: {args.d_global}, max_passes: {args.max_passes}\n")

        print("Saved:")
        print("  Selected set:", selected_path)
        print("  Summary:     ", summary_path)
        return

    # Build worker argument tuples
    seeds = [args.base_seed + i for i in range(args.processes)]
    worker_args = [
        (
            seed,
            all_code,
            args.d_global,
            args.d_prefix,
            args.alpha,
            args.iters,
            args.subset_restarts,
            "hamming",
            None,
            None,
            args.outdir,
        )
        for seed in seeds
    ]

    # Run in parallel
    with mp.get_context("spawn").Pool(processes=args.processes) as pool:
        results = pool.map(worker_run, worker_args)

    # Pick the best
    results.sort(key=lambda x: x[0], reverse=True)  # by score desc
    best_score, best_all, best_subset, best_seed = results[0]

    # Save
    all_path = os.path.join(
        args.outdir,
        f"{len(best_all)}_d{args.d_global}_10bp_barcodes_seed{best_seed}.txt",
    )
    subset_path = os.path.join(
        args.outdir,
        f"{len(best_subset)}_subset_prefix7_d{args.d_prefix}_seed{best_seed}.txt",
    )
    summary_path = os.path.join(args.outdir, "summary.txt")

    with open(all_path, "w") as f:
        for i, code in enumerate(best_all):
            f.write(f"{i},{code}\n")

    with open(subset_path, "w") as f:
        for i, code in enumerate(best_subset):
            f.write(f"{i},{code}\n")

    with open(summary_path, "w") as f:
        f.write(f"Processes: {args.processes}\n")
        f.write(f"Seeds: {seeds}\n")
        f.write(f"Best seed: {best_seed}\n")
        f.write(f"Global |all|: {len(best_all)}\n")
        f.write(f"Subset |subset|: {len(best_subset)}\n")
        f.write(f"Score (alpha*|subset| + |all|): {best_score}\n")
        f.write(
            f"d_global: {args.d_global}, d_prefix: {args.d_prefix},"
            f" alpha: {args.alpha}\n"
        )
        f.write(
            f"iters per worker: {args.iters}, subset_restarts: {args.subset_restarts}\n"
        )

    print("Saved:")
    print("  Global set:", all_path)
    print("  Subset:    ", subset_path)
    print("  Summary:   ", summary_path)
