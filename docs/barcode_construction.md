# Barcode construction (`weighted_barcode_script.py`)

This document describes how `weighted_barcode_script.py` (in
[`multi_padlock_design/barcodes/`](../multi_padlock_design/barcodes/weighted_barcode_script.py),
backed by the algorithms in
[`barcodes.py`](../multi_padlock_design/barcodes/barcodes.py)) builds a set of
mutually-distinguishable 10-base sequencing barcodes, ready to feed into
[probe construction](snail_construction.md) as a `barcode_csv_path`.

## 1. Background: why barcode distance isn't just Hamming distance

Each gene in a panel that isn't read out by hybridization gets a **10-base
barcode** (§5 of [snail_construction.md](snail_construction.md)), decoded one
base per imaging/sequencing round. For the barcode set to work, every pair of
barcodes must stay distinguishable even if a few rounds are misread.

The naive way to guarantee that is a minimum **Hamming distance** — reject
any two barcodes that differ in too few positions. But a real misread isn't
equally likely for every pair of bases: two bases whose dyes fluoresce
similarly are confused far more often than two bases with very different
signals. So instead of (or in addition to) plain Hamming distance, this
pipeline can measure distance using each base's **predicted fluorescence**,
so barcodes are chosen to stay decodable under the failure mode that
actually happens on the microscope, not just under an abstract edit-distance
model.

The output is a codebook (list of barcodes) plus a **prefix-distinct
subset** — barcodes that are already distinguishable after only the first 7
of the 10 rounds (see §8).

## 2. Quickstart

```bash
python multi_padlock_design/barcodes/weighted_barcode_script.py \
  --d-global 4 \
  --method farthest_first_greedy \
  --metric weighted_hamming
```

This builds its own candidate pool internally (§4) — no input file is
needed. It writes everything to a fresh directory named
`10-mer-weighted_panel_{d_global}_{method}_{metric}` inside the current
working directory (§9). For a batch sweep over several `d_global` values on
SLURM, see [`scripts/sweep_weighted_barcodes.sh`](../scripts/sweep_weighted_barcodes.sh).

## 3. Inputs

| Input | Purpose | Loaded by |
|---|---|---|
| `--d-global` (required) | Minimum pairwise distance the final codebook must satisfy | `run()` |
| `--d-prefix` | Minimum pairwise distance for the 7-base prefix subset (§8); defaults to `d_global - 1` | `run()` / CLI |
| `--method` | Codebook-construction strategy (§6) | `run()` |
| `--metric` | Distance metric: `weighted_hamming` (default), `cosine_similarity`, or `omp` (§5) | `run()` |
| `--restarts` / `--max-passes` / `--subset-restarts` | Randomized-restart counts for selection / refinement / prefix-subset search | `run()` |
| `barcode_cluster_means_denoised_normalised.npy`, `barcode_cluster_means_denoised.npy` | Predicted per-round, per-base, per-channel fluorescence, shape `(14, 4, 4)` — see §5 | loaded by `run()` depending on `--metric` |
| Candidate library | Not a file — built fresh every run by `make_constrained_library(10)` (§4) | `run()` |

Note that `--metric` here only offers the three fluorescence-weighted
metrics. Plain `"hamming"` (no fluorescence data needed at all) is only
available through `barcodes.py`'s own generic CLI (§13).

## 4. Candidate library

`bar.make_constrained_library(10)` enumerates **all** 4¹⁰ = 1,048,576 10-mers
over `ACGT` and keeps only those that:

- contain no homopolymer run of 3+ identical bases (no `AAA`, `TTT`, `CCC`,
  or `GGG`), and
- use at least 3 distinct bases.

No distance constraint is applied yet — that's the job of the selection step
(§6). This filtered pool (candidates) is rebuilt from scratch on every run;
it isn't cached to disk.

## 5. Distance metrics

All four metrics are dispatched through `bar.get_distance_fns(metric,
dist_table)`. Three of them need a **distance table** — a `(4, 4,
n_rounds)` array, indexed with `BASE2INT` (`A=0, C=1, G=2, T=3`), giving the
distance between every pair of bases at every round — built from the
fluorescence `.npy` files (each `(14, 4, 4)`: 14 rounds × 4 bases × 4
channels; only the first `n_rounds=10` are used). The base axis of the raw
`.npy` files is ordered `["G","T","A","C"]` (`FLUORESCENCE_BASE_ORDER`); the
table builders re-permute it to `BASE2INT` order internally.

| `--metric` | What it measures | dist_table builder | Fluorescence file | Cost model |
|---|---|---|---|---|
| `hamming` *(not exposed on this CLI, see §13)* | Plain 0/1 mismatch count | — | — | Pure sequence distance, ignores optics entirely |
| `weighted_hamming` | Per-round **Euclidean distance** between two bases' *normalised* fluorescence, summed over rounds | `base_pair_distance_table` | `..._denoised_normalised.npy` | Good general default; distinguishes bases by their per-round channel mixture and relative brightness |
| `cosine_similarity` | Per-round `1 - cosine similarity` between two bases' fluorescence **directions** (magnitude ignored), summed over rounds | `base_pair_cosine_distance_table` | `..._denoised.npy` | Cares only about which channel(s) a base lights up in per round, not how bright |
| `omp` | `1 - cosine similarity` between two barcodes' **full** concatenated (10-round × 4-channel) fluorescence trace, computed in one shot rather than round-by-round | `base_pair_omp_dot_table` | `..._denoised.npy` | The only metric sensitive to fluorescence *decay across rounds*; most faithful to how a real spectral-unmixing basecaller would separate two barcodes, but most expensive |

`weighted_hamming` and `cosine_similarity` are computed by the exact same
per-position summation (`weighted_hamming_vectorized`); they differ only in
which table is passed in. `omp` is structurally different — it reconstructs
a single cosine similarity over the whole 40-dimensional trace from
per-round dot products, so it can't be read off as a simple sum of
per-position distances.

The three fluorescence `.npy` files are derived (not generated by any
script here) in
[`barcode_distances.ipynb`](../multi_padlock_design/barcodes/barcode_distances.ipynb):
raw measured fluorescence → denoised (exponential-decay fit per
channel/base, to remove round-to-round noise while keeping decay) →
denoised-and-normalised (each base's per-round fluorescence rescaled to sum
to 1 across channels, discarding absolute brightness).

## 6. Selection strategies (`--method`)

Every method starts from the same constrained candidate pool (§4) and runs
with randomized restarts in parallel (one worker per restart, via
`multiprocessing`), keeping the largest resulting codebook.

| `--method` | Candidate order | Accept / stop rule |
|---|---|---|
| `min_distance_greedy` | Random shuffle, fixed per restart | Accept a candidate if its distance (under `--metric`) to *every* already-chosen barcode is `>= d_global` |
| `farthest_first_greedy` | Always the remaining candidate with the largest minimum distance (under `--metric`) to the chosen set so far | Same `>= d_global` rule, but stop the whole traversal once that maximum-of-minimums drops below `d_global` — tends to spread the set out more evenly than a random shuffle |
| `furthest_first_hamming_threshold` | Same farthest-first traversal as above, ordered by `--metric` | Stop based on the candidate's minimum **plain Hamming** distance to the chosen set, not its `--metric` distance — keeps `d_global` interpretable as "at least this many base mismatches" even when `--metric` is e.g. `omp`, whose distances live on an unrelated 0-1 scale |
| `hillclimb` | N/A — uses a different pipeline entirely (below) | N/A |

`min_distance_greedy` and `farthest_first_greedy` (and
`furthest_first_hamming_threshold`) all funnel into
`bar.parallel_selection_with_refinement`, which builds an initial set per
restart with the chosen method and then immediately refines it (§7) in the
same worker.

`hillclimb` is a different, older two-stage pipeline:
`bar.parallel_greedy` first builds an ordered-greedy panel (like
`min_distance_greedy`, but without refinement), which is written to disk as
an intermediate file (§9), and *then* `bar.local_improve_simple_fast` (§7)
hill-climbs on top of it.

**`furthest_first_hamming_threshold` incorporation log.** Because this
method's traversal order and its stopping condition use two different
distance notions, `run()` also writes a `selection_order_*.csv` (§9) —
one row per barcode in the order it was added, with the `--metric` distance
to its nearest already-chosen neighbour at the moment it was added. This is
purely diagnostic; it only covers the initial farthest-first traversal, not
the refinement pass that follows.

## 7. Refinement

Two different local-search refiners exist, used by different methods:

- **`local_improvement_fast`** (used by `min_distance_greedy` /
  `farthest_first_greedy` / `furthest_first_hamming_threshold`, via
  `parallel_selection_with_refinement`): for up to `--max-passes` full
  sweeps over the *entire remaining candidate pool*, insert any candidate
  with zero distance conflicts, or perform a 1-for-1 swap if it conflicts
  with exactly one chosen barcode and removing that one restores `>= d_global`
  everywhere. Stops early if a whole pass makes no change.
- **`local_improve_simple_fast`** (used by `hillclimb`): a much longer,
  randomized loop (thousands of `--restarts`-independent iterations, not
  bounded passes) that proposes one brand-new random 10-mer per iteration
  and accepts an insertion/swap only if it improves a combined score
  (codebook size, optionally plus the prefix-subset size — see §8). This is
  the same routine used by [`snail_construction.md`](snail_construction.md)'s
  sibling scripts for pure-Hamming barcode sets.

## 8. Prefix subset & `is_7mer`

`bar.maximize_prefix_subset` finds the largest subset of the codebook whose
**first 7 bases** are still pairwise `>= d_prefix` apart, using
randomized-restart greedy selection restricted to that prefix. Barcodes in
this subset are flagged `is_7mer=True` downstream (§10) — they're
distinguishable after only 7 of the 10 imaging rounds, so imaging for those
genes can stop early, while the remaining, `is_7mer=False` barcodes need the
full 10 rounds to resolve. `d_prefix` defaults to `d_global - 1`, since fewer
positions naturally can't support as large a minimum distance.

## 9. Outputs

`run()` creates `10-mer-weighted_panel_{d_global}_{method}_{metric}/` in the
current directory and writes:

| File | Written by | When |
|---|---|---|
| `{N}_dglobal{d_global}_10bp_barcodes.txt` | `parallel_greedy`'s intermediate panel | `hillclimb` only |
| `panel_size_progress_seed{seed}.txt` | `local_improve_simple_fast`'s progress log | `hillclimb` only |
| `selection_order_{method}_{metric}.csv` | incorporation-order log (§6), columns `order, barcode, {metric}_distance_to_nearest_neighbour` | `furthest_first_hamming_threshold` only |
| `{N}_dglobal{d_global}_10bp_barcodes_improved.txt` | final codebook (`index,barcode` per line) | always |
| `{N}_subset_prefix7_dprefix{d_prefix}.txt` | final prefix-distinct subset (§8) | always |

## 10. Turning the output into a `snailmaker`-ready CSV

[snail_construction.md §2](snail_construction.md#2-inputs)'s
`barcode_csv_path` expects a CSV with columns `barcode, is_7mer, gene,
panel`, sorted with preferred (7-mer) barcodes first — `get_barcodes` just
takes the first N rows whose `gene` is still blank.

`bar.panel_dir_to_csv(panel_dir)` builds exactly that CSV from a
`10-mer-weighted_panel_*` output directory: it reads the one
`*barcodes_improved.txt` and one `*subset_prefix*.txt` file it expects to
find there, puts the prefix subset first with `is_7mer=True`, the rest of
the codebook after with `is_7mer=False`, and leaves `gene`/`panel` blank for
you to fill in. It writes `{panel_dir}/{panel_dir.name}.csv` by default.
This isn't wrapped in its own CLI — run it from a shell or short script,
e.g.:

```python
from multi_padlock_design.barcodes.barcodes import panel_dir_to_csv
panel_dir_to_csv("10-mer-weighted_panel_4_farthest_first_greedy_weighted_hamming")
```

## 11. Evaluating a barcode set

[`evaluate_barcode_distances.py`](../multi_padlock_design/barcodes/evaluate_barcode_distances.py)
is a standalone QC script — it takes any barcode list (a CSV with a
`barcode` column, or one of this pipeline's `index,barcode` txt outputs),
computes the full pairwise distance matrix under *all four* metrics, and
saves `{name}_barcode_evaluation.png`: for each metric, a histogram of
pairwise distances and of each barcode's nearest-neighbour ("weakest link")
distance, plus a sequence logo (base frequency per round) for the set.
Useful for sanity-checking a codebook before committing to it, or comparing
two runs with different `--method`/`--metric` choices.

```bash
python multi_padlock_design/barcodes/evaluate_barcode_distances.py \
  10-mer-weighted_panel_4_farthest_first_greedy_weighted_hamming/*_barcodes_improved.txt
```

## 12. Full CLI reference

```
--d-global FLOAT          required. Minimum pairwise distance for the codebook.
--d-prefix FLOAT          default: d_global - 1.
--method {farthest_first_greedy, min_distance_greedy,
          furthest_first_hamming_threshold, hillclimb}
                           default: farthest_first_greedy.
--metric {weighted_hamming, cosine_similarity, omp}
                           default: weighted_hamming.
--restarts INT             default: 20.
--max-passes INT           default: 3. (farthest_first_greedy/min_distance_greedy/
                           furthest_first_hamming_threshold only)
--subset-restarts INT      default: 8.
```

## 13. Related / legacy tools

- `barcodes.py` also has its own generic CLI (`python -m
  multi_padlock_design.barcodes.barcodes --input ...`), which is
  **hamming-only** (no fluorescence weighting) and takes an arbitrary
  pre-built barcode list via `--input` instead of building its own
  candidate pool. Use it if you already have a candidate list and just want
  plain-Hamming selection/refinement.
- `barcode_script.py` is a stale prototype (imports a module name that no
  longer matches `barcodes.py`) — not usable as-is, safe to ignore.
- `padlock_identifiers.py` and the `use_padlock_identifiers` /
  `padlock_identifier_*` settings in
  [`config.py`](../multi_padlock_design/config.py) are a **different**
  feature — short per-*padlock* (not per-gene) identifiers — and aren't part
  of this pipeline.
