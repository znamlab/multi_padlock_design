# Barcode construction

This document describes how the sequencing barcodes used by
[probe construction](snail_construction.md) (`barcode_csv_path`) are made.

Each gene in a panel that isn't read out by hybridization gets a **10-base
barcode**, decoded one base per imaging round. Every pair of barcodes must
stay distinguishable even if some rounds are misread. A misread is not
equally likely for every pair of bases: bases whose dyes fluoresce similarly
are confused far more often. The pipeline therefore uses the **predicted
fluorescence** of each base in each round to judge how separable two
barcodes really are, while still guaranteeing a minimum number of base
mismatches.

The code lives in
[`multi_padlock_design/barcodes/`](../multi_padlock_design/barcodes/):

| File | Role |
|---|---|
| [`weighted_barcode_script.py`](../multi_padlock_design/barcodes/weighted_barcode_script.py) | CLI entry point (`run()`) |
| [`barcodes.py`](../multi_padlock_design/barcodes/barcodes.py) | Candidate library, distance metrics, selection and refinement algorithms, `panel_dir_to_csv` |
| [`evaluate_barcode_distances.py`](../multi_padlock_design/barcodes/evaluate_barcode_distances.py) | QC plots for any barcode set |
| [`barcode_distances.ipynb`](../multi_padlock_design/barcodes/barcode_distances.ipynb) | Derives the fluorescence `.npy` files (one-off) |
| [`scripts/sweep_weighted_barcodes.sh`](../scripts/sweep_weighted_barcodes.sh) | **The normal way to run it** (SLURM) |

## 1. Normal use

```bash
sbatch scripts/sweep_weighted_barcodes.sh
```

The script is a SLURM array (`--array=3-4`). Each task runs, from the repo
root:

```bash
python multi_padlock_design/barcodes/weighted_barcode_script.py \
  --d-global $SLURM_ARRAY_TASK_ID \
  --d-prefix $((SLURM_ARRAY_TASK_ID - 1)) \
  --method furthest_first_hamming_threshold \
  --metric omp \
  --restarts 40
```

That is, the standard configuration is:

- **`--metric omp`**: barcodes are compared by the cosine distance between
  their full predicted fluorescence traces (§3).
- **`--method furthest_first_hamming_threshold`**: barcodes are added in
  "most OMP-distinct first" order, but a barcode is admissible only if it
  has at least `d_global` **base mismatches** with every barcode already
  chosen (§4). `d_global` is therefore a Hamming distance (3 or 4), and the
  OMP distance only decides the order.

Each task writes a directory
`10-mer-weighted_panel_{d_global}_furthest_first_hamming_threshold_omp/`
in the repo root (`d_global` is printed as a float, e.g. `4.0`). The current
production set is
`10-mer-weighted_panel_4.0_furthest_first_hamming_threshold_omp/`.

To change the configuration, edit the `--array` range or the arguments in the
`.sh` script.

## 2. Candidate library

`make_constrained_library(10)` enumerates all 4¹⁰ = 1,048,576 10-mers and
keeps those that:

- contain no homopolymer run of 3 or more (`AAA`, `CCC`, `GGG`, `TTT`), and
- use at least 3 distinct bases.

It is rebuilt on every run, not cached.

## 3. The OMP distance

The fluorescence model is `barcode_cluster_means_denoised.npy`, shape
`(14, 4, 4)` (rounds × bases × channels; the base axis is ordered
`G, T, A, C`, see `FLUORESCENCE_BASE_ORDER`). Only the first 10 rounds are
used. It was derived from the measured `barcode_cluster_means.npy` in
`barcode_distances.ipynb` by fitting an exponential decay per channel and
base, which removes round-to-round noise but keeps the signal decay.

For two barcodes, the OMP distance is

```
1 - cosine_similarity(trace_a, trace_b)
```

where each trace is the barcode's predicted signal concatenated over all
10 rounds × 4 channels (40 values). Because it uses the full trace, it is
sensitive to the decay of brightness across rounds and is the closest proxy
for how a spectral-unmixing basecaller would separate the two barcodes.
Distances lie on a 0–1 scale (in practice roughly 0.1–0.3 between
nearest neighbours), not a count of mismatches.

`base_pair_omp_dot_table` precomputes per-round, per-base-pair dot products
and squared norms, so `omp_vectorized` can compute one barcode against the
whole candidate pool without materialising traces.

## 4. Selection: `furthest_first_hamming_threshold`

`parallel_selection_with_refinement` runs `--restarts` independent restarts
in parallel (one process per restart, using `SLURM_CPUS_PER_TASK`) and keeps
the largest result. Each restart (`_worker_selection_refine`):

1. **Farthest-first traversal** (`furthest_first_hamming_threshold`).
   Start from a random candidate. At each step, consider only the remaining
   candidates whose minimum Hamming distance to the chosen set is still at least
   `d_global`. Among those, add the one with the largest minimum OMP distance
   to the chosen set. Stop when no candidate is Hamming-feasible. The
   OMP distance each barcode had when it was added is recorded.
2. **Refinement** (`local_improvement_fast`, up to `--max-passes` sweeps
   over the whole pool, **using plain Hamming distance**): insert any
   candidate with no conflicts, or swap it in when it conflicts with exactly
   one chosen barcode and the swap keeps every pair at least `d_global` apart.
   This grows the set but ignores OMP. Refinement-added barcodes are
   appended to the end of the codebook.

Consequently the **early barcodes of the traversal are the most
OMP-distinct**, and that ordering is what downstream selection relies on
(§6).

## 5. Outputs

| File | Contents |
|---|---|
| `selection_order_furthest_first_hamming_threshold_omp.csv` | The traversal from step 1 of the best restart, in order: `order, barcode, omp_distance_to_nearest_neighbour` (OMP distance to the nearest already-chosen barcode at the moment it was added; blank for the seed). Does **not** include barcodes added by refinement. |
| `{N}_dglobal{d}_10bp_barcodes_improved.txt` | Final codebook after refinement (`index,barcode`) |
| `{N}_subset_prefix7_dprefix{d_prefix}.txt` | Prefix-distinct subset (see caveat below) |

For the production run: 1503 barcodes in the traversal, 1713 after
refinement.

**Prefix-subset caveat.** `maximize_prefix_subset` looks for barcodes whose
first 7 bases are pairwise at least `d_prefix` apart **under `--metric`**. With
`omp`, distances never reach `d_prefix = d_global - 1` (≥ 2), so the subset
contains a single barcode and no barcode gets `is_7mer=True`. Treat this
file as meaningless for OMP runs.

## 6. From output to the probe-design CSV

The CSV that probe design currently uses is the traversal file with extra
columns added **by hand, outside this repository's code**, documented in
`selection_order_furthest_first_hamming_threshold_omp_README.txt` in the
output directory:

| Column | Meaning |
|---|---|
| `omp_distance_during_selection` | The selection-time OMP distance (renamed from the script's column) |
| `omp_distance_to_nearest_neighbour` | Nearest-neighbour OMP distance recomputed over all 1503 barcodes |
| `is_omp_far` | That distance is at least 0.26 (no barcodes qualify) |
| `omp_distance_to_nearest_neighbour_subset`, `is_omp_far_subset` | Restrict to barcodes whose selection-time distance is greater than 0.26 (plus the seed): 315 barcodes. Recompute nearest-neighbour distance within that subset; `is_omp_far_subset` is True when it's at least 0.26. |
| `gene`, `panel` | Blank, for assignment |
| `is_7mer` | All False (see §5 caveat) |

0.26 is an analysis choice, not a pipeline parameter.

In [`makesnails.py`](../multi_padlock_design/snail_probes/makesnails.py),
`snailmaker(..., barcode_type='hamming_threshold_omp')` (the default) makes
`get_barcodes` keep only `is_omp_far_subset == True` rows and take the
first N with a blank `gene`, in file (traversal) order. The
`omp_distance_to_nearest_neighbour_subset` and `is_omp_far_subset` values
are carried into the panel's `assigned_barcodes.csv`.

> **Reproducibility gap:** the step that produces these extra columns is not
> in the codebase. To regenerate the CSV from a new run you must re-implement
> it from the README description (pairwise OMP distances are available via
> `evaluate_barcode_distances.pairwise_omp_distances`).

For non-OMP runs, `barcodes.panel_dir_to_csv(panel_dir)` builds a CSV with
columns `barcode, is_7mer, gene, panel` from the `*_improved.txt` and
`*_subset_prefix*.txt` files (prefix subset first, `is_7mer=True`). Use it
with `barcode_type=None`.

## 7. Checking a barcode set

```bash
python multi_padlock_design/barcodes/evaluate_barcode_distances.py \
  10-mer-weighted_panel_4.0_furthest_first_hamming_threshold_omp/*_barcodes_improved.txt
```

The script accepts a CSV with a `barcode` column or an `index,barcode` txt.
It writes `{name}_barcode_evaluation.png`, which has, for each of `hamming`,
`weighted_hamming`, `cosine_similarity` and `omp`, histograms of all pairwise
distances and of each barcode's nearest-neighbour distance, plus a sequence
logo.

## 8. Other options (not the normal path)

`weighted_barcode_script.py` exposes more choices than the `.sh` script uses:

```
--d-global FLOAT        required. Minimum pairwise distance.
--d-prefix FLOAT        default d_global - 1.
--method                farthest_first_greedy (CLI default) | min_distance_greedy |
                        furthest_first_hamming_threshold | hillclimb
--metric                weighted_hamming (CLI default) | cosine_similarity | omp
--restarts INT          default 20.
--max-passes INT        default 3.
--subset-restarts INT   default 8.
```

Note that the CLI defaults are *not* the normal configuration; always pass
`--method` and `--metric` explicitly, or use the `.sh` script.

- **Metrics.** `weighted_hamming` sums, over rounds, the Euclidean distance
  between two bases' normalised fluorescence
  (`barcode_cluster_means_denoised_normalised.npy`, via
  `base_pair_distance_table`). `cosine_similarity` sums per-round
  `1 - cosine` between bases (`base_pair_cosine_distance_table`). Both are
  per-position sums, so `d_global` is on their own scale.
- **`min_distance_greedy` / `farthest_first_greedy`** threshold on
  `--metric` itself rather than on Hamming distance. Refinement then uses
  the same metric.
- **`hillclimb`**: `parallel_greedy` (shuffled greedy), then the randomized
  `local_improve_simple_fast`. Writes an extra intermediate
  `{N}_dglobal{d}_10bp_barcodes.txt` and `panel_size_progress_seed*.txt`.

`padlock_identifiers.py` (and the `padlock_identifier_*` settings in
[`config.py`](../multi_padlock_design/config.py)) is a separate feature,
short per-padlock identifiers, and reuses `multi_restart_greedy` from
`barcodes.py`. It isn't part of this pipeline.
