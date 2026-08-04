#!/bin/bash
#SBATCH --job-name=weighted_barcode_sweep
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --time=8:00:00
#SBATCH --mem=16G
#SBATCH --partition=ncpu
#SBATCH --array=1-9
#SBATCH --output=%x_%A_%a.out

set -euo pipefail

# Call the env's interpreter by absolute path rather than `conda activate
# multi-padlock-design` — name-based activation resolves envs_dirs relative
# to $HOME, which SLURM jobs can see as a different path (e.g. /camp/home/...
# vs /nemo/lab/.../home/users/...) than the one this env actually lives under,
# causing it to silently fall back to the base Anaconda interpreter.
PYTHON=/nemo/lab/znamenskiyp/home/users/colasa/.conda/envs/multi-padlock-design/bin/python

# prevent oversubscription (each worker is a process)
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

cd /nemo/lab/znamenskiyp/home/shared/code/multi_padlock_design

echo "Node: $(hostname)"
echo "python: $PYTHON"
"$PYTHON" -c "import multi_padlock_design; print('multi_padlock_design:', multi_padlock_design.__file__)"

# bash's $(( )) is integer-only, so use awk for the /10 and -0.1 float math
D_GLOBAL=$(awk "BEGIN{print ($SLURM_ARRAY_TASK_ID/100)+0.2}")
D_PREFIX=$(awk "BEGIN{print $D_GLOBAL-0.1}")

"$PYTHON" multi_padlock_design/barcodes/weighted_barcode_script.py \
  --d-global "$D_GLOBAL" \
  --d-prefix "$D_PREFIX" \
  --metric "omp"
