#!/bin/bash
# Fit the HCPYA prediction models (tools/lrr.py), one scan length per array task.
#
# Submit from the repository root once data/model_pool.parquet and data/fc
# are in place (see README.md, "Model performance (HCPYA)"):
#
#   mkdir -p data/logs
#   sbatch --array=28 tools/run_lrr.sbatch --iters 0 1   # pilot: 58 min, 2 splits
#   sbatch tools/run_lrr.sbatch                          # all 29 lengths
#
# Arguments after the script name are passed to tools/lrr.py (for example,
# --fc /path/to/fc). Finished splits are skipped, so the full run reuses the
# pilot's. Each task loads about 0.6 GB of FC and fits 2 groups x 50 splits,
# which took about 25 min on a laptop (Apple M-series, 4 threads); the limits
# below leave room for slower nodes.
#
#SBATCH --job-name=lrr
#SBATCH --array=0-28
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --time=06:00:00
#SBATCH --output=data/logs/lrr_%A_%a.log
# JHPCE: jobs on the other nodes fail with "Illegal instruction".
#SBATCH --constraint=intel
##SBATCH --partition=<partition>

set -euo pipefail

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export OPENBLAS_NUM_THREADS="$OMP_NUM_THREADS"
export MKL_NUM_THREADS="$OMP_NUM_THREADS"

# The environment's Python, not `pixi run`: every task running pixi would check,
# and could reinstall, the shared environment while other tasks import from it.
PYTHON=.pixi/envs/models/bin/python
if [[ ! -x $PYTHON ]]; then
	echo "$PYTHON not found: run 'pixi install -e models' on a login node first" >&2
	exit 1
fi
"$PYTHON" tools/lrr.py "$SLURM_ARRAY_TASK_ID" "$@"
