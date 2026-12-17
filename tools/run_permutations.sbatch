#!/bin/bash
# Permutation test of the difference in accuracy between the motion groups
# (tools/permute_lrr.py), with the permutations dealt across array tasks.
#
# Submit from the repository root once data/model_pool.parquet (with its
# sibtype column) and data/fc are in place (see README.md, "Permutation test
# (HCPYA)"):
#
#   mkdir -p data/logs
#   sbatch --array=0-1 tools/run_permutations.sbatch --n-perm 1   # pilot: observed + 1
#   sbatch tools/run_permutations.sbatch                          # 2,000 permutations
#   .pixi/envs/models/bin/python tools/permute_lrr.py --status    # tasks to rerun
#
# Arguments after the script name are passed to tools/permute_lrr.py (for
# example, --scheme family). Task i runs permutations i, i + 100, i + 200, ...,
# so keep --n-tasks at 100 when resubmitting some tasks (for example,
# --array=3,17). Finished permutations are skipped, so the full run reuses the
# pilot's. Each task runs 20 or 21 permutations. On a laptop core, each
# permutation took about 1 min (2 groups x 10 splits), so a task took about
# 20 min. The first tasks also compute the Gram matrix from data/fc (about
# 0.6 GB), which later tasks read from data/permutations. The limits below
# leave room for slower nodes.
#
#SBATCH --job-name=perm
#SBATCH --array=0-99
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=03:00:00
#SBATCH --output=data/logs/perm_%A_%a.log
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
"$PYTHON" tools/permute_lrr.py "$SLURM_ARRAY_TASK_ID" --n-tasks 100 "$@"
