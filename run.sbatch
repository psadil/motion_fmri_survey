#!/bin/bash
#SBATCH --job-name=survey-manuscript
#SBATCH --partition=shared
#SBATCH --constraint=intel
#SBATCH --mem=166G
#SBATCH --cpus-per-task=2
#SBATCH --time=3-00:00:00
#SBATCH --output=logs/main-%j.out
#SBATCH --error=logs/main-%j.err

# The pipeline on JHPCE (README.md, "Running on JHPCE"). Code can fail with
# "Illegal instruction" on non-Intel nodes. The main process peaks while it
# builds datasets, which needed up to 128 GB; --mem is 1.3 times that.

set -euo pipefail

cd "${SLURM_SUBMIT_DIR:-$PWD}"
mkdir -p logs

# Libraries that start a thread per core of the node use the job's CPUs.
threads="${SLURM_CPUS_PER_TASK:-2}"
export OMP_NUM_THREADS="$threads" OPENBLAS_NUM_THREADS="$threads" \
  MKL_NUM_THREADS="$threads" POLARS_MAX_THREADS="$threads"

pixi="${PIXI_EXE:-$HOME/.pixi/bin/pixi}"
"$pixi" run --frozen Rscript -e '
selected <- trimws(strsplit(Sys.getenv("SURVEY_TARGETS"), ",", fixed = TRUE)[[1]])
selected <- selected[nzchar(selected)]
if (length(selected)) {
  targets::tar_make(names = tidyselect::all_of(!!selected))
} else {
  targets::tar_make()
}'
