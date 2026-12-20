#!/bin/bash
#SBATCH --job-name=survey-render
#SBATCH --partition=shared
#SBATCH --constraint=intel
#SBATCH --mem=30G
#SBATCH --cpus-per-task=1
#SBATCH --time=02:00:00
#SBATCH --output=logs/render-%j.out
#SBATCH --error=logs/render-%j.err

# Renders the manuscript from the targets store once run.sbatch has built
# everything else. shortcut = TRUE skips checking the targets upstream of
# report, so this job never builds them, and use_crew = FALSE starts no
# workers. Quarto's R process peaks at about 21 GB and everything else stays
# near 1 GB; --mem is 1.3 times the total.

set -euo pipefail

cd "${SLURM_SUBMIT_DIR:-$PWD}"
mkdir -p logs

export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  POLARS_MAX_THREADS=1

pixi="${PIXI_EXE:-$HOME/.pixi/bin/pixi}"
"$pixi" run --frozen Rscript -e \
  'targets::tar_make(names = "report", shortcut = TRUE, use_crew = FALSE)'
