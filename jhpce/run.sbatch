#!/bin/bash
#SBATCH --job-name=survey-ingest
#SBATCH --partition=shared
#SBATCH --constraint=intel
#SBATCH --mem=16G
#SBATCH --cpus-per-task=2
#SBATCH --time=3-00:00:00
#SBATCH --output=jhpce/logs/ingest-%j.out
#SBATCH --error=jhpce/logs/ingest-%j.err

# Runs the JHPCE ingest project (jhpce/_targets.R). From the repository root:
#
#   mkdir -p jhpce/logs
#   sbatch jhpce/run.sbatch
#
# This job runs targets' main process; crew submits the workers as further
# SLURM jobs (jhpce/R/controllers.R). Both run on Intel nodes: code can fail
# with "Illegal instruction" on other nodes. The job can be stopped and
# resubmitted: finished targets are skipped. See jhpce/README.md.

set -euo pipefail

cd "${SLURM_SUBMIT_DIR:-$PWD}"
mkdir -p jhpce/logs

pixi="${PIXI_EXE:-$HOME/.pixi/bin/pixi}"
"$pixi" run --frozen Rscript -e 'Sys.setenv(TAR_PROJECT = "jhpce"); targets::tar_make()'
