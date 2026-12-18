#!/bin/bash
#SBATCH --job-name=survey-manuscript
#SBATCH --partition=shared
#SBATCH --constraint=intel
#SBATCH --mem=166G
#SBATCH --cpus-per-task=2
#SBATCH --time=3-00:00:00
#SBATCH --output=logs/main-%j.out
#SBATCH --error=logs/main-%j.err

# Runs the whole pipeline (_targets.R) on JHPCE, from the datasets to the
# manuscript. From the repository root:
#
#   mkdir -p logs
#   sbatch run.sbatch
#
# This job runs targets' main process, which builds most targets itself.
# crew.cluster submits the workers for the ingest's batches, the MAC chain,
# the prediction models, ABCD's spectra and icc as further SLURM jobs
# (R/cluster.R). All run on Intel nodes: code can fail with "Illegal
# instruction" on other nodes. The job can be stopped and resubmitted:
# finished targets are skipped. See README.md, "Running on JHPCE".
#
# Memory: the main process peaks while it builds datasets, the six motion
# tables in one (266 million rows). The first pilot on JHPCE (job 38445196,
# 2026-12-18) built it with 128G and used 127.28 GB of that (seff) without
# being stopped, so the job needs at most 128 GB; 166G is 1.3 times that. On
# the Mac (2026-12-17), that step's peak memory footprint was 80 to 101 GB
# over five builds (maximum resident set size 40 to 48 GB, as macOS
# compresses memory; R's own heap 37 to 54 GB). Rendering the manuscript adds
# a second R process of about 21 GB, below that peak, and the ingest's own
# steps in this process needed less than the 16G that its separate job had.
# A MaxRSS (sacct) equal to the request means the job ran at its limit; one
# well below 128 GB means the request can come down to about 1.3 times it.
#
# SURVEY_TARGETS, a comma-separated list of targets, runs only those and what
# they need, for instance:
#
#   SURVEY_TARGETS=models_check,gram_main,abcd_spectrum,ukb_events sbatch run.sbatch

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
