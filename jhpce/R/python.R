# Calls into the Python package in jhpce/python (survey_ingest), through
# reticulate. Each Python function reads files and writes one parquet file,
# so only paths, parameters and manifests cross from R.
#
# targets cannot see inside Python, so every target that calls it takes
# py_env: a hash of the package's files and the versions of the Python
# packages that do the numerical work. Changing either reruns those targets.

PY_PATH <- "jhpce/python"
PY_PACKAGES <- c(
  "numpy",
  "scipy",
  "pandas",
  "polars",
  "nitime",
  "nibabel",
  "pymrimisc"
)

python_files <- function() {
  list.files(
    file.path(PY_PATH, "survey_ingest"),
    pattern = "\\.py$",
    full.names = TRUE
  )
}

# lock is pixi.lock, passed only so that a change to the environment
# recomputes the versions.
python_env <- function(py_files, lock) {
  force(lock)
  metadata <- reticulate::import("importlib.metadata")
  list(
    python = reticulate::py_config()$version,
    packages = vapply(PY_PACKAGES, metadata$version, character(1)),
    files = unname(tools::md5sum(py_files))
  )
}

ingest <- function() {
  reticulate::import_from_path("survey_ingest", path = PY_PATH)
}

work_file <- function(dataset, step, name) {
  file.path(WORK, dataset, step, name)
}

derived_file <- function(name) {
  file.path(DERIVED, paste0(name, ".parquet"))
}

batch_name <- function(batch) {
  sprintf("%05d.parquet", batch$batch[[1]])
}

# Paths as a Python list. targets names the values of a dynamic target's
# branches, and reticulate passes a named list as a dict.
as_paths <- function(x) {
  as.list(unname(x))
}

# A manifest as Python receives it: a named list of columns.
as_manifest <- function(d) {
  as.list(dplyr::select(d, -dplyr::any_of(c("batch", "tar_group"))))
}

read_batch <- function(batch, dataset, reader, py_env) {
  out <- work_file(dataset, "raw", batch_name(batch))
  ingest()$motion$read_runs(reader, as_manifest(batch), out)
  out
}

peaks_batch <- function(raw, dataset, index, peak_col, tr, fill_null, py_env) {
  out <- work_file(dataset, "peaks", basename(raw))
  ingest()$motion$run_peaks(raw, out, index, peak_col, tr, fill_null)
  out
}

# The notch filter's band for each task, as applied (data/derived/<ds>_notch).
notch_file <- function(peaks, dataset, peak_col, tr, py_env) {
  out <- derived_file(paste0(dataset, "_notch"))
  ingest()$motion$notch_cutoffs(as_paths(peaks), out, peak_col, "task", tr)
  out
}

notch_batch <- function(raw, notch, dataset, index, tr, fill_null, py_env) {
  out <- work_file(dataset, "notched", basename(raw))
  ingest()$motion$notch_runs(raw, notch, out, index, "task", tr, fill_null)
  out
}

spectrum_batch <- function(raw, dataset, index, tr, fill_null, py_env) {
  out <- work_file(dataset, "spectrum", basename(raw))
  ingest()$spectrum$spectrum_runs(raw, out, index, tr, fill_null)
  out
}

combine_parts <- function(parts, out, py_env) {
  ingest()$io$combine(as_paths(parts), out)
  out
}

# One row per run of the manifest, with the rows read and status ("ok" or
# "missing").
runs_file <- function(manifest, data, dataset, index, py_env) {
  out <- derived_file(paste0(dataset, "_runs"))
  ingest()$io$runs_table(as_manifest(manifest), data, out, index)
  out
}
