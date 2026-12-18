# Calls into the ingest's Python package (python/survey_ingest), through
# reticulate. Each Python function reads files and writes one parquet file,
# its target's value (stored_path(), R/ingest_config.R), so only paths,
# parameters and manifests cross from R. get_ukb_notch() (R/ukb.R) uses the
# package too.
#
# targets cannot see inside Python, so every target that calls it takes
# survey_py_env: a hash of the package's files and the versions of the Python
# packages that do the numerical work. Changing either reruns those targets.

# The folder of the project's Python: this package and the scripts of the
# prediction models (R/models.R).
SURVEY_PY <- "python"

survey_ingest <- function() {
  reticulate::import_from_path("survey_ingest", path = SURVEY_PY)
}

survey_python_files <- function() {
  list.files(
    file.path(SURVEY_PY, "survey_ingest"),
    pattern = "\\.py$",
    full.names = TRUE
  )
}

# The package's files and the versions of the Python packages that do its
# numerical work (survey_ingest.io.PACKAGES). lock is pixi.lock, passed only so
# that a change to the environment recomputes the versions.
survey_python_env <- function(py_files, lock) {
  force(lock)
  list(
    packages = unlist(survey_ingest()$io$versions()),
    files = unname(tools::md5sum(py_files))
  )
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

read_batch <- function(batch, reader, py_env) {
  out <- stored_path()
  survey_ingest()$motion$read_runs(reader, as_manifest(batch), out)
  out
}

peaks_batch <- function(raw, index, peak_col, tr, fill_null, py_env) {
  out <- stored_path()
  survey_ingest()$motion$run_peaks(raw, out, index, peak_col, tr, fill_null)
  out
}

# The notch filter's band for each task, as applied.
notch_file <- function(peaks, peak_col, tr, py_env) {
  out <- stored_path()
  survey_ingest()$motion$notch_cutoffs(
    as_paths(peaks),
    out,
    peak_col,
    "task",
    tr
  )
  out
}

notch_batch <- function(raw, notch, index, tr, fill_null, py_env) {
  out <- stored_path()
  survey_ingest()$motion$notch_runs(
    raw,
    notch,
    out,
    index,
    "task",
    tr,
    fill_null
  )
  out
}

spectrum_batch <- function(raw, index, tr, fill_null, py_env) {
  out <- stored_path()
  survey_ingest()$spectrum$spectrum_runs(raw, out, index, tr, fill_null)
  out
}

combine_parts <- function(parts, py_env) {
  out <- stored_path()
  survey_ingest()$io$combine(as_paths(parts), out)
  out
}

# One row per run of the manifest, with the rows read and status ("ok" or
# "missing").
runs_file <- function(manifest, data, index, py_env) {
  out <- stored_path()
  survey_ingest()$io$runs_table(as_manifest(manifest), data, out, index)
  out
}
