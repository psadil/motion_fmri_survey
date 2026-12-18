# Each function takes py_env (survey_py_env), unused, so that a change to the
# Python package or its dependencies reruns the targets that call it.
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

# lock (pixi.lock) is passed only so that a change to the environment
# recomputes the versions.
survey_python_env <- function(py_files, lock) {
  force(lock)
  list(
    packages = unlist(survey_ingest()$io$versions()),
    files = unname(tools::md5sum(py_files))
  )
}

# reticulate would pass the named values of a dynamic target's branches as a
# dict.
as_paths <- function(x) {
  as.list(unname(x))
}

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

runs_file <- function(manifest, data, index, py_env) {
  out <- stored_path()
  survey_ingest()$io$runs_table(as_manifest(manifest), data, out, index)
  out
}
