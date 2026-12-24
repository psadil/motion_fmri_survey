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

# Each run is filtered with notch's band for its level of band_by. band_stop is
# one of the filters in python/survey_ingest/motion.py (BAND_STOPS).
notch_batch <- function(
  raw,
  notch,
  index,
  tr,
  fill_null,
  py_env,
  band_by = "task",
  band_stop = "pymrimisc"
) {
  out <- stored_path()
  survey_ingest()$motion$notch_runs(
    raw,
    notch,
    out,
    index,
    band_by,
    tr,
    fill_null,
    band_stop
  )
  out
}

# The ABCC's bands, in the form of notch_file()'s.
abcc_notch_file <- function(bands) {
  bands |>
    dplyr::transmute(ses, lower = lower_bpm / 60, upper = upper_bpm / 60) |>
    write_parquet_atomic(stored_path())
}

CHECK_RUNS <- 25L
CHECK_TOLERANCE <- 0.001
CHECK_AGREE <- 0.99

# Compares motion computed from the transforms (manifest) with that in other
# files made from the same fMRIPrep output (files, a manifest too; made_by names
# them), in CHECK_RUNS runs of each session and task
# (python/survey_ingest/check.py). Stops unless rmsd and framewise displacement
# are within CHECK_TOLERANCE mm at every volume, in CHECK_AGREE of the runs. With
# notch, that includes framewise displacement filtered as notch_batch() does.
check_motion <- function(
  manifest,
  files,
  made_by,
  tr,
  py_env,
  notch = NULL,
  band_by = NULL
) {
  both <- manifest |>
    dplyr::inner_join(
      dplyr::select(files, dplyr::all_of(INDEX$bids), other = path),
      by = INDEX$bids
    ) |>
    dplyr::slice_sample(n = CHECK_RUNS, by = c(ses, task))
  if (nrow(both) == 0) {
    stop("No run has both transforms and motion from ", made_by, call. = FALSE)
  }
  tmp <- tempfile(fileext = ".parquet")
  on.exit(unlink(tmp), add = TRUE)
  survey_ingest()$check$compare(as_manifest(both), tmp, tr, notch, band_by)
  measures <- c("rmsd", "fd", if (!is.null(notch)) "fd_filtered")
  runs <- arrow::read_parquet(tmp) |>
    dplyr::mutate(
      agrees = dplyr::if_all(dplyr::all_of(measures), \(x) {
        dplyr::coalesce(x < CHECK_TOLERANCE, FALSE)
      })
    )
  result <- runs |>
    dplyr::summarise(
      runs = dplyr::n(),
      agree = sum(agrees),
      other_length = sum(n_volumes != n_other),
      dplyr::across(dplyr::all_of(measures), \(x) {
        if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
      }),
      mean_fd_change = stats::median(mean_fd - mean_fd_other),
      .by = c(ses, task)
    ) |>
    dplyr::arrange(ses, task)
  if (mean(runs$agrees) < CHECK_AGREE) {
    stop(
      "The transforms give the motion from ",
      made_by,
      " in only ",
      sum(runs$agrees),
      " of ",
      nrow(runs),
      " runs:\n",
      paste(
        utils::capture.output(print(as.data.frame(result), digits = 3)),
        collapse = "\n"
      ),
      call. = FALSE
    )
  }
  result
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
