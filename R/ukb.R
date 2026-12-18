get_ukb <- function(src, exclusion) {
  arrow::open_dataset(src) |>
    dplyr::filter(t > 0) |>
    dplyr::mutate(time = t * 0.735, ped = "AP", scan = 1L) |>
    dplyr::collect() |>
    add_run() |>
    do_casting() |>
    dplyr::anti_join(exclusion, by = dplyr::join_by(sub, ses)) |>
    truncate_to_modal_lengths()
}

# The jhpce project's Python package (jhpce/python/survey_ingest), through
# reticulate.
SURVEY_PY <- "jhpce/python"
UKB_TR <- 0.735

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
# numerical work, as in jhpce/R/python.R: a change to either recomputes
# get_ukb_notch(). lock is pixi.lock, passed only so that a change to the
# environment recomputes the versions.
survey_python_env <- function(py_files, lock) {
  force(lock)
  list(
    packages = unlist(survey_ingest()$io$versions()),
    files = unname(tools::md5sum(py_files))
  )
}

# The band that data/motion/gather.py removed from UKB's motion parameters,
# for the filter table (tbl-filters). gather.py did not save it, so it is
# recomputed from the legacy file's raw parameters with the jhpce project's
# Python code, whose peaks and band follow gather.py's: each run's peak between
# 0.1 and 0.6 Hz, and for each task a band from the median to the 75th
# percentile of participants' median peaks. To check that this is the band
# that was applied, the runs of the first n_check participants are filtered
# with it, which must reproduce the legacy file's filtered parameters.
# Participants are read in batches to bound memory.
get_ukb_notch <- function(src, py_env, n_batches = 20L, n_check = 50L) {
  force(py_env)
  ingest <- survey_ingest()
  index <- c("sub", "ses", "task")
  params <- c("trans_x", "trans_y", "trans_z", "rot_x", "rot_y", "rot_z")
  filtered <- paste0(params, "_filtered")
  work <- tempfile("ukb_notch_")
  dir.create(work)
  on.exit(unlink(work, recursive = TRUE), add = TRUE)
  path <- function(name) file.path(work, paste0(name, ".parquet"))

  d <- arrow::open_dataset(src)
  subs <- d |>
    dplyr::distinct(sub) |>
    dplyr::collect() |>
    dplyr::pull(sub) |>
    sort()
  batches <- split(subs, cut(seq_along(subs), n_batches, labels = FALSE))
  peaks <- vapply(
    seq_along(batches),
    function(i) {
      batch <- batches[[i]]
      raw <- path(paste0("raw_", i))
      d |>
        dplyr::filter(sub %in% batch) |>
        dplyr::select(tidyselect::all_of(c(index, "t", "trans_y"))) |>
        dplyr::compute() |>
        arrow::write_parquet(raw)
      out <- path(paste0("peaks_", i))
      ingest$motion$run_peaks(raw, out, index, "trans_y", UKB_TR, "none")
      out
    },
    character(1)
  )
  band <- path("band")
  ingest$motion$notch_cutoffs(as.list(peaks), band, "trans_y", "task", UKB_TR)

  check <- head(subs, n_check)
  legacy <- d |> dplyr::filter(sub %in% check)
  legacy |>
    dplyr::select(tidyselect::all_of(c(index, "t", params, "rmsd"))) |>
    dplyr::compute() |>
    arrow::write_parquet(path("check"))
  ingest$motion$notch_runs(
    path("check"),
    band,
    path("check_notched"),
    index,
    "task",
    UKB_TR,
    "none"
  )
  both <- dplyr::inner_join(
    arrow::read_parquet(
      path("check_notched"),
      col_select = tidyselect::all_of(c(index, "t", filtered))
    ),
    legacy |>
      dplyr::select(tidyselect::all_of(c(index, "t", filtered))) |>
      dplyr::collect(),
    by = c(index, "t"),
    suffix = c("_ours", "_legacy"),
    unmatched = "error",
    relationship = "one-to-one"
  )
  difference <- max(abs(
    as.matrix(both[paste0(filtered, "_ours")]) -
      as.matrix(both[paste0(filtered, "_legacy")])
  ))
  if (!(difference < 1e-9)) {
    stop(
      "The recomputed UKB band does not reproduce the legacy file's filtered ",
      "parameters (largest difference ",
      signif(difference, 3),
      ").",
      call. = FALSE
    )
  }
  tibble::as_tibble(arrow::read_parquet(band))
}

get_ukb_exclusion <- function(bulk) {
  get_ukb_demographics(bulk = bulk) |>
    dplyr::filter(is.na(sex) | is.na(bmi) | is.na(age)) |>
    dplyr::distinct(sub, ses)
}


get_ukb_design <- function() {
  # readr::read_tsv(
  #   "data/ukb/design.mat",
  #   skip = 5,
  #   col_names = FALSE,
  #   col_select = c("X1", "X2", "X3", "X4"),
  #   col_types = "dddd") |>
  #   dplyr::mutate(
  #     dplyr::across(
  #       tidyselect::everything(),
  #       \(x) scale(x) * .1),
  #     t = 1:dplyr::n()
  #     )

  # https://git.fmrib.ox.ac.uk/falmagro/UK_biobank_pipeline_v_1/-/tree/master/bb_data
  # tibble::tibble(
  #   faces = c(21, 50, 121, 150, 221) / .735,
  #   shapes = c(0, 71, 100, 171, 200) / .735,
  #   duration = 21 / .735
  # ) |>
  #   tidyr::pivot_longer(
  #     c(faces, shapes),
  #     values_to = "onset",
  #     names_to = "Block")
  #
  readr::read_tsv(
    "https://git.fmrib.ox.ac.uk/falmagro/UK_biobank_pipeline_v_1/-/raw/master/bb_data/task-hariri_events.tsv?inline=false",
    show_col_types = FALSE
  ) |>
    dplyr::select(onset, duration, type = Stimulus)
}


get_ukb_responses <- function(src) {
  txt <- rprime::read_eprime(src) |> rprime::FrameList()

  txt |>
    rprime::to_data_frame() |>
    tibble::as_tibble() |>
    dplyr::filter(Running == "SessionSelectionList") |>
    dplyr::select(
      Procedure,
      Sample,
      RunTrialNumber,
      starts_with("Experimenter")
    ) |>
    dplyr::mutate(
      onset = as.numeric(ExperimenterWindow.OnsetTime),
      onset = onset - min(onset, na.rm = TRUE),
      onset = onset / 1000,
      task = "faces/shapes"
    ) |>
    dplyr::filter(Procedure == "TrialsPROC") |>
    dplyr::select(onset, task)
}

get_ukb_demographics <- function(bulk) {
  ages <- duckplyr::read_parquet_duckdb(bulk) |>
    dplyr::select(sub = eid, age_2 = f.21003.2.0, age_3 = f.21003.3.0) |>
    tidyr::pivot_longer(
      c(tidyselect::ends_with("_2"), tidyselect::ends_with("_3")),
      names_to = "ses",
      values_to = "age",
      names_prefix = "age_",
      values_ptypes = numeric()
    ) |>
    dplyr::mutate(ses = as.integer(ses))

  duckplyr::read_parquet_duckdb(bulk) |>
    dplyr::select(
      sub = eid,
      sex = f.31.0.0,
      bmi_2 = f.21001.2.0,
      bmi_3 = f.21001.3.0
    ) |>
    tidyr::pivot_longer(
      c(tidyselect::ends_with("_2"), tidyselect::ends_with("_3")),
      names_to = "ses",
      values_to = "bmi",
      names_prefix = "bmi_",
      values_ptypes = numeric()
    ) |>
    dplyr::mutate(ses = as.integer(ses)) |>
    dplyr::left_join(ages, by = dplyr::join_by(sub, ses)) |>
    do_casting()
}
