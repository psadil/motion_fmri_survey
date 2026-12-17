# File lists ("manifests"), built without crawling the file system. On JHPCE's
# DCS storage each metadata operation takes about 30 ms, so listing a
# dataset's run folders takes minutes to hours. Instead the lists come from
# files that ship with the data: NDA's package list (HCPA, HCPD), the session
# summaries (HCPYA) and the datalad index (SpaceTop). ABCC ships no list, so
# it is listed once, in parallel SLURM jobs.
#
# A manifest has one row per file to read: the entities that identify it in
# the outputs, and path. Manifests are ordinary targets: targets never checks
# them against the disk again. After a release changes, rebuild them with
# tar_invalidate() (see jhpce/README.md). A file that a manifest lists but
# the disk lacks is skipped and marked "missing" in the dataset's runs table.

# Task names as the legacy scripts matched them in the run folder names; the
# first match is the task.
HCP_TASKS <- list(
  hcpa = "REST1|REST2|CARIT|FACENAME|VISMOTOR",
  hcpd = "REST1a|REST1b|REST1|REST2a|REST2b|REST2|CARIT|EMOTION|GUESSING",
  hcpya = "REST1|REST2|RELATIONAL|EMOTION|MOTOR|GAMBLING|LANGUAGE|SOCIAL|WM"
)

# HCP Lifespan (HCPA, HCPD) -------------------------------------------------

# NDA's list of the files in the download, shipped with it.
nda_package_list <- function(root) {
  file.path(root, "sourcedata", "package_file_metadata.txt.gz")
}

# The minimally processed results, as paths relative to root/sourcedata.
read_nda_results <- function(package_list) {
  aliases <- readr::read_csv(
    package_list,
    col_select = "DOWNLOAD_ALIAS",
    col_types = readr::cols(.default = readr::col_character()),
    progress = FALSE
  )$DOWNLOAD_ALIAS
  aliases[stringr::str_detect(
    aliases,
    "^fmriresults01/[^/]+/MNINonLinear/Results/"
  )]
}

# One row per run: Results/<run>/Movement_Regressors.txt. As in the legacy
# scripts, a run folder matches *MRI_*_* and not _7T_; sub is the participant
# number without leading zeros, and ped the first AP or PA in the folder name.
hcp_lifespan_motion <- function(aliases, root, tasks) {
  m <- stringr::str_match(
    aliases,
    stringr::str_c(
      "^fmriresults01/HC[AD](\\d{7})_V1_MR/MNINonLinear/Results/",
      "([^/]*MRI_[^/]*_[^/]*)/Movement_Regressors\\.txt$"
    )
  )
  keep <- !is.na(m[, 1]) & !stringr::str_detect(m[, 3], "_7T_")
  tibble::tibble(
    sub = as.character(as.integer(m[keep, 2])),
    ses = "1",
    task = stringr::str_to_lower(stringr::str_extract(m[keep, 3], tasks)),
    ped = stringr::str_extract(m[keep, 3], "AP|PA"),
    path = file.path(root, "sourcedata", aliases[keep])
  ) |>
    dplyr::filter(!is.na(task), !is.na(ped)) |>
    dplyr::arrange(path)
}

# One row per EV file of each task run (Results/tfMRI_<TASK>_<DIR>/EVs/*.txt).
# The entities follow data/events/hcp.py, which made the legacy event files:
# sub is the full participant ID, task upper case, and trial_type the file
# name. Sync.txt is left out, as get_hcp_design0() did.
hcp_lifespan_evs <- function(aliases, root) {
  m <- stringr::str_match(
    aliases,
    stringr::str_c(
      "^fmriresults01/(HC[AD]\\d{7})_V1_MR/MNINonLinear/Results/",
      "tfMRI_([A-Za-z]+)_(AP|PA)/EVs/(.+)\\.txt$"
    )
  )
  keep <- !is.na(m[, 1])
  tibble::tibble(
    sub = m[keep, 2],
    task = m[keep, 3],
    dir = m[keep, 4],
    trial_type = basename(m[keep, 5]),
    path = file.path(root, "sourcedata", aliases[keep])
  ) |>
    dplyr::filter(trial_type != "Sync") |>
    dplyr::arrange(path)
}

# HCPYA ----------------------------------------------------------------------

# The scans of each participant's sessions, one CSV per participant.
read_hcpya_sessions <- function(root) {
  dir <- file.path(root, "sourcedata", "sessionSummaryCSV_1200Release")
  files <- file.path(dir, list.files(dir, pattern = "^\\d{6}\\.csv$"))
  if (length(files) == 0) {
    stop("No session summary CSVs in ", dir, call. = FALSE)
  }
  # In chunks: readr opens every file of a call at once, and there are more
  # files than the usual limit on open files. Rows have fewer fields than the
  # header, which readr fills with NA (and warns about).
  split(files, (seq_along(files) - 1L) %/% 200L) |>
    purrr::map(function(chunk) {
      suppressWarnings(readr::read_csv(
        chunk,
        id = "file",
        col_types = readr::cols(.default = readr::col_character()),
        lazy = FALSE,
        progress = FALSE
      ))
    }) |>
    dplyr::bind_rows() |>
    dplyr::transmute(
      sub = stringr::str_extract(basename(file), "^\\d{6}"),
      day = `Session Day`,
      type = `Scan Type`,
      folder = `Scan Description`
    )
}

# Each 3T fMRI run's session and its order among the participant's runs of
# the task (scan), from the session summary CSVs in dir. Moved from get_hcp()
# in R/hcp.R, which reads the result (data/derived/hcpya_scans.parquet), so
# that the manuscript project needs no copy of the CSVs.
hcpya_scan_order <- function(dir) {
  files <- file.path(dir, list.files(dir, pattern = "^\\d{6}\\.csv$"))
  if (length(files) == 0) {
    stop("No session summary CSVs in ", dir, call. = FALSE)
  }
  split(files, (seq_along(files) - 1L) %/% 200L) |>
    purrr::map(function(chunk) {
      suppressWarnings(readr::read_csv(
        chunk,
        id = "sub",
        col_types = readr::cols(.default = readr::col_character()),
        lazy = FALSE,
        progress = FALSE
      ))
    }) |>
    dplyr::bind_rows() |>
    dplyr::mutate(`Acquisition Time` = readr::parse_time(`Acquisition Time`)) |>
    dplyr::filter(stringr::str_detect(`Scan Type`, "fMRI$")) |>
    dplyr::filter(stringr::str_detect(
      `Scan Description`,
      "MOVIE|RET",
      TRUE
    )) |>
    dplyr::mutate(
      sub = stringr::str_extract(basename(sub), "[[:digit:]]{6}"),
      task = stringr::str_extract(
        `Scan Description`,
        "WM|REST|LANGUAGE|SOCIAL|GAMBLING|EMOTION|MOTOR|RELATIONAL"
      ) |>
        stringr::str_to_lower(),
      run = dplyr::case_when(
        stringr::str_detect(`Scan Description`, "REST1") ~ 1L,
        stringr::str_detect(`Scan Description`, "REST2") ~ 2L,
        TRUE ~ 1L,
      ),
      ped = stringr::str_extract(`Scan Description`, "(?<=_)(RL|LR|AP|PA)"),
      `Session Day` = stringr::str_extract(`Session Day`, "[[:digit:]]")
    ) |>
    dplyr::filter(stringr::str_detect(ped, "A|P", TRUE)) |>
    dplyr::mutate(
      scan = rank(`Acquisition Time`),
      .by = c(sub, task, `Session Day`)
    ) |>
    dplyr::mutate(
      scan = scan + 2 * (as.integer(factor(`Session Day`)) - 1),
      .by = c(sub, task)
    ) |>
    dplyr::select(sub, task, run, ped, ses = `Session Day`, scan)
}

# Two runs that are on disk but missing from the session summaries; the
# legacy script (data/motion/hcp.py) assigned their sessions by hand. See
# https://wiki.humanconnectome.org/docs/HCP%20Data%20Release%20Updates%20Known%20Issues%20and%20Planned%20fixes.html
HCPYA_UNLISTED_RUNS <- tibble::tribble(
  ~sub, ~ses, ~folder,
  "809252", "2", "tfMRI_SOCIAL_RL",
  "196952", "1", "tfMRI_WM_LR"
)

# One row per 3T fMRI run, with its session day as ses (data/motion/hcp.py
# looked up the session of each run folder in the same files).
hcpya_runs <- function(sessions) {
  sessions |>
    dplyr::filter(
      type %in% c("rfMRI", "tfMRI"),
      stringr::str_detect(folder, "^[^/]*MRI_[^/]*_[^/]*$"),
      !stringr::str_detect(folder, "_7T_")
    ) |>
    dplyr::transmute(
      sub,
      ses = stringr::str_extract(day, "\\d"),
      folder
    ) |>
    dplyr::bind_rows(HCPYA_UNLISTED_RUNS) |>
    # One row per run folder, should a summary list a folder twice.
    dplyr::distinct(sub, folder, .keep_all = TRUE) |>
    dplyr::mutate(
      sub = as.character(as.integer(sub)),
      task = stringr::str_to_lower(
        stringr::str_extract(folder, HCP_TASKS$hcpya)
      ),
      ped = stringr::str_extract(folder, "LR|RL")
    ) |>
    dplyr::filter(!is.na(task), !is.na(ped), !is.na(ses))
}

hcpya_results <- function(root, sub, folder) {
  file.path(root, "HCP1200", sub, "MNINonLinear", "Results", folder)
}

hcpya_motion <- function(runs, root) {
  runs |>
    dplyr::transmute(
      sub,
      ses,
      task,
      ped,
      path = file.path(
        hcpya_results(root, sub, folder),
        "Movement_Regressors.txt"
      )
    ) |>
    dplyr::arrange(path)
}

# The EV files of each task, which are the same for every participant. Naming
# them avoids listing some 15,000 EVs folders.
HCPYA_EVS <- list(
  EMOTION = c("fear", "neut"),
  GAMBLING = c("loss", "loss_event", "neut_event", "win", "win_event"),
  LANGUAGE = c(
    "cue",
    "math",
    "present_math",
    "present_story",
    "question_math",
    "question_story",
    "response_math",
    "response_story",
    "story"
  ),
  MOTOR = c("cue", "lf", "lh", "rf", "rh", "t"),
  RELATIONAL = c("error", "match", "relation"),
  SOCIAL = c("mental", "mental_resp", "other_resp", "rnd"),
  WM = c(
    outer(
      c("0bk", "2bk"),
      c("body", "cor", "err", "faces", "nlr", "places", "tools"),
      paste,
      sep = "_"
    ),
    "all_bk_cor",
    "all_bk_err"
  )
)

# Entities as in the legacy event file (data/events/hcp.py): sub the 6
# digits, task upper case.
hcpya_evs <- function(runs, root) {
  evs <- tibble::enframe(HCPYA_EVS, name = "task", value = "trial_type") |>
    tidyr::unnest(trial_type)
  runs |>
    dplyr::filter(stringr::str_starts(folder, "tfMRI_")) |>
    dplyr::transmute(sub, task = stringr::str_to_upper(task), dir = ped, folder) |>
    dplyr::inner_join(evs, by = "task", relationship = "many-to-many") |>
    dplyr::mutate(
      path = file.path(
        hcpya_results(root, sub, folder),
        "EVs",
        stringr::str_c(trial_type, ".txt")
      )
    ) |>
    dplyr::select(sub, task, dir, trial_type, path) |>
    dplyr::arrange(path)
}

# SpaceTop --------------------------------------------------------------------

git_lines <- function(root, args) {
  out <- suppressWarnings(system2(
    "git",
    c("-C", shQuote(root), args),
    stdout = TRUE,
    stderr = TRUE
  ))
  status <- attr(out, "status")
  if (!is.null(status) && status != 0) {
    stop(
      "git ",
      paste(args, collapse = " "),
      " failed in ",
      root,
      ":\n",
      paste(out, collapse = "\n"),
      call. = FALSE
    )
  }
  out
}

# The datalad dataset's commit. Checked on every run (it is one git call), so
# that a change to the dataset rebuilds its file list.
git_head <- function(root) {
  git_lines(root, c("rev-parse", "HEAD"))
}

# Files in the datalad index that match pattern. head is passed only so that
# the list is rebuilt when the dataset's commit changes.
git_ls_files <- function(root, pattern, head) {
  force(head)
  git_lines(root, c("ls-files", "--", shQuote(pattern)))
}

SPACETOP_CONFOUNDS <- "sub-*/ses-*/func/*_desc-confounds_timeseries.tsv"

# sub, ses, task and run as in the legacy file: strings, leading zeros kept.
spacetop_motion <- function(files, root) {
  tibble::tibble(
    sub = stringr::str_match(files, "^sub-([^/]+)/")[, 2],
    ses = stringr::str_match(files, "/ses-([^/]+)/")[, 2],
    task = stringr::str_match(basename(files), "_task-([a-zA-Z0-9]+)_")[, 2],
    run = stringr::str_match(basename(files), "_run-(\\d+)_")[, 2],
    path = file.path(root, files)
  ) |>
    dplyr::arrange(path)
}

# ABCC ------------------------------------------------------------------------

ABCC_XCPD <- "abcc-xcp_d_v0.13.0"

# Reading one folder is a single operation.
abcc_subjects <- function(root) {
  subjects <- list.files(file.path(root, ABCC_XCPD), pattern = "^sub-")
  if (length(subjects) == 0) {
    stop("No subject folders in ", file.path(root, ABCC_XCPD), call. = FALSE)
  }
  subjects
}

chunk <- function(x, n) {
  unname(split(x, cut(seq_along(x), min(n, length(x)), labels = FALSE)))
}

# The per-run motion files (the per-task files that concatenate runs have no
# run entity and are left out, as the manuscript's glob did).
list_abcc_runs <- function(root, subjects) {
  Sys.glob(file.path(
    root,
    ABCC_XCPD,
    unlist(subjects),
    "ses-*",
    "func",
    "*_run-*_motion.tsv"
  ))
}

ABCC_SES <- c(
  "00A" = "Baseline",
  "02A" = "Year2",
  "04A" = "Year4",
  "06A" = "Year6"
)

# Entities as in the legacy abcc_spectrum.parquet (sessions named, run an
# integer); src is the file relative to root, which the manuscript project
# parses as it did the local paths.
abcc_motion <- function(files, root) {
  src <- substring(files, nchar(root) + 2L)
  ses <- stringr::str_match(src, "/ses-([^/]+)/")[, 2]
  tibble::tibble(
    sub = stringr::str_match(src, "/sub-([^/]+)/")[, 2],
    ses = dplyr::coalesce(unname(ABCC_SES[ses]), ses),
    task = stringr::str_match(basename(src), "_task-([a-zA-Z]+)_")[, 2],
    run = as.integer(stringr::str_match(basename(src), "_run-(\\d+)_")[, 2]),
    src = src,
    path = files
  ) |>
    dplyr::arrange(path)
}

# Each task run's events.tsv in rawdata (rest has none).
abcc_events <- function(manifest, root) {
  manifest |>
    dplyr::filter(task != "rest") |>
    dplyr::mutate(
      src = src |>
        stringr::str_replace(stringr::str_c("^", ABCC_XCPD, "/"), "rawdata/") |>
        stringr::str_replace("_motion\\.tsv$", "_events.tsv"),
      path = file.path(root, src)
    )
}

# Batches ---------------------------------------------------------------------

# Split a manifest into batches of size runs, one dynamic branch each.
assign_batches <- function(manifest, size) {
  manifest |>
    dplyr::mutate(batch = (dplyr::row_number() - 1L) %/% size) |>
    dplyr::group_by(batch) |>
    targets::tar_group()
}
