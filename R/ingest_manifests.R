# File lists ("manifests"): one row per file to read, with the entities that
# identify it and its path (README.md, "File lists").

# The first match in a run folder's name is the task.
HCP_TASKS <- list(
  hcpa = "REST1|REST2|CARIT|FACENAME|VISMOTOR",
  hcpd = "REST1a|REST1b|REST1|REST2a|REST2b|REST2|CARIT|EMOTION|GUESSING",
  hcpya = "REST1|REST2|RELATIONAL|EMOTION|MOTOR|GAMBLING|LANGUAGE|SOCIAL|WM"
)

# HCP Lifespan (HCPA, HCPD) -------------------------------------------------

nda_package_list <- function(root) {
  file.path(root, "sourcedata", "package_file_metadata.txt.gz")
}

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

# Runs on disk that the session summaries do not list, with their sessions
# assigned by hand. See
# https://wiki.humanconnectome.org/docs/HCP%20Data%20Release%20Updates%20Known%20Issues%20and%20Planned%20fixes.html
HCPYA_UNLISTED_RUNS <- tibble::tribble(
  ~sub, ~ses, ~folder,
  "809252", "2", "tfMRI_SOCIAL_RL",
  "196952", "1", "tfMRI_WM_LR"
)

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

# fMRIPrep's head-motion transforms (SpaceTop, ABCC) --------------------------

# A run's transforms, and the image that they are relative to.
HMC_XFM <- "_from-orig_to-boldref_mode-image_desc-hmc_xfm.txt"
HMC_BOLDREF <- "_desc-hmc_boldref.nii.gz"

# The largest share of a session's runs of a task that may lack a file.
MAX_MISSING <- 0.001

# Adds each run's boldref to runs, a manifest of transforms. Stops if root looks
# incomplete, because the runs it lacks would drop out of the survey unnoticed:
# transforms without a boldref (there tells which files exist), or runs of
# expected, a manifest of the same runs' other files, without transforms.
# expected_runs and remedy complete the message.
with_boldrefs <- function(runs, there, expected, expected_runs, root, remedy) {
  runs <- dplyr::mutate(
    runs,
    boldref = stringr::str_replace(path, stringr::fixed(HMC_XFM), HMC_BOLDREF)
  )
  lacks <- dplyr::bind_rows(
    boldref = dplyr::mutate(runs, lacking = !there(boldref)),
    transforms = expected |>
      dplyr::left_join(
        dplyr::transmute(runs, sub, ses, task, run, lacking = FALSE),
        by = INDEX$bids
      ) |>
      dplyr::mutate(lacking = dplyr::coalesce(lacking, TRUE)),
    .id = "file"
  ) |>
    dplyr::summarise(
      lacking = sum(lacking),
      runs = dplyr::n(),
      .by = c(file, ses, task)
    ) |>
    dplyr::filter(lacking > MAX_MISSING * runs) |>
    dplyr::arrange(file, ses, task)
  if (nrow(lacks) > 0) {
    stop(
      root,
      " looks incomplete:\n",
      paste0(
        "- ",
        lacks$ses,
        " ",
        lacks$task,
        ": ",
        lacks$lacking,
        " of ",
        lacks$runs,
        dplyr::if_else(
          lacks$file == "boldref",
          paste0(" transforms have no *", HMC_BOLDREF),
          paste0(" ", expected_runs, " have no *", HMC_XFM)
        ),
        collapse = "\n"
      ),
      "\n",
      remedy,
      call. = FALSE
    )
  }
  runs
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

git_head <- function(root) {
  git_lines(root, c("rev-parse", "HEAD"))
}

# head is passed only so that the list is rebuilt when the commit changes.
git_ls_files <- function(root, pattern, head) {
  force(head)
  git_lines(root, c("ls-files", "--", shQuote(pattern)))
}

SPACETOP_CONFOUNDS <- "_desc-confounds_timeseries.tsv"
SPACETOP_FILES <- paste0(
  "sub-*/ses-*/func/*",
  c(HMC_XFM, HMC_BOLDREF, SPACETOP_CONFOUNDS)
)

# Entities stay strings, with their leading zeros.
spacetop_motion <- function(files, root, suffix) {
  files <- files[endsWith(files, suffix)]
  tibble::tibble(
    sub = stringr::str_match(files, "^sub-([^/]+)/")[, 2],
    ses = stringr::str_match(files, "/ses-([^/]+)/")[, 2],
    task = stringr::str_match(basename(files), "_task-([a-zA-Z0-9]+)_")[, 2],
    run = stringr::str_match(basename(files), "_run-(\\d+)_")[, 2],
    path = file.path(root, files)
  ) |>
    dplyr::arrange(path)
}

# SpaceTop's motion is computed from the transforms, because its confounds have
# the parameters of fMRIPrep 25.1.4 (python/survey_ingest/transforms.py). In a
# datalad dataset, a listed file whose content was not downloaded is a broken
# link, which file.exists() reports as missing.
spacetop_transforms <- function(files, root) {
  spacetop_motion(files, root, HMC_XFM) |>
    dplyr::filter(file.exists(path)) |>
    with_boldrefs(
      there = file.exists,
      expected = spacetop_motion(files, root, SPACETOP_CONFOUNDS),
      expected_runs = "runs with confounds",
      root = root,
      remedy = paste(
        "Files that are listed but not downloaded count as missing.",
        "README.md (\"File lists\") has the command that downloads them."
      )
    )
}

# ABCC ------------------------------------------------------------------------

# ABCD's motion is computed from fMRIPrep's head-motion transforms, because
# XCP-D's motion files leave out the runs with the most motion: XCP-D writes
# nothing for a run with less than 240 s at or below 0.3 mm of filtered framewise
# displacement.
ABCC_XCPD <- "abcc-xcp_d_v0.13.0"

# Folders only: fMRIPrep's reports are beside them.
abcc_subjects <- function(dir) {
  subjects <- list.files(dir, pattern = "^sub-[[:alnum:]]+$")
  if (length(subjects) == 0) {
    stop("No subject folders in ", dir, call. = FALSE)
  }
  subjects
}

chunk <- function(x, n) {
  unname(split(x, cut(seq_along(x), min(n, length(x)), labels = FALSE)))
}

# Per-run files only: XCP-D's per-task files concatenate the runs.
list_abcc_files <- function(dir, subjects, suffixes) {
  func <- file.path(dir, unlist(subjects), "ses-*", "func")
  Sys.glob(c(outer(func, paste0("*_run-*", suffixes), file.path)))
}

ABCC_SES <- c(
  "00A" = "Baseline",
  "02A" = "Year2",
  "04A" = "Year4",
  "06A" = "Year6"
)

abcc_motion <- function(files, root) {
  src <- substring(files, nchar(root) + 2L)
  ids <- stringr::str_match(basename(src), "^sub-([^_]+)_ses-([^_]+)_")
  tibble::tibble(
    sub = ids[, 2],
    ses = dplyr::coalesce(unname(ABCC_SES[ids[, 3]]), ids[, 3]),
    task = stringr::str_match(basename(src), "_task-([a-zA-Z]+)_")[, 2],
    run = as.integer(stringr::str_match(basename(src), "_run-(\\d+)_")[, 2]),
    src = src,
    path = files
  ) |>
    dplyr::arrange(path)
}

# One row per run with transforms. xcpd is a manifest of the runs that XCP-D
# processed.
abcc_transforms <- function(files, root, xcpd) {
  abcc_motion(files[endsWith(files, HMC_XFM)], root) |>
    with_boldrefs(
      there = \(x) x %in% files,
      expected = xcpd,
      expected_runs = "runs that XCP-D processed",
      root = root,
      remedy = paste0(
        "Once it is complete, have it listed again before the next run: ",
        "targets::tar_invalidate(",
        "c(abcc_subject_list_fmriprep, abcc_files_fmriprep))"
      )
    )
}

abcc_events <- function(manifest, root) {
  manifest |>
    dplyr::filter(task != "rest") |>
    dplyr::mutate(
      src = file.path(
        "rawdata",
        stringr::str_replace(src, stringr::fixed(HMC_XFM), "_events.tsv")
      ),
      path = file.path(root, src),
      boldref = NULL
    )
}

# Batches ---------------------------------------------------------------------

# check (the result of check_motion()) is passed only so that no run is read
# before the dataset's motion has passed it.
assign_batches <- function(manifest, size, check = NULL) {
  force(check)
  manifest |>
    dplyr::mutate(batch = (dplyr::row_number() - 1L) %/% size) |>
    dplyr::group_by(batch) |>
    targets::tar_group()
}
