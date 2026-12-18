# Tables that the pipeline reads besides the motion and event files:
# participant information (demographics, phenotypes, quality control) and
# where each HCP Lifespan run falls in its session. The tables of participant
# information are read where they are on JHPCE, tracked as files, except
# SpaceTop's, which is downloaded from OpenNeuro into the targets store. The
# HCP Lifespan session reports are reduced to the order of the runs, as
# HCPYA's session summaries are (hcpya_scan_order() in
# R/ingest_manifests.R).

# The ABCC phenotype tables (rawdata/phenotype/<table>.parquet) that the
# pipeline reads: demographics (get_abcd_demographics()), the
# quality control behind ABCD's recommended exclusions (get_abcd_excl_*()),
# mh_t_bpm (compare_datasets_fit) and mr_y_qc__mot (fig_abcc_abcd). The
# target abcc_phenotype tracks these files, and only these, in ABCC's folder,
# which holds many more.
ABCC_PHENOTYPE <- c(
  "ab_g_stc",
  "ab_p_demo",
  "mh_t_bpm",
  "mr_y_adm__info",
  "mr_y_qc__mot",
  "mr_y_qc__post__aut",
  "mr_y_qc__post__man__fmri",
  "mr_y_qc__post__man__fsurf",
  "mr_y_qc__raw__rsfmri",
  "mr_y_qc__raw__smri__t1",
  "mr_y_qc__raw__tfmri__mid",
  "mr_y_qc__raw__tfmri__nback",
  "mr_y_qc__raw__tfmri__sst",
  "mr_y_rsfmri__corr__gpnet",
  "mr_y_tfmri__mid__arvn__aseg",
  "mr_y_tfmri__mid__beh",
  "mr_y_tfmri__nback__0b__aseg",
  "mr_y_tfmri__nback__beh",
  "mr_y_tfmri__sst__beh",
  "mr_y_tfmri__sst__cgvfx__aseg",
  "ph_y_anthr"
)

abcc_phenotype_files <- function(root) {
  file.path(root, "rawdata", "phenotype", paste0(ABCC_PHENOTYPE, ".parquet"))
}

# Their folder, for the functions that read the tables by name (R/abcd.R).
abcc_phenotype_dir <- function(files) {
  dir <- unique(dirname(files))
  if (length(dir) != 1L) {
    stop(
      "Expected the tables in one folder, found ",
      length(dir),
      call. = FALSE
    )
  }
  dir
}

# Single tables, by the name of the target that tracks each one and where it
# is on JHPCE: NDA's tables of HCPA and HCPD (demographics and vitals) and
# HCPYA's open-access and restricted tables.
TABLE_FILES <- c(
  hcpa_ndar_subject = file.path(ROOTS$hcpa, "sourcedata", "ndar_subject01.txt"),
  hcpa_vitals = file.path(ROOTS$hcpa, "sourcedata", "vitals01.txt"),
  hcpd_ndar_subject = file.path(ROOTS$hcpd, "sourcedata", "ndar_subject01.txt"),
  hcpd_vitals = file.path(ROOTS$hcpd, "sourcedata", "vitals01.txt"),
  hcpya_unrestricted = file.path(
    TABLE_ROOTS$hcpya,
    "unrestricted_martin_2_5_2024_10_18_12.csv"
  ),
  hcpya_restricted = file.path(
    TABLE_ROOTS$hcpya,
    "RESTRICTED_martin_2_5_2024_10_18_28.csv"
  )
)

# SpaceTop's participants table, downloaded from the raw dataset on OpenNeuro.
# The URL names the snapshot (ds005256, version 1.1.0), which does not change.
SPACETOP_PARTICIPANTS_URL <- paste0(
  "https://openneuro.org/crn/datasets/ds005256/snapshots/1.1.0/files/",
  "participants.tsv"
)

# Download url to dest, through a file next to it that is then renamed, so
# that a failed download leaves no partial file.
download_file <- function(url, dest) {
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  tmp <- file.path(dirname(dest), paste0(".", basename(dest), ".tmp"))
  on.exit(unlink(tmp))
  if (utils::download.file(url, tmp, mode = "wb", quiet = TRUE) != 0) {
    stop("Could not download ", url, call. = FALSE)
  }
  if (!file.rename(tmp, dest)) {
    stop("Could not move ", tmp, " to ", dest, call. = FALSE)
  }
  dest
}

# The one file of `files` whose name is `name`, for the targets that read a
# single ABCC phenotype table.
file_named <- function(files, name) {
  out <- files[basename(files) == name]
  if (length(out) != 1L) {
    stop(
      "Expected one file named ",
      name,
      ", found ",
      length(out),
      call. = FALSE
    )
  }
  out
}

# Each HCP Lifespan participant's session report, from NDA's package list:
# the copy in the folder of the first structural scan, as in the copies that
# the pipeline read before (one per participant).
nda_session_reports <- function(package_list, root) {
  aliases <- readr::read_csv(
    package_list,
    col_select = "DOWNLOAD_ALIAS",
    col_types = readr::cols(.default = readr::col_character()),
    progress = FALSE
  )$DOWNLOAD_ALIAS
  keep <- stringr::str_detect(
    aliases,
    stringr::str_c(
      "^fmriresults01/HC[AD]\\d{7}_V1_MR/unprocessed/",
      "T1w_MPR_vNav_4e_e1e2_mean/OTHER_FILES/session_report\\.csv$"
    )
  )
  files <- sort(unique(file.path(root, "sourcedata", aliases[keep])))
  if (length(files) == 0) {
    stop("No session reports in ", package_list, call. = FALSE)
  }
  files
}

# The columns of the session reports that the scan order needs.
SESSION_REPORT_COLUMNS <- c(
  "Scan Type",
  "Series Description",
  "Acquisition Time",
  "Percent Complete",
  "CDB_Description",
  "Session Day"
)

# One session report, every column as text, with its path as sub.
read_session_report <- function(path) {
  readr::read_csv(
    path,
    id = "sub",
    col_types = readr::cols(.default = readr::col_character()),
    lazy = FALSE,
    progress = FALSE
  )
}

# Stop if a report lacks a column that the scan order needs. Warn about
# columns that only some reports have, naming them with the number of reports
# that have each: the scan order does not use them.
check_session_reports <- function(reports) {
  n <- table(unlist(purrr::map(reports, names)))
  missing <- setdiff(SESSION_REPORT_COLUMNS, names(n)[n == length(reports)])
  if (length(missing) > 0) {
    have <- as.integer(n[missing])
    have[is.na(have)] <- 0L
    counts <- paste0(missing, " (in ", have, " of ", length(reports), ")")
    stop(
      "Session reports without columns that the scan order needs: ",
      paste(counts, collapse = ", "),
      call. = FALSE
    )
  }
  uneven <- n[n < length(reports)]
  if (length(uneven) > 0) {
    warning(
      "Columns in only some of the ",
      length(reports),
      " session reports: ",
      paste0(names(uneven), " (", uneven, ")", collapse = ", "),
      call. = FALSE
    )
  }
  reports
}

# Each HCP Lifespan fMRI run's order among the participant's runs of the task
# (scan), from the session reports. Moved from get_hcpad_ses() in R/hcp.R,
# which read local copies of the reports with the column types that readr
# guessed. Here every column is read as text, and the acquisition time, which
# orders the runs, is parsed as readr parsed it there. Each report is read on
# its own and the reports are combined by column name, because their columns
# can differ: on JHPCE one HCPD report has 24 columns and the others 23.
hcp_lifespan_scan_order <- function(files) {
  purrr::map(files, read_session_report) |>
    check_session_reports() |>
    dplyr::bind_rows() |>
    dplyr::mutate(`Acquisition Time` = readr::parse_time(`Acquisition Time`)) |>
    dplyr::filter(stringr::str_detect(`Scan Type`, "fMRI$")) |>
    dplyr::filter(
      !(is.na(`Percent Complete`) &
        stringr::str_detect(`Series Description`, "REST"))
    ) |>
    dplyr::filter(!(is.na(CDB_Description))) |>
    dplyr::mutate(
      sub = stringr::str_match(sub, "/HC[AD](\\d{7})_V1_MR/")[, 2] |>
        as.integer() |>
        as.character(),
      task = stringr::str_extract(
        CDB_Description,
        "REST1a|REST1b|REST2a|REST2b|REST|VISMOTOR|CARIT|FACENAME|EMOTION|GUESSING"
      ) |>
        stringr::str_to_lower(),
      task = dplyr::case_when(
        task == "rest1a" ~ "resta",
        task == "rest1b" ~ "restb",
        task == "rest2a" ~ "resta",
        task == "rest2b" ~ "restb",
        stringr::str_detect(task, "rest") ~ "rest",
        .default = task
      ),
      run = dplyr::case_when(
        stringr::str_detect(CDB_Description, "REST1") ~ 1L,
        stringr::str_detect(CDB_Description, "REST2") ~ 2L,
        .default = 1L
      ),
      ped = stringr::str_extract(`Series Description`, "(?<=_)(RL|LR|AP|PA)"),
      `Session Day` = stringr::str_extract(`Session Day`, "[[:digit:]]")
    ) |>
    dplyr::mutate(
      scan = rank(`Acquisition Time`),
      .by = c(sub, task, `Session Day`)
    ) |>
    dplyr::mutate(
      scan = scan + 2 * (as.integer(factor(`Session Day`)) - 1),
      .by = c(sub, task)
    ) |>
    dplyr::mutate(
      scan = dplyr::if_else(task == "restb" & scan == 3, 2, scan)
    ) |>
    dplyr::select(sub, task, run, ped, ses = `Session Day`, scan)
}
