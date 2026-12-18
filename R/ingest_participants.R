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

SPACETOP_PARTICIPANTS_URL <- paste0(
  "https://openneuro.org/crn/datasets/ds005256/snapshots/1.1.0/files/",
  "participants.tsv"
)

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

# One copy of each participant's session report: the one with the first
# structural scan.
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

SESSION_REPORT_COLUMNS <- c(
  "Scan Type",
  "Series Description",
  "Acquisition Time",
  "Percent Complete",
  "CDB_Description",
  "Session Day"
)

read_session_report <- function(path) {
  readr::read_csv(
    path,
    id = "sub",
    col_types = readr::cols(.default = readr::col_character()),
    lazy = FALSE,
    progress = FALSE
  )
}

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

# Reports are read one at a time and combined by column name, because their
# columns differ (one HCPD report has 24, the others 23).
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
