get_hcp <- function(src, exclusion = NULL) {
  d <- arrow::open_dataset(src) |>
    dplyr::filter(t > 0) |>
    dplyr::collect() |>
    add_run() |>
    dplyr::mutate(
      time = t * 0.72,
      task = stringr::str_to_lower(task),
      run = dplyr::recode_values(
        task,
        "rest1" ~ 1L,
        "rest2" ~ 2L,
        default = run
      ),
      task = dplyr::case_when(
        task == "rest1a" ~ "resta",
        task == "rest1b" ~ "restb",
        task == "rest2a" ~ "resta",
        task == "rest2b" ~ "restb",
        stringr::str_detect(task, "rest") ~ "rest",
        .default = task
      )
    ) |>
    do_casting()

  if (stringr::str_detect(src, "hcpya")) {
    out <- readr::read_csv(
      fs::dir_ls(
        here::here("data/sessionSummaryCSV_1200Release"),
        glob = "*csv"
      ),
      id = "sub",
      show_col_types = FALSE
    ) |>
      dplyr::filter(stringr::str_detect(`Scan Type`, "fMRI$")) |>
      dplyr::filter(stringr::str_detect(
        `Scan Description`,
        "MOVIE|RET",
        TRUE
      )) |>
      dplyr::mutate(
        sub = stringr::str_extract(sub, "[[:digit:]]{6}"),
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
      dplyr::select(sub, task, run, ped, ses = `Session Day`, scan) |>
      dplyr::right_join(
        dplyr::select(d, -ses),
        by = dplyr::join_by(sub, task, ped, run)
      ) |>
      dplyr::filter(
        !(sub == 196952 & task == "wm"),
        !(sub == 748662 & task == "social"),
        !(sub == 809252 & task == "social"),
        !(sub %in%
          c(
            103010,
            113417,
            116423,
            120010,
            121719,
            127226,
            130114,
            143830,
            169040,
            185038,
            189652,
            202820,
            204218,
            329844,
            385046,
            401422,
            462139,
            469961,
            644246,
            688569,
            723141,
            908860,
            908860,
            969476,
            971160,
            168139,
            144428,
            168139,
            186545,
            192237,
            223929,
            320826,
            644044,
            822244,
            870861,
            947668
          ))
      ) |>
      dplyr::mutate(ses = "1")
    # https://wiki.humanconnectome.org/docs/HCP%20Data%20Release%20Updates%20Known%20Issues%20and%20Planned%20fixes.html
  } else if (stringr::str_detect(src, "hcpa")) {
    out <- get_hcpad_ses("data/hcpa_sessions") |>
      dplyr::right_join(
        dplyr::select(d, -ses),
        by = dplyr::join_by(sub, task, ped, run)
      ) |>
      dplyr::mutate(ses = "1")
  } else {
    # https://www-sciencedirect-com.proxy1.library.jhu.edu/science/article/pii/S1053811918318652?via%3Dihub
    # table 1
    out <- get_hcpad_ses("data/hcpd_sessions") |>
      dplyr::right_join(
        dplyr::select(d, -ses),
        by = dplyr::join_by(sub, task, ped, run)
      ) |>
      dplyr::mutate(ses = "1") |>
      dplyr::filter(!(is.na(scan) & task == "restb")) |> # unclear why these scans do not appear in sessions.csv
      dplyr::filter(!(is.na(scan) & task == "rest" & run == 2))
  }
  if (!is.null(exclusion)) {
    out <- dplyr::anti_join(out, exclusion)
  }

  out |> truncate_to_modal_lengths()
}

get_hcpad_ses <- function(srcs) {
  readr::read_csv(
    fs::dir_ls(here::here(srcs), glob = "*csv", recurse = TRUE),
    id = "sub",
    show_col_types = FALSE
  ) |>
    dplyr::filter(stringr::str_detect(`Scan Type`, "fMRI$")) |>
    dplyr::filter(
      !(is.na(`Percent Complete`) &
        stringr::str_detect(`Series Description`, "REST"))
    ) |>
    dplyr::filter(!(is.na(CDB_Description))) |>
    dplyr::mutate(
      sub = stringr::str_extract(sub, "[[:digit:]]{6,7}") |>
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


# The HCPYA EV files, as read by the jhpce project (data/derived/hcpya_evs:
# one row per line of each EV file). path is each file's path below the
# participant's folder, and event its line number, as when this function read
# the files themselves.
get_hcp_design0 <- function(src) {
  arrow::read_parquet(src) |>
    dplyr::filter(trial_type != "Sync") |>
    dplyr::mutate(
      path = file.path(
        sub,
        "MNINonLinear",
        "Results",
        stringr::str_c("tfMRI_", task, "_", dir),
        "EVs",
        stringr::str_c(trial_type, ".txt")
      ),
      event = dplyr::row_number(),
      .by = c(sub, task, dir, trial_type)
    ) |>
    dplyr::select(path, event, onset, duration) |>
    dplyr::mutate(
      task = stringr::str_extract(
        path,
        "MOTOR|SOCIAL|EMOTION|WM|RELATIONAL|GAMBLING|LANGUAGE"
      ) |>
        factor(
          levels = c(
            "WM",
            "GAMBLING",
            "MOTOR",
            "LANGUAGE",
            "SOCIAL",
            "RELATIONAL",
            "EMOTION"
          ),
          ordered = TRUE
        ),
      ped = stringr::str_extract(path, "RL|LR") |> as.factor(),
      type = stringr::str_extract(path, "([[:alpha:]]+)(?=.txt)")
    ) |>
    dplyr::mutate(sub = stringr::str_extract(path, "[[:digit:]]{6}"))
}

# Typical event times of each HCPA or HCPD task run (task, dir). From the EV
# files (data/derived/hcp{a,d}_evs) of the runs with the most common number
# of events, the events of each run are numbered in order of onset; each
# trial's onset and offset are the medians across runs, and its label the
# most common one. This reproduces data/events_consolidated/
# hcp_{aging,dev}_event_times.csv, whose script is lost: exactly for HCPA and
# HCPD's PA runs, and within 1 ms for HCPD's AP runs (CARIT, GUESSING).
get_hcpad_event_times <- function(src) {
  evs <- arrow::read_parquet(src) |>
    dplyr::filter(trial_type != "Sync")
  runs <- evs |>
    dplyr::count(sub, task, dir) |>
    dplyr::filter(n == most_common(n), .by = c(task, dir))

  evs |>
    dplyr::semi_join(runs, by = dplyr::join_by(sub, task, dir)) |>
    dplyr::arrange(onset) |>
    dplyr::mutate(
      trial_id = dplyr::row_number(),
      .by = c(sub, task, dir)
    ) |>
    dplyr::mutate(
      offset = onset + duration,
      trial_label = dplyr::case_when(
        trial_type %in% c("go", "miss") ~ "go",
        stringr::str_starts(trial_type, "nogo") ~ "nogo",
        stringr::str_starts(trial_type, "cue") ~ "cue",
        stringr::str_starts(trial_type, "feedback") ~ "feedback",
        .default = trial_type
      )
    ) |>
    dplyr::summarise(
      trial_label = most_common(trial_label),
      onset = median(onset),
      offset = median(offset),
      .by = c(task, dir, trial_id)
    ) |>
    dplyr::mutate(duration = offset - onset) |>
    dplyr::arrange(task, dir, trial_id)
}

# The most common value (the first of them, if tied).
most_common <- function(x) {
  values <- unique(x)
  values[which.max(tabulate(match(x, values)))]
}

get_hcpya_events <- function(src, hcpya) {
  hcp_design <- get_hcp_design0(src)

  wm_hcp_design <- hcp_design |>
    dplyr::filter(task == "WM") |>
    dplyr::filter(type %in% c("tools", "places", "faces", "body")) |>
    dplyr::arrange(onset) |>
    dplyr::mutate(event = 1:dplyr::n(), .by = c(ped, task, sub)) |>
    dplyr::summarise(
      onset = mean(onset),
      duration = mean(duration),
      .by = c(event, task, ped)
    ) |>
    dplyr::mutate(type = "block")

  gambling_hcp_design <- hcp_design |>
    dplyr::filter(task == "GAMBLING") |>
    dplyr::filter(type %in% c("win", "loss")) |>
    dplyr::arrange(onset) |>
    dplyr::mutate(event = 1:dplyr::n(), .by = c(ped, task, sub)) |>
    dplyr::summarise(
      onset = mean(onset),
      duration = mean(duration),
      .by = c(event, task, ped)
    ) |>
    dplyr::mutate(type = "block")

  social_hcp_stim <- hcp_design |>
    dplyr::filter(task == "SOCIAL") |>
    dplyr::filter(type %in% c("rnd", "mental")) |>
    dplyr::arrange(onset) |>
    dplyr::mutate(event = 1:dplyr::n(), .by = c(ped, task, sub)) |>
    dplyr::summarise(
      onset = mean(onset),
      duration = mean(duration),
      .by = c(event, task, ped)
    ) |>
    dplyr::mutate(type = "block")

  rel_hcp_stim <- hcp_design |>
    dplyr::filter(task == "RELATIONAL") |>
    dplyr::filter(type %in% c("relation", "match")) |>
    dplyr::arrange(onset) |>
    dplyr::mutate(event = 1:dplyr::n(), .by = c(ped, task, sub)) |>
    dplyr::summarise(
      onset = mean(onset),
      duration = mean(duration),
      .by = c(event, task, ped)
    ) |>
    dplyr::mutate(type = "block")

  lang_hcp_stim <- hcp_design |>
    dplyr::filter(task == "LANGUAGE") |>
    dplyr::filter(
      type %in% c("story", "math"),
      stringr::str_detect(path, "response", TRUE),
      stringr::str_detect(path, "question", TRUE),
      stringr::str_detect(path, "present", TRUE)
    ) |>
    dplyr::arrange(onset) |>
    dplyr::mutate(event = 1:dplyr::n(), .by = c(ped, task, sub, type)) |>
    dplyr::summarise(
      onset = mean(onset),
      duration = mean(duration),
      .by = c(event, task, ped, type)
    )

  hcp_design |>
    dplyr::filter(
      !task %in% c("WM", "GAMBLING", "SOCIAL", "LANGUAGE", "RELATIONAL")
    ) |>
    dplyr::mutate(
      type = dplyr::case_when(
        type == "neut" ~ "shapes",
        type == "fear" ~ "faces",
        TRUE ~ type
      )
    ) |>
    na.omit() |>
    dplyr::summarise(
      onset = mean(onset),
      duration = mean(duration),
      .by = c(event, task, ped, type)
    ) |>
    dplyr::bind_rows(
      wm_hcp_design,
      gambling_hcp_design,
      social_hcp_stim,
      rel_hcp_stim,
      lang_hcp_stim
    ) |>
    dplyr::mutate(task = stringr::str_to_lower(task)) |>
    dplyr::left_join(
      dplyr::count(hcpya, task, scan, ped) |>
        dplyr::slice_max(order_by = n, n = 1, by = c(task, scan)) |>
        dplyr::select(-n),
      by = dplyr::join_by(task, ped)
    ) |>
    dplyr::mutate(scan = factor(scan, ordered = TRUE))
}

get_hcpya_demographics <- function(
  hcpya_unrestricted,
  hcpya_restricted,
  hcpya
) {
  hcpya_un <- readr::read_csv(hcpya_unrestricted) |>
    dplyr::select(sub = Subject, sex = Gender)

  readr::read_csv(hcpya_restricted) |>
    dplyr::select(
      sub = Subject,
      age = Age_in_Yrs,
      race = Race,
      ethnicity = Ethnicity,
      bmi = BMI
    ) |>
    dplyr::left_join(hcpya_un, by = dplyr::join_by(sub)) |>
    do_casting() |>
    dplyr::semi_join(dplyr::distinct(hcpya, sub))
}

get_bmi_from_vitals <- function(src) {
  read_nda(src) |>
    dplyr::mutate(
      weight_kg = weight_std * 0.4535924,
      height_m = vtl007 * 0.0254,
      bmi = weight_kg / height_m^2
    ) |>
    dplyr::select(sub = src_subject_id, bmi)
}


get_hcpa_demographics <- function(hcpa) {
  vitals <- get_bmi_from_vitals("data/demographics/HCPAgingRec_vitals01.txt")

  read_nda(here::here("data/demographics/HCPAgingRec_ndar_subject01.txt")) |>
    dplyr::select(
      sub = src_subject_id,
      age = interview_age,
      race = race,
      ethnicity = ethnic_group,
      site = site,
      sex = sex
    ) |>
    dplyr::left_join(vitals) |>
    dplyr::mutate(
      age = age / 12,
      sub = stringr::str_remove(sub, "HCA") |> as.integer() |> as.character()
    ) |>
    do_casting() |>
    dplyr::semi_join(dplyr::distinct(hcpa, sub))
}

get_hcpd_demographics <- function(hcpd) {
  vitals <- get_bmi_from_vitals(
    "data/demographics/HCPDevelopmentRec_vitals01.txt"
  )
  read_nda(here::here(
    "data/demographics/HCPDevelopmentRec_ndar_subject01.txt"
  )) |>
    dplyr::select(
      sub = src_subject_id,
      age = interview_age,
      race = race,
      ethnicity = ethnic_group,
      site = site,
      sex = sex
    ) |>
    dplyr::left_join(vitals) |>
    dplyr::mutate(
      age = age / 12,
      sub = stringr::str_remove(sub, "HCD") |> as.integer() |> as.character()
    ) |>
    do_casting() |>
    dplyr::semi_join(dplyr::distinct(hcpd, sub))
}

get_hcpya_exclusion_by_other <- function(src) {
  readr::read_tsv(src, col_select = c("sub" = "Subject", "QC_Issue")) |>
    dplyr::filter(stringr::str_detect(QC_Issue, "A|B|C")) |>
    dplyr::select(sub) |>
    dplyr::distinct() |>
    do_casting()
}

get_hcp_ls_exclusion_by_other <- function(src) {
  # missing BMI
  if (stringr::str_detect(src, "HCD")) {
    extra <- tibble::tibble(sub = "2761967")
  } else {
    extra <- tibble::tibble(sub = c("9323978", "9599212"))
  }

  #' downloaded from
  #' https://wiki.humanconnectome.org/docs/HCP%20Lifespan%20Subjects%20with%20Identified%20Quality%20Control%20Issues%20(QC_Issue_Codes%20explained).html
  readxl::read_xlsx(src, col_names = c("sub", "read", "released")) |>
    dplyr::filter(is.na(released)) |>
    dplyr::mutate(
      sub = stringr::str_remove(sub, "HCD") |>
        stringr::str_remove("HCA") |>
        as.integer() |>
        as.character()
    ) |>
    dplyr::select(sub) |>
    na.omit() |>
    dplyr::bind_rows(extra)
}


get_hcpya_events2 <- function(events, hcpya) {
  events |>
    dplyr::mutate(task = stringr::str_to_lower(task)) |>
    dplyr::left_join(
      dplyr::count(hcpya, task, scan, ped) |>
        dplyr::slice_max(order_by = n, n = 1, by = c(task, scan)) |>
        dplyr::select(-n),
      by = dplyr::join_by(task, ped)
    )
}
