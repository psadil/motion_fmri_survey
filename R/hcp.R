# src is the ingest's motion file of HCPYA, HCPA or HCPD (the targets
# motion_hcpya, motion_hcpa and motion_hcpd), which is told by the dataset's
# name in its path.
get_hcp <- function(src, exclusion = NULL, scans = NULL, known_issues = NULL) {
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
    # Each run's session and its order among the participant's runs of the
    # task (scan), from the session summaries (R/ingest_manifests.R), less the
    # participants and runs that HCP lists as unusable (known_issues).
    out <- arrow::read_parquet(scans) |>
      dplyr::right_join(
        dplyr::select(d, -ses),
        by = dplyr::join_by(sub, task, ped, run)
      ) |>
      drop_known_issues(known_issues) |>
      dplyr::mutate(ses = "1")
  } else if (stringr::str_detect(src, "hcpa")) {
    # Each run's order among the participant's runs of the task (scan), from
    # the session reports (R/ingest_participants.R).
    out <- arrow::read_parquet(scans) |>
      dplyr::right_join(
        dplyr::select(d, -ses),
        by = dplyr::join_by(sub, task, ped, run)
      ) |>
      dplyr::mutate(ses = "1")
  } else {
    # https://www-sciencedirect-com.proxy1.library.jhu.edu/science/article/pii/S1053811918318652?via%3Dihub
    # table 1
    out <- arrow::read_parquet(scans) |>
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

# The HCPYA EV files, as read by the ingest (the target events_hcpya:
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
# files (the targets events_hcpa, events_hcpd) of the runs with the most
# common number of events, the events of each run are numbered in order of
# onset; each trial's onset and offset are the medians across runs, and its
# label the most common one. This reproduces data/events_consolidated/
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


get_hcpa_demographics <- function(hcpa, ndar_subject, vitals) {
  bmi <- get_bmi_from_vitals(vitals)

  read_nda(ndar_subject) |>
    dplyr::select(
      sub = src_subject_id,
      age = interview_age,
      race = race,
      ethnicity = ethnic_group,
      site = site,
      sex = sex
    ) |>
    dplyr::left_join(bmi) |>
    dplyr::mutate(
      age = age / 12,
      sub = stringr::str_remove(sub, "HCA") |> as.integer() |> as.character()
    ) |>
    do_casting() |>
    dplyr::semi_join(dplyr::distinct(hcpa, sub))
}

get_hcpd_demographics <- function(hcpd, ndar_subject, vitals) {
  bmi <- get_bmi_from_vitals(vitals)
  read_nda(ndar_subject) |>
    dplyr::select(
      sub = src_subject_id,
      age = interview_age,
      race = race,
      ethnicity = ethnic_group,
      site = site,
      sex = sex
    ) |>
    dplyr::left_join(bmi) |>
    dplyr::mutate(
      age = age / 12,
      sub = stringr::str_remove(sub, "HCD") |> as.integer() |> as.character()
    ) |>
    do_casting() |>
    dplyr::semi_join(dplyr::distinct(hcpd, sub))
}

# The HCPYA participants and runs that HCP's known issues page lists as unusable
# in the 3T fMRI data of the 1200 Subjects Release (its "Major Issues"):
# https://wiki.humanconnectome.org/docs/HCP%20Data%20Release%20Updates%20Known%20Issues%20and%20Planned%20fixes.html
# One row per participant to drop entirely (task and ped are NA) or per run to
# drop. The page's other issues concern the 7T, diffusion, structural or
# behavioural data or missing files, were fixed in later releases, or are
# captured by the QC_Issue codes (get_hcpya_exclusion_by_other).
get_hcpya_known_issues <- function() {
  # 3/9/2020: all 3T RL runs were preprocessed with the wrong phase-encoding
  # direction, and HCP recommends excluding these participants from analyses
  # of the 3T fMRI data.
  participants <- tibble::tibble(
    issue = "RL runs preprocessed with the wrong phase-encoding direction",
    sub = c(
      "103010",
      "113417",
      "116423",
      "120010",
      "121719",
      "127226",
      "130114",
      "143830",
      "169040",
      "185038",
      "189652",
      "202820",
      "204218",
      "329844",
      "385046",
      "401422",
      "462139",
      "469961",
      "644246",
      "688569",
      "723141",
      "908860",
      "943862",
      "969476",
      "971160"
    )
  )
  runs <- tibble::tribble(
    ~issue, ~sub, ~task, ~ped,
    # 3/2/2020: an anatomical anomaly made all task runs but EMOTION_RL
    # unusable; the resting-state runs are usable.
    "anatomical anomaly", "168139", "emotion", "LR",
    "anatomical anomaly", "168139", "gambling", "LR",
    "anatomical anomaly", "168139", "gambling", "RL",
    "anatomical anomaly", "168139", "language", "LR",
    "anatomical anomaly", "168139", "language", "RL",
    "anatomical anomaly", "168139", "motor", "LR",
    "anatomical anomaly", "168139", "motor", "RL",
    "anatomical anomaly", "168139", "relational", "LR",
    "anatomical anomaly", "168139", "relational", "RL",
    "anatomical anomaly", "168139", "social", "LR",
    "anatomical anomaly", "168139", "social", "RL",
    "anatomical anomaly", "168139", "wm", "LR",
    "anatomical anomaly", "168139", "wm", "RL",
    # 7/25/2019: unusable task runs; the participants' other runs are usable.
    "unusable run", "196952", "wm", "LR",
    "unusable run", "748662", "social", "RL",
    "unusable run", "809252", "social", "RL",
    # 7/25/2019: task runs with incomplete brain coverage (a misplaced field of
    # view); the participants' other runs are usable.
    "incomplete brain coverage", "144428", "motor", "RL",
    "incomplete brain coverage", "144428", "gambling", "LR",
    "incomplete brain coverage", "144428", "motor", "LR",
    "incomplete brain coverage", "168139", "emotion", "LR",
    "incomplete brain coverage", "186545", "social", "LR",
    "incomplete brain coverage", "186545", "social", "RL",
    "incomplete brain coverage", "186545", "relational", "LR",
    "incomplete brain coverage", "186545", "relational", "RL",
    "incomplete brain coverage", "186545", "emotion", "LR",
    "incomplete brain coverage", "186545", "emotion", "RL",
    "incomplete brain coverage", "192237", "motor", "RL",
    "incomplete brain coverage", "223929", "relational", "LR",
    "incomplete brain coverage", "320826", "emotion", "RL",
    "incomplete brain coverage", "644044", "relational", "LR",
    "incomplete brain coverage", "644044", "relational", "RL",
    "incomplete brain coverage", "644044", "emotion", "LR",
    "incomplete brain coverage", "644044", "emotion", "RL",
    "incomplete brain coverage", "822244", "gambling", "LR",
    "incomplete brain coverage", "822244", "motor", "RL",
    "incomplete brain coverage", "870861", "gambling", "LR",
    "incomplete brain coverage", "870861", "motor", "LR",
    "incomplete brain coverage", "870861", "motor", "RL",
    "incomplete brain coverage", "947668", "gambling", "LR",
    "incomplete brain coverage", "947668", "gambling", "RL",
    "incomplete brain coverage", "947668", "motor", "RL"
  )
  dplyr::bind_rows(participants, runs)
}

# Drops from out (get_hcp) the participants and runs in known_issues
# (get_hcpya_known_issues).
drop_known_issues <- function(out, known_issues) {
  participants <- dplyr::filter(known_issues, is.na(task))
  runs <- dplyr::filter(known_issues, !is.na(task))
  out |>
    dplyr::filter(!sub %in% participants$sub) |>
    dplyr::anti_join(runs, by = dplyr::join_by(sub, task, ped))
}

# HCPYA participants excluded for the quality control issues that HCP flags in
# the QC_Issue column of the open-access table (src): anyone with code A
# (anatomical anomalies), B (segmentation and surface issues) or C (head coil
# instability), as the Methods state. Code D alone does not exclude.
get_hcpya_exclusion_by_other <- function(src) {
  readr::read_csv(
    src,
    col_select = c("sub" = "Subject", "QC_Issue"),
    show_col_types = FALSE
  ) |>
    dplyr::filter(stringr::str_detect(QC_Issue, "A|B|C")) |>
    dplyr::select(sub) |>
    dplyr::distinct() |>
    do_casting()
}

# Of the HCPYA participants with fMRI data (src): those excluded for the
# QC_Issue codes (exclusion), those of the rest dropped entirely for the known
# issues (known_issues), and the runs dropped for the known issues from the
# participants left. n_lost, the participants with fMRI data who were not
# analysed (by_run), should equal n_qc + n_known_issues.
count_hcpya_exclusions <- function(src, exclusion, known_issues, by_run) {
  runs <- arrow::open_dataset(src) |>
    dplyr::distinct(sub, task, ped) |>
    dplyr::collect() |>
    dplyr::mutate(
      sub = as.character(sub),
      task = stringr::str_to_lower(task),
      ped = as.character(ped)
    )
  subs <- unique(runs$sub)
  qc <- intersect(subs, exclusion$sub)
  dropped <- known_issues |>
    dplyr::filter(is.na(task), sub %in% subs, !sub %in% qc)
  dropped_runs <- known_issues |>
    dplyr::filter(!is.na(task), !sub %in% c(qc, dropped$sub)) |>
    dplyr::semi_join(runs, by = dplyr::join_by(sub, task, ped))
  analysed <- by_run |>
    dplyr::filter(dataset == "hcpya") |>
    dplyr::distinct(sub) |>
    dplyr::collect()
  tibble::tibble(
    n = length(subs),
    n_qc = length(qc),
    n_known_issues = nrow(dropped),
    n_known_issues_runs = nrow(dropped_runs),
    n_known_issues_runs_participants = dplyr::n_distinct(dropped_runs$sub),
    n_lost = length(subs) - nrow(analysed)
  )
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
