library(targets)
library(tarchetypes)
library(crew)

# TODO: convert figures to tikz

source("R/cluster.R")
source("R/ingest_config.R")
source("R/ingest_python.R")
source("R/ingest_manifests.R")
source("R/ingest_events.R")
source("R/ingest_participants.R")
source("R/models.R")
source("R/abcc_models.R")
source("R/generalization.R")
source("R/hcp.R")
source("R/ukb.R")
source("R/abcd.R")
source("R/mriqc.R")
source("R/spacetop.R")
source("R/utils.R")
source("R/spectrum.R")
source("R/qc.R")
source("R/figures.R")
source("R/cost.R")

targets::tar_option_set(
  trust_timestamps = TRUE,
  format = "parquet",
  controller = manuscript_controller(),
  deployment = "main"
)

# The ingest. fill_null replaces nulls with 0 in the raw motion parameters
# ("before") or in the filtered parameters and spectra ("after").
read_values <- tibble::tibble(
  dataset = c("hcpa", "hcpd", "hcpya", "spacetop", "abcc"),
  reader = c("hcp", "hcp", "hcp", "transforms", "transforms"),
  index = list(
    quote(INDEX$hcp),
    quote(INDEX$hcp),
    quote(INDEX$hcp),
    quote(INDEX$bids),
    quote(INDEX$bids)
  ),
  tr = c(TR$hcpa, TR$hcpd, TR$hcpya, TR$spacetop, TR$abcc),
  fill_null = c("none", "before", "before", "after", "none"),
  batch_size = c(250L, 250L, 250L, 100L, 500L),
  manifest = rlang::syms(paste0("manifest_", dataset)),
  # What a dataset's motion must pass before its runs are read.
  check = list(
    NULL,
    NULL,
    NULL,
    quote(spacetop_motion_check),
    quote(abcc_motion_check)
  )
)

# peak_col: the translation along the phase-encoding direction.
notch_values <- read_values |>
  dplyr::filter(dataset != "abcc") |>
  dplyr::mutate(
    peak_col = dplyr::if_else(dataset == "hcpya", "trans_x", "trans_y"),
    raw = rlang::syms(paste0("raw_", dataset))
  )

# ABCC's derivatives: fMRIPrep's transforms, which motion is computed from, and
# XCP-D's motion files, which it is checked against.
abcc_values <- tibble::tibble(
  derivatives = c("fmriprep", "xcpd"),
  dir = list(
    quote(ROOTS$abcc_fmriprep),
    quote(file.path(ROOTS$abcc, ABCC_XCPD))
  ),
  suffixes = list(quote(c(HMC_XFM, HMC_BOLDREF)), "_motion.tsv")
)

event_values <- tibble::tibble(
  dataset = c("hcpa", "hcpd", "hcpya", "abcc"),
  reader = c("hcp", "hcp", "hcp", "abcc"),
  batch_size = c(2000L, 2000L, 2000L, 2000L),
  manifest = rlang::syms(paste0("events_manifest_", dataset))
)

ingest_targets <- tar_option_with(
  list(
    # File lists.
    tar_target(
      nda_hcpa,
      nda_package_list(ROOTS$hcpa),
      format = "file",
      deployment = "main"
    ),
    tar_target(
      nda_results_hcpa,
      read_nda_results(nda_hcpa),
      deployment = "main"
    ),
    tar_target(
      manifest_hcpa,
      hcp_lifespan_motion(nda_results_hcpa, ROOTS$hcpa, HCP_TASKS$hcpa),
      deployment = "main"
    ),
    tar_target(
      events_manifest_hcpa,
      hcp_lifespan_evs(nda_results_hcpa, ROOTS$hcpa),
      deployment = "main"
    ),
    tar_target(
      nda_hcpd,
      nda_package_list(ROOTS$hcpd),
      format = "file",
      deployment = "main"
    ),
    tar_target(
      nda_results_hcpd,
      read_nda_results(nda_hcpd),
      deployment = "main"
    ),
    tar_target(
      manifest_hcpd,
      hcp_lifespan_motion(nda_results_hcpd, ROOTS$hcpd, HCP_TASKS$hcpd),
      deployment = "main"
    ),
    tar_target(
      events_manifest_hcpd,
      hcp_lifespan_evs(nda_results_hcpd, ROOTS$hcpd),
      deployment = "main"
    ),
    tar_target(
      hcpya_sessions,
      read_hcpya_sessions(ROOTS$hcpya),
      deployment = "main"
    ),
    tar_target(hcpya_run_list, hcpya_runs(hcpya_sessions), deployment = "main"),
    tar_target(
      hcpya_scans,
      write_parquet_atomic(
        hcpya_scan_order(file.path(
          ROOTS$hcpya,
          "sourcedata",
          "sessionSummaryCSV_1200Release"
        )),
        stored_path()
      ),
      format = stored_file,
      deployment = "main"
    ),
    tar_target(
      manifest_hcpya,
      hcpya_motion(hcpya_run_list, ROOTS$hcpya),
      deployment = "main"
    ),
    tar_target(
      events_manifest_hcpya,
      hcpya_evs(hcpya_run_list, ROOTS$hcpya),
      deployment = "main"
    ),
    tar_target(
      spacetop_head,
      git_head(ROOTS$spacetop),
      cue = ingest_cue("always"),
      deployment = "main"
    ),
    tar_target(
      spacetop_files,
      git_ls_files(ROOTS$spacetop, SPACETOP_FILES, spacetop_head),
      deployment = "main"
    ),
    tar_target(
      manifest_spacetop_confounds,
      spacetop_motion(spacetop_files, ROOTS$spacetop, SPACETOP_CONFOUNDS),
      deployment = "main"
    ),
    tar_target(
      manifest_spacetop,
      spacetop_transforms(spacetop_files, ROOTS$spacetop),
      deployment = "main"
    ),
    tar_target(
      spacetop_motion_check,
      check_motion(
        manifest_spacetop,
        manifest_spacetop_confounds,
        "fMRIPrep's confounds",
        TR$spacetop,
        survey_py_env
      )
    ),
    tar_map(
      values = abcc_values,
      names = "derivatives",
      tar_target(abcc_subject_list, abcc_subjects(dir), deployment = "main"),
      tar_target(
        abcc_subject_chunks,
        chunk(abcc_subject_list, 100),
        iteration = "list",
        deployment = "main"
      ),
      tar_target(
        abcc_files,
        list_abcc_files(dir, abcc_subject_chunks, suffixes),
        pattern = map(abcc_subject_chunks)
      )
    ),
    tar_target(
      manifest_abcc_xcpd,
      abcc_motion(abcc_files_xcpd, ROOTS$abcc),
      deployment = "main"
    ),
    tar_target(
      manifest_abcc,
      abcc_transforms(
        abcc_files_fmriprep,
        ROOTS$abcc_fmriprep,
        manifest_abcc_xcpd
      ),
      deployment = "main"
    ),
    tar_target(
      events_manifest_abcc,
      abcc_events(manifest_abcc, ROOTS$abcc),
      deployment = "main"
    ),

    # Raw motion and spectra, every dataset.
    tar_map(
      values = read_values,
      names = "dataset",
      tar_target(
        batches,
        assign_batches(manifest, batch_size, check),
        iteration = "group",
        deployment = "main"
      ),
      tar_target(
        raw,
        read_batch(batches, reader, survey_py_env),
        pattern = map(batches),
        format = stored_file
      ),
      tar_target(
        spectrum_part,
        spectrum_batch(raw, index, tr, fill_null, survey_py_env),
        pattern = map(raw),
        format = stored_file
      ),
      tar_target(
        spectrum,
        combine_parts(spectrum_part, survey_py_env),
        format = stored_file,
        deployment = "main"
      )
    ),

    # Notch filter and framewise displacement.
    tar_map(
      values = notch_values,
      names = "dataset",
      tar_target(
        peaks,
        peaks_batch(raw, index, peak_col, tr, fill_null, survey_py_env),
        pattern = map(raw),
        format = stored_file
      ),
      tar_target(
        notch,
        notch_file(peaks, peak_col, tr, survey_py_env),
        format = stored_file,
        deployment = "main"
      ),
      tar_target(
        notched,
        notch_batch(raw, notch, index, tr, fill_null, survey_py_env),
        pattern = map(raw),
        format = stored_file
      ),
      tar_target(
        motion,
        combine_parts(notched, survey_py_env),
        format = stored_file,
        deployment = "main"
      ),
      tar_target(
        runs,
        runs_file(manifest, motion, index, survey_py_env),
        format = stored_file,
        deployment = "main"
      )
    ),

    # The same for ABCC, with the bands and the filter of its XCP-D.
    tar_target(
      notch_abcc,
      abcc_notch_file(ABCC_BANDS),
      format = stored_file,
      deployment = "main"
    ),
    tar_target(
      notched_abcc,
      notch_batch(
        raw_abcc,
        notch_abcc,
        INDEX$bids,
        TR$abcc,
        "none",
        survey_py_env,
        band_by = "ses",
        band_stop = "xcpd"
      ),
      pattern = map(raw_abcc),
      format = stored_file
    ),
    tar_target(
      motion_abcc,
      combine_parts(notched_abcc, survey_py_env),
      format = stored_file,
      deployment = "main"
    ),
    tar_target(
      runs_abcc,
      runs_file(manifest_abcc, motion_abcc, INDEX$bids, survey_py_env),
      format = stored_file,
      deployment = "main"
    ),
    tar_target(
      abcc_motion_check,
      check_motion(
        manifest_abcc,
        manifest_abcc_xcpd,
        "XCP-D",
        TR$abcc,
        survey_py_env,
        notch = notch_abcc,
        band_by = "ses"
      )
    ),

    # Events.
    tar_map(
      values = event_values,
      names = "dataset",
      tar_target(
        events_batches,
        assign_batches(manifest, batch_size),
        iteration = "group",
        deployment = "main"
      ),
      tar_target(
        events_part,
        events_batch(events_batches, reader),
        pattern = map(events_batches),
        format = stored_file
      ),
      tar_target(
        events,
        combine_parts(events_part, survey_py_env),
        format = stored_file,
        deployment = "main"
      )
    ),

    # Tables.
    tar_target(
      abcc_phenotype,
      abcc_phenotype_files(ROOTS$abcc),
      format = "file",
      deployment = "main"
    ),
    tar_target(
      abcc_model_tables,
      abcc_model_table_files(ROOTS$abcc),
      format = "file",
      deployment = "main"
    ),
    tar_target(
      hcpa_ndar_subject,
      TABLE_FILES[["hcpa_ndar_subject"]],
      format = "file",
      deployment = "main"
    ),
    tar_target(
      hcpa_vitals,
      TABLE_FILES[["hcpa_vitals"]],
      format = "file",
      deployment = "main"
    ),
    tar_target(
      hcpd_ndar_subject,
      TABLE_FILES[["hcpd_ndar_subject"]],
      format = "file",
      deployment = "main"
    ),
    tar_target(
      hcpd_vitals,
      TABLE_FILES[["hcpd_vitals"]],
      format = "file",
      deployment = "main"
    ),
    tar_target(
      hcpya_unrestricted,
      TABLE_FILES[["hcpya_unrestricted"]],
      format = "file",
      deployment = "main"
    ),
    tar_target(
      hcpya_restricted,
      TABLE_FILES[["hcpya_restricted"]],
      format = "file",
      deployment = "main"
    ),
    # Needs internet access.
    tar_target(
      spacetop_participants,
      download_file(SPACETOP_PARTICIPANTS_URL, stored_path()),
      format = stored_file,
      deployment = "main",
      error = "continue"
    ),
    tar_target(
      session_reports_hcpa,
      nda_session_reports(nda_hcpa, ROOTS$hcpa),
      deployment = "main"
    ),
    tar_target(
      hcpa_scans,
      write_parquet_atomic(
        hcp_lifespan_scan_order(session_reports_hcpa),
        stored_path()
      ),
      format = stored_file,
      deployment = "main"
    ),
    tar_target(
      session_reports_hcpd,
      nda_session_reports(nda_hcpd, ROOTS$hcpd),
      deployment = "main"
    ),
    tar_target(
      hcpd_scans,
      write_parquet_atomic(
        hcp_lifespan_scan_order(session_reports_hcpd),
        stored_path()
      ),
      format = stored_file,
      deployment = "main"
    )
  ),
  format = "qs",
  deployment = "worker",
  resources = worker_resources("ingest"),
  cue = ingest_cue()
)

# Motion groups in the ABCD (R/abcc_models.R): the baseline session's targets.
abcc_session_targets <- list(
  tar_target(
    abcc_children,
    get_abcc_children(
      by_run,
      manifest_abcc_xcpd,
      abcd_demographics,
      c(abcc_phenotype, abcc_model_tables),
      abcc_phenotype_dir(abcc_phenotype),
      abcc_pilot
    )
  ),
  tar_target(
    abcc_rest_runs,
    get_abcc_rest_runs(by_run, manifest_abcc_xcpd, abcc_children)
  ),
  tar_target(
    abcc_fc_runs,
    make_abcc_fc_runs(manifest_abcc_xcpd, abcc_rest_runs)
  ),
  tar_target(
    abcc_fc_chunks,
    split_abcc_fc_runs(abcc_fc_runs),
    iteration = "list",
    format = "qs"
  ),
  tar_target(
    abcc_fc,
    abcc_chunk_fc(abcc_fc_chunks, abcc_fc_py, models_py_env),
    pattern = map(abcc_fc_chunks),
    deployment = "worker",
    resources = worker_resources("abcc")
  ),
  tar_target(abcc_parcels, choose_abcc_parcels(abcc_fc), format = "qs"),
  tar_target(abcc_runs, abcc_usable_runs(abcc_rest_runs, abcc_parcels)),
  tar_target(
    abcc_gram_runs,
    abcc_run_gram(abcc_fc, abcc_parcels, abcc_fc_py, models_py_env),
    format = "qs",
    deployment = "worker",
    resources = worker_resources("large")
  ),
  tarchetypes::tar_map(
    values = ABCC_CONTRASTS,
    names = contrast,
    tar_target(
      abcc_units,
      make_abcc_units(
        contrast,
        abcc_children,
        abcc_runs,
        abcc_lrr_py,
        models_py_env
      )
    ),
    tar_target(
      abcc_gram,
      abcc_unit_gram(
        abcc_units,
        abcc_fc,
        abcc_gram_runs,
        abcc_fc_py,
        models_py_env
      ),
      format = "qs",
      deployment = "worker",
      retrieval = "worker",
      resources = worker_resources("large")
    ),
    tar_target(abcc_adjust, abcc_adjustment_rows(adjustments)),
    tar_target(
      abcc_perm_adjust,
      dplyr::filter(abcc_adjust, measures == "phenotypes")
    ),
    tar_target(
      abcc_lrr,
      fit_abcc(
        abcc_gram,
        abcc_units,
        abcc_adjust,
        abcc_chunks,
        abcc_n_train,
        abcc_lrr_py,
        lrr_py,
        models_py_env,
        abcc_models_check
      ),
      pattern = cross(abcc_adjust, abcc_chunks),
      iteration = "list",
      format = "qs",
      deployment = "worker",
      retrieval = "worker",
      resources = worker_resources("abcc")
    ),
    tar_target(
      abcc_perm,
      run_abcc_permutations(
        abcc_gram,
        abcc_units,
        abcc_perm_adjust,
        abcc_perm_blocks,
        abcc_n_train,
        abcc_lrr_py,
        lrr_py,
        models_py_env,
        abcc_models_check
      ),
      pattern = cross(abcc_perm_adjust, abcc_perm_blocks),
      deployment = "worker",
      retrieval = "worker",
      resources = worker_resources("abcc")
    )
  ),
  tar_target(
    abcc_n_train,
    choose_abcc_n_train(
      list(c1 = abcc_units_c1, c2 = abcc_units_c2, c3 = abcc_units_c3),
      abcc_lrr_py,
      models_py_env
    ),
    format = "qs"
  ),
  tar_target(
    abcc_scores,
    bind_abcc(list(abcc_lrr_c1, abcc_lrr_c2, abcc_lrr_c3), "scores")
  ),
  tar_target(
    abcc_pooled,
    bind_abcc(list(abcc_lrr_c1, abcc_lrr_c2, abcc_lrr_c3), "pooled")
  ),
  tar_target(
    abcc_permutations,
    dplyr::bind_rows(abcc_perm_c1, abcc_perm_c2, abcc_perm_c3)
  ),
  tar_target(
    abcc_design,
    summarise_abcc_design(
      list(c1 = abcc_units_c1, c2 = abcc_units_c2, c3 = abcc_units_c3),
      abcc_n_train,
      abcc_parcels
    ),
    format = "qs"
  ),
  tar_target(
    abcc_fits,
    summarise_abcc_fits(abcc_outcomes(abcc_scores), abcc_outcomes(abcc_pooled)),
    format = "qs"
  ),
  tar_target(
    abcc_tests,
    summarise_abcc_permutations(
      abcc_outcomes(abcc_permutations),
      abcc_children
    ),
    format = "qs"
  ),
  tar_target(fig_abcc, make_fig_abcc(abcc_tests), format = "qs")
)

# The same targets in Year 2, named *_Year2. abcc_year2() wraps those that read a
# session's data or write its files.
abcc_year2_targets <- tarchetypes::tar_map(
  values = tibble::tibble(session = "Year2"),
  abcc_session_targets
) |>
  tarchetypes::tar_hook_outer(
    abcc_year2(.x, ABCC_MEASURES = abcc_measures_Year2),
    names = tidyselect::all_of("abcc_children_Year2")
  ) |>
  tarchetypes::tar_hook_outer(
    abcc_year2(.x),
    names = tidyselect::all_of(c(
      "abcc_rest_runs_Year2",
      "abcc_fc_runs_Year2",
      "abcc_fc_Year2",
      "abcc_gram_runs_Year2"
    ))
  )

list(
  ingest_targets,
  tar_target(
    ukb_source,
    "data/motion/derivatives/ukb.parquet",
    format = "file"
  ),
  tar_target(ukb_eprime, "data/25748_2_0.txt", format = "file"),
  tar_target(ukb_responses, get_ukb_responses(ukb_eprime)),
  tar_target(hcpya_events, get_hcpya_events(events_hcpya, hcpya)),
  tar_target(ukb_beh, "data/ukb677207_bulk.parquet", format = "file"),
  tar_target(ukb_events, get_ukb_design()),
  tar_target(
    ukb_exclusion,
    get_ukb_exclusion(bulk = ukb_beh),
    deployment = "main"
  ),
  tar_target(ukb, get_ukb(src = ukb_source, exclusion = ukb_exclusion)),
  tar_target(spacetop, get_spacetop(motion_spacetop), deployment = "main"),
  tar_target(
    hcpya_exclusion,
    get_hcpya_exclusion_by_other(hcpya_unrestricted),
    deployment = "main"
  ),
  tar_target(hcpya_known_issues, get_hcpya_known_issues()),
  tar_target(
    hcpya,
    get_hcp(
      motion_hcpya,
      hcpya_exclusion,
      scans = hcpya_scans,
      known_issues = hcpya_known_issues
    ),
    deployment = "main"
  ),
  tar_target(
    hcpa,
    get_hcp(motion_hcpa, hcpa_exclusion, scans = hcpa_scans),
    deployment = "main"
  ),
  tar_target(
    hcpd_exclusion_src,
    "data/exclusion/HCD_LS2.0_anat_anomalies_Rad_reads.xlsx",
    format = "file"
  ),
  tar_target(hcpd_exclusion, get_hcp_ls_exclusion_by_other(hcpd_exclusion_src)),
  tar_target(
    hcpa_exclusion_src,
    "data/exclusion/HCA_LS2.0_anat_anomalies_Rad_reads.xlsx",
    format = "file"
  ),
  tar_target(hcpa_exclusion, get_hcp_ls_exclusion_by_other(hcpa_exclusion_src)),
  tar_target(hcpd, get_hcp(motion_hcpd, hcpd_exclusion, scans = hcpd_scans)),
  tar_target(abcd_source, read_abcc_sources(runs_abcc), format = "qs"),
  tar_target(
    abcd_exclusion,
    get_abcd_exclusion_demographics(abcd_source, abcd_demographics)
  ),
  tar_target(abcd_events, get_abcd_events(events_abcc)),
  tar_target(
    abcd,
    get_abcd(
      motion_abcc,
      abcd_source,
      abcd_exclusion,
      abcc_phenotype_dir(abcc_phenotype)
    )
  ),
  tarchetypes::tar_group_by(
    datasets,
    bind_datasets(list(
      hcpya = hcpya,
      hcpa = hcpa,
      hcpd = hcpd,
      ukb = ukb,
      abcd = abcd,
      spacetop = spacetop
    )),
    dataset
  ),
  tar_target(
    by_time,
    summarise_by_time(datasets),
    pattern = map(datasets),
    deployment = "main"
  ),
  tar_target(
    by_run,
    summarise_by(datasets, .cols = c(dataset, task, scan, ses, sub, filtered)),
    pattern = map(datasets),
    deployment = "main"
  ),
  tar_target(ukb_demographics, get_ukb_demographics(ukb_beh)),
  tar_target(
    hcpya_demographics,
    get_hcpya_demographics(hcpya_unrestricted, hcpya_restricted, hcpya)
  ),
  tar_target(
    spacetop_demographics,
    get_spacetop_demographics(spacetop_participants)
  ),
  tar_target(
    hcpd_demographics,
    get_hcpd_demographics(hcpd, hcpd_ndar_subject, hcpd_vitals)
  ),
  tar_target(
    hcpa_demographics,
    get_hcpa_demographics(hcpa, hcpa_ndar_subject, hcpa_vitals)
  ),
  tar_target(
    abcd_demographics,
    get_abcd_demographics(abcd_source, abcc_phenotype_dir(abcc_phenotype))
  ),
  tar_target(
    demographics,
    get_demographics(
      datasets = list(
        ukb = ukb_demographics,
        hcpya = hcpya_demographics,
        spacetop = spacetop_demographics,
        hcpd = hcpd_demographics,
        hcpa = hcpa_demographics,
        abcd = abcd_demographics
      ),
      by_run = by_run
    )
  ),
  tar_target(
    demographics_tsv,
    write_demographics(demographics, "data/demographics/demographics.tsv"),
    format = "file"
  ),
  tar_target(
    lost_strict,
    get_lost_strict(datasets, by_run = by_run),
    pattern = map(datasets)
  ),
  tar_target(lost_lenient, get_lost_lenient(by_run = by_run)),
  tar_target(lost, bind_lost(strict = lost_strict, lenient = lost_lenient)),
  tar_target(
    hcpa_spectrum,
    get_hcpa_spectrum(src = spectrum_hcpa, hcpa = hcpa, by_run = by_run)
  ),
  tar_target(
    hcpd_spectrum,
    get_hcpd_spectrum(spectrum_hcpd, hcpd, by_run = by_run)
  ),
  tar_target(
    hcpya_spectrum,
    get_hcpya_spectrum(src = spectrum_hcpya, hcpya = hcpya, by_run = by_run)
  ),
  tar_target(
    abcd_spectrum,
    get_abcd_spectrum(src = spectrum_abcc, by_run = by_run),
    deployment = "worker",
    retrieval = "worker",
    resources = worker_resources("large")
  ),
  tar_target(
    spacetop_spectrum,
    get_spacetop_spectrum(
      src = spectrum_spacetop,
      spacetop = spacetop,
      by_run = by_run
    )
  ),
  tar_target(
    ukb_spectrum_src,
    "data/motion/derivatives/ukb_spectrum.parquet",
    format = "file"
  ),
  tar_target(
    ukb_spectrum,
    get_ukb_spectrum(src = ukb_spectrum_src, ukb = ukb, by_run = by_run)
  ),
  tar_target(mriqc_src, "data/bold", format = "file"),
  tar_target(mriqc_tr, summarise_mriqc_tr(mriqc_src)),
  tar_target(
    fig_age_chart,
    make_fig_demographics(by_run, demographics, mriqc_src),
    packages = c("patchwork"),
    format = "qs"
  ),
  tar_target(
    fig_by_time_hcpya,
    make_fig_by_time_hcpya(by_time, hcpya_events = hcpya_events),
    packages = c("patchwork"),
    format = "qs"
  ),
  tar_target(hcpd_event_times, get_hcpad_event_times(events_hcpd)),
  tar_target(
    fig_by_time_hcpd,
    make_fig_by_time_hcpd(
      hcpd = hcpd,
      hcpd_event_times = hcpd_event_times,
      by_time = by_time
    ),
    packages = c("patchwork"),
    format = "qs"
  ),
  tar_target(hcpa_event_times, get_hcpad_event_times(events_hcpa)),
  tar_target(
    fig_by_time_hcpa,
    make_fig_by_time_hcpa(
      hcpa = hcpa,
      hcpa_event_times = hcpa_event_times,
      by_time = by_time
    ),
    packages = c("patchwork"),
    format = "qs"
  ),
  tar_target(
    fig_by_time_ukb,
    make_fig_by_time_ukb(
      ukb_events = ukb_events,
      ukb_responses = ukb_responses,
      by_time = by_time
    ),
    packages = c("patchwork"),
    format = "qs"
  ),
  tar_target(
    fig_by_time_abcd,
    make_fig_by_time_abcd(abcd_events = abcd_events, by_time = by_time),
    packages = c("patchwork"),
    format = "qs"
  ),
  tar_target(
    fig_by_time_spacetop,
    make_fig_by_time_spacetop(by_time = by_time),
    packages = c("patchwork"),
    format = "qs"
  ),
  tar_target(
    fig_by_time,
    make_fig_by_time(
      by_time = by_time,
      hcpya_events = hcpya_events,
      ukb_events = ukb_events,
      ukb_responses = ukb_responses
    ),
    packages = c("patchwork"),
    format = "qs"
  ),
  tar_target(
    fig_by_run,
    make_fig_by_run(by_run = by_run, demographics = demographics),
    format = "qs"
  ),
  tar_target(
    fig_by_run_detail,
    make_fig_by_run_detail(by_run = by_run, demographics = demographics),
    packages = c("patchwork"),
    format = "qs"
  ),
  tar_target(
    fig_all_motion_exclusion,
    make_fig_all_motion_exclusion(lost = lost),
    packages = c("patchwork"),
    format = "qs"
  ),
  tar_target(
    fig_all_motion_exclusion2,
    make_fig_all_motion_exclusion(lost = lost, filtered = TRUE),
    packages = c("patchwork"),
    format = "qs"
  ),
  tar_target(
    lost_by_cohort,
    summarise_lost_by_cohort(
      by_run = by_run,
      lost_strict2 = lost_strict2,
      demographics = demographics
    ),
    format = "qs"
  ),
  tar_target(
    fig_lost_by_cohort,
    make_fig_lost_by_cohort(lost_by_cohort),
    format = "qs"
  ),
  tar_target(
    lost_by_person,
    summarise_lost_by_person(lost_strict2, demographics = demographics),
    format = "qs"
  ),
  tar_target(
    lost_demographics,
    summarise_lost_demographics(lost_by_person),
    format = "qs"
  ),
  tar_target(
    fig_lost_demographics,
    make_fig_lost_demographics(lost_demographics),
    packages = c("patchwork"),
    format = "qs"
  ),
  tar_target(group_highlow, make_group_highlow(by_run)),
  tar_target(
    fig_groups,
    make_fig_cluster(by_run, group_highlow),
    packages = c("patchwork"),
    format = "qs"
  ),
  tar_target(
    lost_strict2,
    get_lost_strict_for_modeling(datasets, by_run = by_run),
    pattern = map(datasets)
  ),
  tar_target(
    params,
    list(k0 = 0.3025303, k1 = 164.3939, k2 = 7128.788),
    format = "qs"
  ),
  tar_target(cost_plot, plot_cost(by_run), format = "qs"),
  tar_target(cost_lost_plot, plot_cost_lost(by_run), format = "qs"),
  tar_target(
    acc_decrease_plot,
    plot_acc_decrease(by_run, params = params),
    format = "qs"
  ),
  tar_target(
    fig_cost,
    make_fig_cost(cost_plot, cost_lost_plot, acc_decrease_plot),
    format = "qs",
    packages = "patchwork"
  ),
  # HCPYA prediction models.
  tar_target(key_measures, get_key_measures(), format = "qs"),
  tar_target(
    model_pool,
    get_model_pool(by_run, hcpya_unrestricted, hcpya_restricted, key_measures)
  ),
  tar_target(
    model_pool_table,
    make_model_pool_table(model_pool, key_measures, hcpya_restricted)
  ),
  tar_target(fc_py, "python/make_hcp_fc.py", format = "file"),
  tar_target(lrr_py, "python/lrr.py", format = "file"),
  tar_target(permute_py, "python/permute_lrr.py", format = "file"),
  tar_target(models_py_env, models_python_env(pixi_lock), format = "qs"),
  tar_target(
    models_check,
    check_models(lrr_py, fc_py, models_py_env),
    format = "qs",
    deployment = "worker",
    resources = worker_resources("models")
  ),
  tar_target(
    schaefer_dlabel,
    "data/Schaefer2018_400Parcels_7Networks_order.dlabel.nii",
    format = "file"
  ),
  tar_target(fc_subs, pool_subs(model_pool_table), format = "qs"),
  tar_target(
    fc,
    participant_fc(fc_subs, schaefer_dlabel, fc_py, models_py_env),
    pattern = map(fc_subs),
    deployment = "worker",
    resources = worker_resources("models")
  ),
  tar_target(fc_lengths, FC_LENGTHS, format = "qs"),
  tar_target(
    gram,
    gram_matrix(fc, fc_subs, fc_lengths, lrr_py, models_py_env),
    pattern = map(fc_lengths),
    iteration = "list",
    format = "qs",
    deployment = "worker",
    retrieval = "worker",
    resources = worker_resources("models")
  ),
  tar_target(
    gram_main,
    purrr::detect(gram, \(g) g$length == MAIN_LENGTH),
    format = "qs"
  ),
  # The low-motion group (TRUE) and the high-motion group (FALSE)
  tar_target(lrr_groups, c(TRUE, FALSE), format = "qs"),
  tar_target(
    lrr_chunks,
    unname(split(LRR_SPLITS, (seq_along(LRR_SPLITS) - 1L) %/% LRR_CHUNK)),
    iteration = "list",
    format = "qs"
  ),
  tar_target(
    lrr,
    fit_lrr(
      gram,
      model_pool_table,
      lrr_groups,
      lrr_chunks,
      lrr_py,
      models_py_env,
      models_check
    ),
    pattern = cross(gram, lrr_groups, lrr_chunks),
    iteration = "list",
    format = "qs",
    deployment = "worker",
    retrieval = "worker",
    resources = worker_resources("models")
  ),
  tar_target(lrr_scores, bind_lrr(lrr, "scores")),
  tar_target(lrr_predictions, bind_lrr(lrr, "predictions")),
  tar_target(perm_tasks, seq_len(PERMUTATIONS$n_tasks) - 1L, format = "qs"),
  tar_target(
    permutation_runs,
    run_permutations(
      gram_main,
      model_pool_table,
      perm_tasks,
      lrr_py,
      permute_py,
      models_py_env,
      models_check
    ),
    pattern = map(perm_tasks),
    deployment = "worker",
    retrieval = "worker",
    resources = worker_resources("models")
  ),
  tar_target(performance, get_performance(lrr_scores)),
  tar_target(
    performance_fits,
    fit_performance_curves(performance),
    format = "qs"
  ),
  tar_target(
    phenotype_spread,
    summarise_phenotype_spread(model_pool, key_measures),
    format = "qs"
  ),
  tar_target(
    fig_performance,
    make_fig_performance(performance, random_exclusion),
    packages = "patchwork",
    format = "qs"
  ),
  tar_target(
    fig_performance_grid,
    make_fig_performance_grid(performance, performance_fits),
    packages = "patchwork",
    format = "qs"
  ),
  tar_target(
    prediction_rescoring,
    rescore_predictions(lrr_predictions, model_pool)
  ),
  tar_target(
    motion_comparison,
    compare_motion_groups(
      prediction_rescoring,
      phenotype_spread,
      performance,
      permutation_tests
    ),
    format = "qs"
  ),
  tar_target(
    spread_reweighting,
    reweight_spread(
      lrr_predictions,
      model_pool,
      key_measures,
      prediction_rescoring
    ),
    format = "qs"
  ),
  tar_target(
    fig_spread,
    make_fig_spread(motion_comparison, phenotype_spread),
    packages = "patchwork",
    format = "qs"
  ),
  tar_target(permutations, read_permutations(permutation_runs)),
  tar_target(
    permutation_tests,
    summarise_permutations(permutations),
    format = "qs"
  ),
  tar_target(
    random_exclusion,
    compare_with_random(performance, permutations, model_pool, key_measures),
    format = "qs"
  ),
  tar_target(
    fig_permutation,
    make_fig_permutation(permutation_tests),
    packages = "patchwork",
    format = "qs"
  ),
  # Models adjusted for motion (suffixes _fd and _fdconn).
  tarchetypes::tar_map(
    values = tibble::tibble(
      adjustment = c("fd", "fdconn"),
      covariates = c("age+sex+fd", "age+sex"),
      feature_covariates = c("none", "fd")
    ),
    names = adjustment,
    tar_target(
      lrr,
      fit_lrr(
        gram_main,
        model_pool_table,
        lrr_groups,
        lrr_chunks,
        lrr_py,
        models_py_env,
        models_check,
        nsubs = MAIN_NSUB,
        covariates = covariates,
        feature_covariates = feature_covariates
      ),
      pattern = cross(lrr_groups, lrr_chunks),
      iteration = "list",
      format = "qs",
      deployment = "worker",
      retrieval = "worker",
      resources = worker_resources("models")
    ),
    tar_target(performance, get_performance(bind_lrr(lrr, "scores"))),
    tar_target(
      prediction_rescoring,
      rescore_predictions(bind_lrr(lrr, "predictions"), model_pool)
    ),
    tar_target(
      phenotype_spread,
      summarise_phenotype_spread(
        model_pool,
        key_measures,
        covariates = covariates
      ),
      format = "qs"
    ),
    tar_target(
      permutation_runs,
      run_permutations(
        gram_main,
        model_pool_table,
        perm_tasks,
        lrr_py,
        permute_py,
        models_py_env,
        models_check,
        covariates = covariates,
        feature_covariates = feature_covariates
      ),
      pattern = map(perm_tasks),
      deployment = "worker",
      retrieval = "worker",
      resources = worker_resources("models")
    ),
    tar_target(permutations, read_permutations(permutation_runs)),
    tar_target(
      permutation_tests,
      summarise_permutations(permutations),
      format = "qs"
    ),
    tar_target(
      motion_comparison,
      compare_motion_groups(
        prediction_rescoring,
        phenotype_spread,
        performance,
        permutation_tests,
        refit = FALSE
      ),
      format = "qs"
    ),
    tar_target(
      random_exclusion,
      compare_with_random(
        performance,
        permutations,
        model_pool,
        key_measures,
        covariates = covariates
      ),
      format = "qs"
    )
  ),
  tar_target(
    motion_adjustment,
    summarise_motion_adjustment(
      comparisons = list(
        none = motion_comparison,
        fd = motion_comparison_fd,
        fdconn = motion_comparison_fdconn
      ),
      random = list(
        none = random_exclusion,
        fd = random_exclusion_fd,
        fdconn = random_exclusion_fdconn
      )
    ),
    format = "qs"
  ),
  tar_target(
    fig_motion_adjustment,
    make_fig_motion_adjustment(motion_adjustment),
    packages = "patchwork",
    format = "qs"
  ),
  # Motion groups in the ABCD (R/abcc_models.R), at baseline and in Year 2.
  tar_target(abcc_lrr_py, "python/abcc_lrr.py", format = "file"),
  tar_target(abcc_fc_py, "python/abcc_fc.py", format = "file"),
  tar_target(
    abcc_models_check,
    check_abcc_models(abcc_lrr_py, abcc_fc_py, lrr_py, models_py_env),
    format = "qs",
    deployment = "worker",
    resources = worker_resources("abcc")
  ),
  tar_target(
    abcc_pilot,
    abcc_pilot_size(),
    format = "qs",
    cue = tar_cue("always")
  ),
  tar_target(
    abcc_chunks,
    unname(split(ABCC_SPLITS, (seq_along(ABCC_SPLITS) - 1L) %/% ABCC_CHUNK)),
    iteration = "list",
    format = "qs"
  ),
  tar_target(
    abcc_perm_blocks,
    make_abcc_perm_blocks(abcc_n_perm()),
    iteration = "list",
    format = "qs",
    cue = tar_cue("always")
  ),
  abcc_session_targets,
  tar_target(
    abcc_measure_shares_Year2,
    abcc_year2(get_abcc_measure_shares(
      by_run,
      manifest_abcc_xcpd,
      c(abcc_phenotype, abcc_model_tables)
    ))
  ),
  tar_target(
    abcc_measures_Year2,
    choose_abcc_measures(abcc_measure_shares_Year2)
  ),
  abcc_year2_targets,
  tar_target(
    abcc_sessions,
    compare_abcc_sessions(
      abcc_permutations,
      abcc_permutations_Year2,
      abcc_measures_Year2
    )
  ),
  # Do models carry over between motion groups (R/generalization.R)?
  tar_target(cross_py, "python/cross_lrr.py", format = "file"),
  tar_target(
    cross_check,
    check_cross_models(
      cross_py,
      abcc_lrr_py,
      permute_py,
      lrr_py,
      models_py_env
    ),
    format = "qs",
    deployment = "worker",
    resources = worker_resources("models")
  ),
  tar_target(
    cross_runs,
    run_cross_permutations(
      gram_main,
      model_pool_table,
      cross_adjust_hcpya,
      perm_tasks,
      cross_py,
      abcc_lrr_py,
      permute_py,
      lrr_py,
      models_py_env,
      cross_check
    ),
    pattern = cross(cross_adjust_hcpya, perm_tasks),
    deployment = "worker",
    retrieval = "worker",
    resources = worker_resources("models")
  ),
  tar_target(
    cross_perm_chunks,
    seq_len(CROSS_SIMULATIONS$chunks[["permutation"]]) - 1L,
    format = "qs"
  ),
  tar_target(
    cross_sim_tasks,
    seq_len(CROSS_SIMULATIONS$n_tasks) - 1L,
    format = "qs"
  ),
  tar_target(
    cross_sim_perms_hcpya,
    simulate_cross_permutations(
      gram_main,
      model_pool_table,
      cross_scenarios_hcpya,
      cross_perm_chunks,
      cross_sim_tasks,
      abcc_n_train = NULL,
      cross_py,
      abcc_lrr_py,
      permute_py,
      lrr_py,
      models_py_env,
      cross_check
    ),
    pattern = cross(cross_scenarios_hcpya, cross_perm_chunks, cross_sim_tasks),
    deployment = "worker",
    retrieval = "worker",
    resources = worker_resources("models")
  ),
  # The ABCD's observed groups, scored as the HCPYA's, and its simulated
  # permutation tests
  tarchetypes::tar_map(
    values = tibble::tibble(
      contrast = ABCC_CONTRASTS$contrast,
      gram = rlang::syms(paste0("abcc_gram_", contrast)),
      units = rlang::syms(paste0("abcc_units_", contrast)),
      cross_adjust = rlang::syms(paste0("cross_adjust_", contrast)),
      cross_scenarios = rlang::syms(paste0("cross_scenarios_", contrast))
    ),
    names = contrast,
    tar_target(
      cross_rescored,
      run_cross_permutations(
        gram,
        units,
        cross_adjust,
        task = 0L,
        cross_py,
        abcc_lrr_py,
        permute_py,
        lrr_py,
        models_py_env,
        cross_check,
        n_perm = 0L,
        n_tasks = 1L,
        abcc_n_train = abcc_n_train
      ),
      pattern = map(cross_adjust),
      deployment = "worker",
      retrieval = "worker",
      resources = worker_resources("abcc")
    ),
    tar_target(
      cross_sim_perms,
      simulate_cross_permutations(
        gram,
        units,
        cross_scenarios,
        cross_perm_chunks,
        cross_sim_tasks,
        abcc_n_train,
        cross_py,
        abcc_lrr_py,
        permute_py,
        lrr_py,
        models_py_env,
        cross_check
      ),
      pattern = cross(cross_scenarios, cross_perm_chunks, cross_sim_tasks),
      deployment = "worker",
      retrieval = "worker",
      resources = worker_resources("abcc")
    )
  ),
  tar_target(cross_half_tasks, seq_len(SPLIT_HALF$n_tasks) - 1L, format = "qs"),
  tar_target(
    cross_half_chunks,
    seq_len(CROSS_SIMULATIONS$chunks[["split_half"]]) - 1L,
    format = "qs"
  ),
  tarchetypes::tar_map(
    values = tibble::tibble(
      contrast = CROSS_COMPARISONS,
      gram = rlang::syms(c("gram_main", paste0("abcc_gram_c", 1:3))),
      units = rlang::syms(c("model_pool_table", paste0("abcc_units_c", 1:3))),
      adjustments = c(rep("none+fd+fdconn", 3), "none")
    ),
    names = contrast,
    tar_target(cross_adjust, abcc_adjustment_rows(adjustments)),
    tar_target(cross_scenarios, cross_scenario_rows(contrast)),
    tar_target(
      cross_halves,
      run_cross_halves(
        gram,
        units,
        cross_adjust,
        cross_half_tasks,
        cross_py,
        abcc_lrr_py,
        permute_py,
        lrr_py,
        models_py_env,
        cross_check
      ),
      pattern = cross(cross_adjust, cross_half_tasks),
      deployment = "worker",
      retrieval = "worker",
      resources = worker_resources("abcc")
    ),
    tar_target(
      cross_sim_halves,
      run_cross_halves(
        gram,
        units,
        abcc_adjustment_rows("none"),
        cross_half_tasks,
        cross_py,
        abcc_lrr_py,
        permute_py,
        lrr_py,
        models_py_env,
        cross_check,
        chunk = cross_half_chunks,
        scenarios = cross_scenarios
      ),
      pattern = cross(cross_half_chunks, cross_half_tasks),
      deployment = "worker",
      retrieval = "worker",
      resources = worker_resources("abcc")
    )
  ),
  tar_target(
    cross_sim_half_tests,
    test_cross_halves(
      dplyr::bind_rows(
        cross_sim_halves_hcpya,
        cross_sim_halves_c1,
        cross_sim_halves_c2,
        cross_sim_halves_c3
      ),
      cross_py,
      abcc_lrr_py,
      permute_py,
      lrr_py,
      models_py_env
    )
  ),
  tar_target(
    cross_error_rates,
    summarise_cross_simulations(
      dplyr::bind_rows(
        cross_sim_perms_hcpya,
        cross_sim_perms_c1,
        cross_sim_perms_c2,
        cross_sim_perms_c3
      ),
      cross_sim_half_tests
    )
  ),
  tar_target(
    cross_half_tests,
    test_cross_halves(
      dplyr::bind_rows(
        cross_halves_hcpya,
        cross_halves_c1,
        cross_halves_c2,
        cross_halves_c3
      ),
      cross_py,
      abcc_lrr_py,
      permute_py,
      lrr_py,
      models_py_env
    )
  ),
  tar_target(
    generalization,
    summarise_generalization(
      cross_runs,
      abcc_outcomes(abcc_permutations),
      dplyr::bind_rows(cross_rescored_c1, cross_rescored_c2, cross_rescored_c3),
      cross_half_tests,
      cross_error_rates,
      model_pool_table
    ),
    format = "qs"
  ),
  tar_target(
    fig_generalization,
    make_fig_generalization(generalization),
    packages = "patchwork",
    format = "qs"
  ),
  tar_target(fig_power, make_fig_power(by_run, lost), format = "qs"),
  tar_target(
    fig_hcp_psych,
    make_fig_hcp_psych(by_run, hcpya_restricted),
    format = "qs"
  ),
  tar_target(timeseries_src, "data/timeseries", format = "file"),
  tar_target(
    ukb_subs,
    get_ukb_subs(by_run, timeseries_src, n = 500),
    format = "qs"
  ),
  tar_target(ukb_dvars_src, "data/dvars/ukb.parquet", format = "file"),
  tar_target(qc_fd_ukb_real0, get_qc_fd_ukb_real(ukb, ukb_subs, ukb_dvars_src)),
  tarchetypes::tar_group_by(qc_fd_ukb_real, qc_fd_ukb_real0, sub),
  tar_target(iter, seq_len(10), format = "qs"),
  tar_target(
    qc_fd_ukb0,
    get_qc_fd_ukb(dplyr::select(qc_fd_ukb_real, -tar_group), new_iter = iter),
    pattern = cross(qc_fd_ukb_real, iter)
  ),
  tar_target(type_id, c("clean", "raw", "rawraw"), format = "qs"), # for ukb timeseries
  tarchetypes::tar_group_by(
    qc_fd_ukb,
    tidyr::crossing(qc_fd_ukb0, threshold = seq(0.01, .2, by = 0.02)),
    threshold,
    sub
  ),
  # retrieval stays "auto", so that each branch gets only its slice of
  # qc_fd_ukb from the main process.
  tar_target(
    mac_prep,
    get_mac_prep(
      d = dplyr::select(qc_fd_ukb, -tar_group),
      timeseries_src = timeseries_src,
      type_id = type_id
    ),
    pattern = cross(qc_fd_ukb, type_id),
    deployment = "worker",
    resources = worker_resources("mac")
  ),
  tar_target(
    mac0,
    get_mac(mac_prep, real = qc_fd_ukb_real, timeseries_src = timeseries_src),
    pattern = map(mac_prep),
    deployment = "worker",
    resources = worker_resources("mac")
  ),
  tar_target(
    mac,
    mac0 |>
      dplyr::summarise(
        v = var(mac),
        sem = sd(mac) / sqrt(dplyr::n()),
        mac = mean(mac),
        .by = c(threshold, type, filtered)
      ),
  ),
  tar_target(fig_mac, make_fig_mac(mac), format = "qs"),
  tar_target(
    orig_counts,
    get_orig_counts(
      ukb_source = ukb_source,
      spacetop_source = motion_spacetop,
      abcd_source = abcd_source,
      hcpya_source = motion_hcpya,
      hcpa_source = motion_hcpa,
      hcpd_source = motion_hcpd
    )
  ),
  tar_target(
    hcpya_exclusion_counts,
    count_hcpya_exclusions(
      motion_hcpya,
      hcpya_exclusion,
      hcpya_known_issues,
      by_run
    )
  ),
  tar_target(survey_py_files, survey_python_files(), format = "file"),
  tar_target(pixi_lock, "pixi.lock", format = "file"),
  tar_target(
    survey_py_env,
    survey_python_env(survey_py_files, pixi_lock),
    format = "qs"
  ),
  tar_target(ukb_notch, get_ukb_notch(ukb_source, survey_py_env)),
  tar_target(
    freq_limits,
    prep_tbl_freq_limits(
      hcpa_notch = notch_hcpa,
      hcpd_notch = notch_hcpd,
      hcpya_notch = notch_hcpya,
      spacetop_notch = notch_spacetop,
      ukb_notch = ukb_notch
    )
  ),
  tar_target(fig_hcpa_spectrum, plot_spectrum(hcpa_spectrum), format = "qs"),
  tar_target(fig_hcpd_spectrum, plot_spectrum(hcpd_spectrum), format = "qs"),
  tar_target(fig_hcpya_spectrum, plot_spectrum(hcpya_spectrum), format = "qs"),
  tar_target(fig_ukb_spectrum, plot_spectrum(ukb_spectrum), format = "qs"),
  tar_target(
    fig_spacetop_spectrum,
    plot_spectrum(spacetop_spectrum),
    format = "qs"
  ),
  tar_target(
    fig_abcd_spectrum_00,
    plot_spectrum(dplyr::filter(abcd_spectrum, ses == "Baseline")),
    format = "qs",
    deployment = "worker",
    retrieval = "worker",
    resources = worker_resources("large")
  ),
  tar_target(
    fig_abcd_spectrum_02,
    plot_spectrum(dplyr::filter(abcd_spectrum, ses == "Year2")),
    format = "qs",
    deployment = "worker",
    retrieval = "worker",
    resources = worker_resources("large")
  ),
  tar_target(
    fig_abcd_spectrum_04,
    plot_spectrum(dplyr::filter(abcd_spectrum, ses == "Year4")),
    format = "qs",
    deployment = "worker",
    retrieval = "worker",
    resources = worker_resources("large")
  ),
  tar_target(
    fig_abcd_spectrum_06,
    plot_spectrum(dplyr::filter(abcd_spectrum, ses == "Year6")),
    format = "qs",
    deployment = "worker",
    retrieval = "worker",
    resources = worker_resources("large")
  ),
  tar_target(
    icc,
    get_icc(by_run),
    deployment = "worker",
    retrieval = "worker",
    resources = worker_resources("large")
  ),
  tar_target(rank_icc_fd, get_rank_icc(by_run)),
  tar_target(
    compare_datasets_fit,
    get_compare_datasets_fit(
      by_run,
      demographics,
      file_named(abcc_phenotype, "mh_t_bpm.parquet")
    ),
    format = "qs"
  ),
  tar_target(rest_fit, get_rest_fit(by_run, demographics), format = "qs"),
  tar_target(
    abcc_vs_abcd,
    get_abcc_vs_abcd(abcd, file_named(abcc_phenotype, "mr_y_qc__mot.parquet"))
  ),
  tar_target(fig_abcc_abcd, plot_abcc_abcd(abcc_vs_abcd), format = "qs"),
  tar_target(abcc_vs_abcd_summary, summarise_abcc_vs_abcd(abcc_vs_abcd)),
  # index.qmd reads its targets itself. retrieval = "none" keeps the main
  # process from loading a second copy of them (about 16 GB).
  tarchetypes::tar_quarto(report, quiet = FALSE, retrieval = "none")
)
