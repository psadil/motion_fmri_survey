library(targets)
library(tarchetypes)
library(crew)

# TODO: convert figures to tikz

source("R/cluster.R")
source("R/models.R")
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

# Targets run in the main R process unless they set deployment = "worker":
# the MAC chain, the prediction models, ABCD's spectra, and icc, which run on
# SLURM workers on JHPCE and on local workers elsewhere (R/cluster.R).
targets::tar_option_set(
  trust_timestamps = TRUE,
  format = "parquet",
  controller = manuscript_controller(),
  deployment = "main"
)


list(
  tar_target(
    ukb_source,
    "data/motion/derivatives/ukb.parquet",
    format = "file"
  ),
  tar_target(ukb_eprime, "data/25748_2_0.txt", format = "file"),
  tar_target(ukb_responses, get_ukb_responses(ukb_eprime)),
  tar_target(
    hcpya_evs_src,
    "data/derived/hcpya_evs.parquet",
    format = "file"
  ),
  tar_target(hcpya_events, get_hcpya_events(hcpya_evs_src, hcpya)),
  tar_target(ukb_beh, "data/ukb677207_bulk.parquet", format = "file"),
  tar_target(ukb_events, get_ukb_design()),
  tar_target(
    ukb_exclusion,
    get_ukb_exclusion(bulk = ukb_beh),
    deployment = "main"
  ),
  tar_target(ukb, get_ukb(src = ukb_source, exclusion = ukb_exclusion)),
  tar_target(
    spacetop_source,
    "data/derived/spacetop.parquet",
    format = "file"
  ),
  tar_target(spacetop, get_spacetop(spacetop_source), deployment = "main"),
  tar_target(hcpya_scans_src, "data/derived/hcpya_scans.parquet", format = "file"),
  tar_target(
    hcpya_source,
    "data/derived/hcpya.parquet",
    format = "file"
  ),
  tar_target(
    hcpya_exclusion,
    get_hcpya_exclusion_by_other(hcpya_unrestricted),
    deployment = "main"
  ),
  # The participants and runs that HCP lists as unusable (known issues page).
  tar_target(hcpya_known_issues, get_hcpya_known_issues()),
  tar_target(
    hcpya,
    get_hcp(
      hcpya_source,
      hcpya_exclusion,
      scans = hcpya_scans_src,
      known_issues = hcpya_known_issues
    ),
    deployment = "main"
  ),
  tar_target(
    hcpa_source,
    "data/derived/hcpa.parquet",
    format = "file"
  ),
  # Each HCPA and HCPD run's order among the participant's runs of the task,
  # from the session reports (jhpce/R/participants.R).
  tar_target(
    hcpa_scans_src,
    "data/derived/hcpa_scans.parquet",
    format = "file"
  ),
  tar_target(
    hcpa,
    get_hcp(hcpa_source, hcpa_exclusion, scans = hcpa_scans_src),
    deployment = "main"
  ),
  tar_target(
    hcpd_source,
    "data/derived/hcpd.parquet",
    format = "file"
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
  tar_target(
    hcpd_scans_src,
    "data/derived/hcpd_scans.parquet",
    format = "file"
  ),
  tar_target(
    hcpd,
    get_hcp(hcpd_source, hcpd_exclusion, scans = hcpd_scans_src)
  ),
  # The ABCC runs that the jhpce project read, as their XCP-D motion files
  # (src) relative to the ABCC folder.
  tar_target(abcd_runs_src, "data/derived/abcc_runs.parquet", format = "file"),
  tar_target(abcd_source, read_abcc_sources(abcd_runs_src), format = "qs"),
  tar_target(abcd_motion_src, "data/derived/abcc.parquet", format = "file"),
  # The ABCC phenotype tables that the manuscript reads, which the jhpce
  # project copies from ABCC's rawdata/phenotype.
  tar_target(
    abcd_phenotypes,
    "data/derived/abcc_phenotype",
    format = "file"
  ),
  tar_target(
    abcd_exclusion,
    get_abcd_exclusion_demographics(abcd_source, abcd_demographics)
  ),
  tar_target(
    abcd_events_src,
    "data/derived/abcc_events.parquet",
    format = "file"
  ),
  tar_target(abcd_events, get_abcd_events(abcd_events_src)),
  tar_target(
    abcd,
    get_abcd(abcd_motion_src, abcd_source, abcd_exclusion, abcd_phenotypes)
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
  # HCPYA's open-access and restricted tables (ConnectomeDB downloads), which
  # the jhpce project copies.
  tar_target(
    hcpya_unrestricted,
    "data/derived/hcpya_unrestricted.csv",
    format = "file"
  ),
  tar_target(
    hcpya_restricted,
    "data/derived/hcpya_restricted.csv",
    format = "file"
  ),
  tar_target(
    hcpya_demographics,
    get_hcpya_demographics(hcpya_unrestricted, hcpya_restricted, hcpya)
  ),
  # SpaceTop's participants table, which the jhpce project downloads from
  # OpenNeuro (ds005256, version 1.1.0).
  tar_target(
    spacetop_demographics_src,
    "data/derived/spacetop_participants.tsv",
    format = "file"
  ),
  tar_target(
    spacetop_demographics,
    get_spacetop_demographics(spacetop_demographics_src)
  ),
  # NDA's demographics and vitals tables of HCPD and HCPA, which the jhpce
  # project copies.
  tar_target(
    hcpd_ndar_subject,
    "data/derived/hcpd_ndar_subject01.txt",
    format = "file"
  ),
  tar_target(hcpd_vitals, "data/derived/hcpd_vitals01.txt", format = "file"),
  tar_target(
    hcpd_demographics,
    get_hcpd_demographics(hcpd, hcpd_ndar_subject, hcpd_vitals)
  ),
  tar_target(
    hcpa_ndar_subject,
    "data/derived/hcpa_ndar_subject01.txt",
    format = "file"
  ),
  tar_target(hcpa_vitals, "data/derived/hcpa_vitals01.txt", format = "file"),
  tar_target(
    hcpa_demographics,
    get_hcpa_demographics(hcpa, hcpa_ndar_subject, hcpa_vitals)
  ),
  tar_target(
    abcd_demographics,
    get_abcd_demographics(abcd_source, abcd_phenotypes)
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
    hcpa_spectrum_src,
    "data/derived/hcpa_spectrum.parquet",
    format = "file"
  ),
  tar_target(
    hcpa_spectrum,
    get_hcpa_spectrum(src = hcpa_spectrum_src, hcpa = hcpa, by_run = by_run)
  ),
  tar_target(
    hcpd_spectrum_src,
    "data/derived/hcpd_spectrum.parquet",
    format = "file"
  ),
  tar_target(
    hcpd_spectrum,
    get_hcpd_spectrum(hcpd_spectrum_src, hcpd, by_run = by_run)
  ),
  tar_target(
    hcpya_spectrum_src,
    "data/derived/hcpya_spectrum.parquet",
    format = "file"
  ),
  tar_target(
    hcpya_spectrum,
    get_hcpya_spectrum(src = hcpya_spectrum_src, hcpya = hcpya, by_run = by_run)
  ),
  tar_target(
    abcd_spectrum_src,
    "data/derived/abcc_spectrum.parquet",
    format = "file"
  ),
  # About 50 GB at its peak (132 million rows of ABCC spectra), so it and the
  # figures that read it run on the large worker (R/cluster.R).
  tar_target(
    abcd_spectrum,
    get_abcd_spectrum(src = abcd_spectrum_src, by_run = by_run),
    deployment = "worker",
    retrieval = "worker",
    resources = worker_resources("large")
  ),
  tar_target(
    spacetop_spectrum_src,
    "data/derived/spacetop_spectrum.parquet",
    format = "file"
  ),
  tar_target(
    spacetop_spectrum,
    get_spacetop_spectrum(
      src = spacetop_spectrum_src,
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
  # MRIQC's scan count, and the share of its scans with a TR of at least 1.5 s.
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
  tar_target(hcpd_evs_src, "data/derived/hcpd_evs.parquet", format = "file"),
  tar_target(hcpd_event_times, get_hcpad_event_times(hcpd_evs_src)),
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
  tar_target(hcpa_evs_src, "data/derived/hcpa_evs.parquet", format = "file"),
  tar_target(hcpa_event_times, get_hcpad_event_times(hcpa_evs_src)),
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
  tar_target(key_measures, get_key_measures(), format = "qs"),
  tar_target(
    model_pool,
    get_model_pool(by_run, hcpya_unrestricted, hcpya_restricted, key_measures)
  ),
  # The HCPYA prediction models (R/models.R, tools/): connectivity, the
  # fractional ridge fits, and the permutation test, on workers.
  tar_target(
    model_pool_table,
    make_model_pool_table(model_pool, key_measures, hcpya_restricted)
  ),
  tar_target(fc_py, "tools/make_hcp_fc.py", format = "file"),
  tar_target(lrr_py, "tools/lrr.py", format = "file"),
  tar_target(permute_py, "tools/permute_lrr.py", format = "file"),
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
  # Each participant's connectivity at 2 to 58 min of data, written to data/fc
  # from HCPYA's HCP1200 folder on JHPCE (only these targets read it).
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
  # Both groups' fits at every scan length, training-set size, and split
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
  # Test-set predictions, kept at 58 min only
  tar_target(lrr_predictions, bind_lrr(lrr, "predictions")),
  tar_target(perm_tasks, seq_len(PERMUTATIONS$n_tasks) - 1L, format = "qs"),
  # Permutation test of the motion groups' accuracy (tools/permute_lrr.py)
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
  tar_target(performance_fits, fit_performance_curves(performance), format = "qs"),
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
  # Each group's accuracy against excluding as many participants at random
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
  # Models adjusted for motion, at 600 training participants and 58 min only:
  # mean FD regressed from the phenotypes ("fd") or FD's slope removed from the
  # connectivity features ("fdconn"), in the fits (tools/lrr.py) and the
  # permutations (tools/permute_lrr.py). Each target below gets the suffix _fd
  # or _fdconn.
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
  # On workers. mac_prep's branches get their slices of qc_fd_ukb from the
  # main process (retrieval "auto"), so that each does not read all of it.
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
      spacetop_source = spacetop_source,
      abcd_source = abcd_source,
      hcpya_source = hcpya_source,
      hcpa_source = hcpa_source,
      hcpd_source = hcpd_source
    )
  ),
  # HCPYA participants excluded for the QC_Issue codes and for the known
  # issues, and the runs dropped for the known issues (Methods, Exclusions).
  tar_target(
    hcpya_exclusion_counts,
    count_hcpya_exclusions(
      hcpya_source,
      hcpya_exclusion,
      hcpya_known_issues,
      by_run
    )
  ),
  # The notch filter's band as applied, for the filter table (tbl-filters):
  # the jhpce project's for HCPA, HCPD, HCPYA and SpaceTop, UKB's from its
  # legacy file (R/ukb.R), and ABCD's from the ABCD Community Collection
  # (R/abcd.R).
  tar_target(
    hcpa_notch_src,
    "data/derived/hcpa_notch.parquet",
    format = "file"
  ),
  tar_target(
    hcpd_notch_src,
    "data/derived/hcpd_notch.parquet",
    format = "file"
  ),
  tar_target(
    hcpya_notch_src,
    "data/derived/hcpya_notch.parquet",
    format = "file"
  ),
  tar_target(
    spacetop_notch_src,
    "data/derived/spacetop_notch.parquet",
    format = "file"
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
      hcpa_notch = hcpa_notch_src,
      hcpd_notch = hcpd_notch_src,
      hcpya_notch = hcpya_notch_src,
      spacetop_notch = spacetop_notch_src,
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
  # psych::ICC's ANOVA on thousands of ABCD participants: 15 min or more,
  # which would hold up the main process, so it runs on the large worker
  # alongside abcd_spectrum (which needs by_run too).
  tar_target(
    icc,
    get_icc(by_run),
    deployment = "worker",
    retrieval = "worker",
    resources = worker_resources("large")
  ),
  tar_target(
    bpm_src,
    "data/derived/abcc_phenotype/mh_t_bpm.parquet",
    format = "file"
  ),
  tar_target(
    compare_datasets_fit,
    get_compare_datasets_fit(by_run, demographics, bpm_src),
    format = "qs"
  ),
  tar_target(rest_fit, get_rest_fit(by_run, demographics), format = "qs"),
  tar_target(
    mr_y_qc__mot,
    "data/derived/abcc_phenotype/mr_y_qc__mot.parquet",
    format = "file"
  ),
  tar_target(abcc_vs_abcd, get_abcc_vs_abcd(abcd, mr_y_qc__mot)),
  tar_target(fig_abcc_abcd, plot_abcc_abcd(abcc_vs_abcd), format = "qs"),
  tar_target(
    abcc_vs_abcd_summary,
    summarise_abcc_vs_abcd(abcc_vs_abcd, by_run)
  ),
  tarchetypes::tar_quarto(report, quiet = FALSE)
)
