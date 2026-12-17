# JHPCE ingest project. Reads the motion and event files of HCPA, HCPD, HCPYA,
# SpaceTop and ABCC where they are stored on JHPCE, and writes the files that
# the manuscript project (_targets.R) reads to data/derived/. Run it on JHPCE
# with `sbatch jhpce/run.sbatch` from the repository root; see
# jhpce/README.md.
#
# Each dataset's runs are processed in batches, one SLURM worker job per
# batch:
#   manifest -> batches -> raw -> peaks -> notch (cutoffs, all batches)
#                              -> notched -> motion (data/derived/<ds>.parquet)
#                              -> spectrum (data/derived/<ds>_spectrum.parquet)
# ABCC's motion files come from XCP-D with framewise displacement and the
# filtered parameters already computed, so ABCC skips the notch steps.
#
# The tables of participant information that the manuscript project reads
# (demographics, phenotypes, quality control) are copied to data/derived/ as
# they are, SpaceTop's is downloaded from OpenNeuro, and the HCP Lifespan
# session reports are reduced to the order of the runs
# (jhpce/R/participants.R).

library(targets)
library(tarchetypes)

# The loop leaves `file` behind as a global, set to the last file, which
# targets counts as a dependency of read_hcpya_sessions() (whose code names a
# column file). A file here that sorts after python.R would change it and
# rerun hcpya_sessions, so new files need names that sort before python.R.
for (file in list.files("jhpce/R", pattern = "\\.R$", full.names = TRUE)) {
  source(file)
}

tar_option_set(
  format = "qs",
  trust_timestamps = TRUE,
  memory = "transient",
  garbage_collection = TRUE,
  controller = survey_controller()
)

# Datasets read into batches of runs. tr and fill_null follow the scripts
# that made the legacy files (data/motion/gather.py, gather_spectrum.py,
# gather_abcc_spectrum.py): fill_null "before" replaces missing values with 0
# before the peaks, filter and spectra, "after" in their results.
read_values <- tibble::tibble(
  dataset = c("hcpa", "hcpd", "hcpya", "spacetop", "abcc"),
  reader = c("hcp", "hcp", "hcp", "fmriprep", "xcpd"),
  index = list(
    quote(INDEX$hcp),
    quote(INDEX$hcp),
    quote(INDEX$hcp),
    quote(INDEX$bids),
    quote(INDEX$bids)
  ),
  tr = c(TR$hcpa, TR$hcpd, TR$hcpya, TR$spacetop, TR$abcc),
  fill_null = c("none", "before", "before", "after", "none"),
  batch_size = c(250L, 250L, 250L, 100L, 1000L),
  manifest = rlang::syms(paste0("manifest_", dataset))
)

# Datasets whose motion parameters are notch filtered here. The peak is
# searched in the translation along the phase encoding direction.
notch_values <- read_values |>
  dplyr::filter(dataset != "abcc") |>
  dplyr::mutate(
    peak_col = dplyr::if_else(dataset == "hcpya", "trans_x", "trans_y"),
    raw = rlang::syms(paste0("raw_", dataset))
  )

# Event files, read in batches of files.
event_values <- tibble::tibble(
  dataset = c("hcpa", "hcpd", "hcpya", "abcc"),
  reader = c("hcp", "hcp", "hcp", "abcc"),
  out = c("hcpa_evs", "hcpd_evs", "hcpya_evs", "abcc_events"),
  batch_size = c(2000L, 2000L, 2000L, 2000L),
  manifest = rlang::syms(paste0("events_manifest_", dataset))
)

list(
  # Python: the package's files and the environment's versions.
  tar_target(py_files, python_files(), format = "file", deployment = "main"),
  tar_target(pixi_lock, "pixi.lock", format = "file", deployment = "main"),
  tar_target(py_env, python_env(py_files, pixi_lock), deployment = "main"),

  # File lists.
  tar_target(
    nda_hcpa,
    nda_package_list(ROOTS$hcpa),
    format = "file",
    deployment = "main"
  ),
  tar_target(nda_results_hcpa, read_nda_results(nda_hcpa), deployment = "main"),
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
  tar_target(nda_results_hcpd, read_nda_results(nda_hcpd), deployment = "main"),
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
    {
      out <- derived_file("hcpya_scans")
      write_parquet_atomic(
        hcpya_scan_order(
          file.path(ROOTS$hcpya, "sourcedata", "sessionSummaryCSV_1200Release")
        ),
        out
      )
      out
    },
    format = "file",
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
    cue = tar_cue(mode = "always"),
    deployment = "main"
  ),
  tar_target(
    spacetop_confounds,
    git_ls_files(ROOTS$spacetop, SPACETOP_CONFOUNDS, spacetop_head),
    deployment = "main"
  ),
  tar_target(
    manifest_spacetop,
    spacetop_motion(spacetop_confounds, ROOTS$spacetop),
    deployment = "main"
  ),
  tar_target(abcc_subject_list, abcc_subjects(ROOTS$abcc), deployment = "main"),
  tar_target(
    abcc_subject_chunks,
    chunk(abcc_subject_list, 100),
    iteration = "list",
    deployment = "main"
  ),
  tar_target(
    abcc_files,
    list_abcc_runs(ROOTS$abcc, abcc_subject_chunks),
    pattern = map(abcc_subject_chunks)
  ),
  tar_target(
    manifest_abcc,
    abcc_motion(abcc_files, ROOTS$abcc),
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
      assign_batches(manifest, batch_size),
      iteration = "group",
      deployment = "main"
    ),
    tar_target(
      raw,
      read_batch(batches, dataset, reader, py_env),
      pattern = map(batches),
      format = "file"
    ),
    tar_target(
      spectrum_part,
      spectrum_batch(raw, dataset, index, tr, fill_null, py_env),
      pattern = map(raw),
      format = "file"
    ),
    tar_target(
      spectrum,
      combine_parts(
        spectrum_part,
        derived_file(paste0(dataset, "_spectrum")),
        py_env
      ),
      format = "file",
      deployment = "main"
    )
  ),

  # Notch filter and framewise displacement.
  tar_map(
    values = notch_values,
    names = "dataset",
    tar_target(
      peaks,
      peaks_batch(raw, dataset, index, peak_col, tr, fill_null, py_env),
      pattern = map(raw),
      format = "file"
    ),
    tar_target(
      notch,
      notch_file(peaks, dataset, peak_col, tr, py_env),
      format = "file",
      deployment = "main"
    ),
    tar_target(
      notched,
      notch_batch(raw, notch, dataset, index, tr, fill_null, py_env),
      pattern = map(raw),
      format = "file"
    ),
    tar_target(
      motion,
      combine_parts(notched, derived_file(dataset), py_env),
      format = "file",
      deployment = "main"
    ),
    tar_target(
      runs,
      runs_file(manifest, motion, dataset, index, py_env),
      format = "file",
      deployment = "main"
    )
  ),
  tar_target(
    motion_abcc,
    combine_parts(raw_abcc, derived_file("abcc"), py_env),
    format = "file",
    deployment = "main"
  ),
  tar_target(
    runs_abcc,
    runs_file(manifest_abcc, motion_abcc, "abcc", INDEX$bids, py_env),
    format = "file",
    deployment = "main"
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
      events_batch(events_batches, dataset, reader),
      pattern = map(events_batches),
      format = "file"
    ),
    tar_target(
      events,
      combine_parts(events_part, derived_file(out), py_env),
      format = "file",
      deployment = "main"
    )
  ),

  # Tables (jhpce/R/participants.R): participant information, copied as it
  # is (SpaceTop's downloaded), and the order of the HCP Lifespan runs.
  tar_target(
    abcc_phenotype_sources,
    abcc_phenotype_files(ROOTS$abcc),
    format = "file",
    deployment = "main"
  ),
  tar_target(
    abcc_phenotype,
    copy_abcc_phenotype(
      abcc_phenotype_sources,
      file.path(DERIVED, "abcc_phenotype")
    ),
    format = "file",
    deployment = "main"
  ),
  tar_target(
    table_sources,
    unname(TABLE_FILES),
    format = "file",
    deployment = "main"
  ),
  tar_target(
    tables,
    copy_files(table_sources, file.path(DERIVED, names(TABLE_FILES))),
    format = "file",
    deployment = "main"
  ),
  # Needs internet access. If the download fails, the rest of the pipeline
  # carries on, and the next run tries again.
  tar_target(
    spacetop_participants,
    download_file(
      SPACETOP_PARTICIPANTS_URL,
      file.path(DERIVED, "spacetop_participants.tsv")
    ),
    format = "file",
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
      derived_file("hcpa_scans")
    ),
    format = "file",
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
      derived_file("hcpd_scans")
    ),
    format = "file",
    deployment = "main"
  )
)
