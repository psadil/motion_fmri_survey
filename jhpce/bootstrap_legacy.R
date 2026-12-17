# Fill data/derived/ from the files that the manuscript project read before
# the jhpce project existed, so that it runs (and reproduces its earlier
# results) until the jhpce project's outputs replace them. From the
# repository root:
#
#   pixi run Rscript jhpce/bootstrap_legacy.R
#
# Most files are links to the legacy files. Two are made here, with the jhpce
# project's code: hcpya_evs from the local copy of the HCPYA EV files
# (data/hcp_evs), and abcc + abcc_runs from the local copy of the ABCC XCP-D
# motion files (several minutes). Existing files in data/derived/ are kept,
# so that this never overwrites the jhpce project's outputs.

for (file in c("config.R", "manifests.R", "python.R", "events.R")) {
  source(file.path("jhpce", "R", file))
}

derived <- "data/derived"
dir.create(derived, recursive = TRUE, showWarnings = FALSE)

exists_already <- function(name) {
  path <- file.path(derived, name)
  if (file.exists(path)) {
    message("keeping ", path)
  }
  file.exists(path)
}

# Links, relative to data/derived/.
links <- c(
  hcpa.parquet = "../motion/derivatives/hcpa.parquet",
  hcpd.parquet = "../motion/derivatives/hcpd.parquet",
  hcpya.parquet = "../motion/derivatives/hcpya.parquet",
  spacetop.parquet = "../motion/derivatives/spacetop.parquet",
  hcpa_spectrum.parquet = "../motion/derivatives/hcpa_spectrum.parquet",
  hcpd_spectrum.parquet = "../motion/derivatives/hcpd_spectrum.parquet",
  hcpya_spectrum.parquet = "../motion/derivatives/hcpya_spectrum.parquet",
  abcc_spectrum.parquet = "../motion/derivatives/abcc_spectrum.parquet",
  spacetop_spectrum.parquet = "../motion/derivatives/spacetop_spectrum2.parquet",
  hcpa_evs.parquet = "../events/derivatives/HCPAgingRec.parquet",
  hcpd_evs.parquet = "../events/derivatives/HCPDevelopmentRec.parquet",
  # ABCD's (not ABCC's) events, from which abcd_events.tsv was made.
  abcc_events.parquet = "../events/derivatives/abcd.parquet"
)
for (name in names(links)) {
  if (exists_already(name)) {
    next
  }
  if (!file.exists(file.path(derived, links[[name]]))) {
    stop("Missing legacy file ", file.path(derived, links[[name]]))
  }
  file.symlink(links[[name]], file.path(derived, name))
  message("linked ", file.path(derived, name), " -> ", links[[name]])
}

# HCPYA EVs. The local copies carry a line number before the three columns.
if (!exists_already("hcpya_evs.parquet")) {
  files <- fs::dir_ls("data/hcp_evs", recurse = TRUE, glob = "*EVs/*.txt")
  files <- files[!stringr::str_detect(basename(files), "^Sync\\.txt$")]
  files <- files[fs::file_size(files) > 0]
  m <- stringr::str_match(
    files,
    "/(\\d{6})/MNINonLinear/Results/tfMRI_([A-Za-z]+)_(LR|RL)/EVs/([^/]+)\\.txt$"
  )
  # In chunks, and not lazily: readr otherwise keeps every file open.
  evs <- split(files, (seq_along(files) - 1L) %/% 1000L) |>
    purrr::map(function(chunk) {
      readr::read_tsv(
        chunk,
        col_names = c("event", "onset", "duration", "amplitude"),
        col_select = c("onset", "duration"),
        col_types = "iddd",
        id = "path",
        lazy = FALSE,
        progress = FALSE
      )
    }) |>
    dplyr::bind_rows()
  i <- match(evs$path, files)
  evs <- tibble::tibble(
    onset = evs$onset,
    duration = evs$duration,
    sub = m[i, 2],
    task = m[i, 3],
    dir = m[i, 4],
    trial_type = m[i, 5]
  )
  write_parquet_atomic(evs, file.path(derived, "hcpya_evs.parquet"))
  message("wrote ", file.path(derived, "hcpya_evs.parquet"), ": ", nrow(evs), " rows")
}

# HCPYA scan order, from the repository's former copy of the session
# summaries (the jhpce project reads them on JHPCE).
if (!exists_already("hcpya_scans.parquet")) {
  csvs <- Sys.getenv("SURVEY_HCPYA_SESSIONS", "data/sessionSummaryCSV_1200Release")
  write_parquet_atomic(hcpya_scan_order(csvs), file.path(derived, "hcpya_scans.parquet"))
  message("wrote ", file.path(derived, "hcpya_scans.parquet"))
}

# ABCC motion, read by the same Python as on JHPCE.
if (!exists_already("abcc.parquet")) {
  root <- "data/abcc-4-0-0"
  files <- fs::dir_ls(
    file.path(root, ABCC_XCPD),
    recurse = TRUE,
    glob = "*_run-*_motion.tsv"
  )
  manifest <- abcc_motion(as.character(files), root)
  batches <- split(manifest, (seq_len(nrow(manifest)) - 1L) %/% 2000L)
  work <- file.path(tempdir(), "abcc")
  parts <- vapply(
    seq_along(batches),
    function(i) {
      out <- file.path(work, sprintf("%05d.parquet", i))
      ingest()$motion$read_runs("xcpd", as_manifest(batches[[i]]), out)
      out
    },
    character(1)
  )
  ingest()$io$combine(as_paths(parts), file.path(derived, "abcc.parquet"))
  ingest()$io$runs_table(
    as_manifest(manifest),
    file.path(derived, "abcc.parquet"),
    file.path(derived, "abcc_runs.parquet"),
    INDEX$bids
  )
  unlink(work, recursive = TRUE)
  message("wrote ", file.path(derived, "abcc.parquet"), " from ", nrow(manifest), " runs")
}
