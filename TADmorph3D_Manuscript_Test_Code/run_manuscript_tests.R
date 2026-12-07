# Run from the extracted package root.
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1L] else ""
if (mode %in% c("simulation", "quick")) {
  if (length(args) != 2L) {
    stop("Usage: Rscript run_manuscript_tests.R simulation|quick PATH_TO_PIPELINE")
  }
  root <- normalizePath(".", winslash = "/")
  code <- file.path(root, "insulation_vs_TADCompare")
  pipeline <- normalizePath(args[2L], winslash = "/", mustWork = TRUE)
  expected_md5 <- "a8d909fa621f6fb0b12be2a497055020"
  if (!identical(unname(tools::md5sum(pipeline)), expected_md5)) {
    stop("Use the manuscript snapshot listed in README.md. Expected MD5: ", expected_md5)
  }
  env <- new.env(parent = globalenv())
  for (script in c("benchmark_insulation_vs_TADCompare.R", "scan_PR_TADCompare_call_types.R",
                   "diagnose_TADCompare_gap.R", "build_table_1.R")) {
    sys.source(file.path(code, script), env)
  }
  main <- function() {
    staged <- tempfile("tadmorph3d_scripts_")
    dir.create(staged)
    on.exit(unlink(staged, recursive = TRUE), add = TRUE)
    stopifnot(all(file.copy(list.files(code, full.names = TRUE), staged, recursive = TRUE)),
              file.copy(pipeline, file.path(staged, "pipeline.r")))
    if (mode == "quick") {
      benchmark <- env$run_insulation_tadcompare(
        root, code_dir = staged, public_pairs = list(c(1L, 2L)),
        public_noise = 0.1, synthetic_replicates = 1L, make_plots = FALSE)
      message("Quick benchmark: ", benchmark)
      return(invisible(NULL))
    }
    benchmark <- env$run_insulation_tadcompare(root, code_dir = staged)
    audit <- env$run_tadcompare_type_audit(root, code_dir = staged)
    candidate <- env$run_tadcompare_gap_diagnostic(root, code_dir = staged)
    env$build_table_1(candidate, audit, file.path(candidate, "Table_1.tsv"))
    message("Simulation and strict recovery: ", benchmark,
            "\nPR and call-type audit: ", audit, "\nCandidate diagnostics and Table 1: ", candidate)
  }
  main()
} else if (mode == "gse179542") {
  if (length(args) != 2L) stop("Usage: Rscript run_manuscript_tests.R gse179542 DATA_DIR")
  data_dir <- normalizePath(args[2L], winslash = "/", mustWork = TRUE)
  env <- new.env(parent = globalenv())
  sys.source(file.path("gse179542", "run_GSE179542_real_validation.R"), env)
  sys.source(file.path("gse179542", "plot_GSE179542_aligned_scales.R"), env)
  run_dir <- env$run_GSE179542_validation(data_dir)
  figure_dir <- env$plot_GSE179542_aligned_scales(
    root = data_dir, run_dir = run_dir, event_id = "8_EV00015", boundary_bp = 109900000)
  message("GSE179542 comparison: ", run_dir, "\nFigure 4: ", figure_dir)
} else {
  stop("Choose simulation, quick or gse179542. See README.md.")
}
