# Run with the candidate diagnostic and call-type audit output directories.
build_table_1 <- function(candidate_dir, audit_dir, output) {
  read_pooled <- function(dir, file) {
    x <- utils::read.delim(file.path(dir, file))
    x[x$condition == "all_noise_levels", , drop = FALSE]
  }
  native <- read_pooled(candidate_dir, "03_default_comparison.tsv")
  audit <- read_pooled(audit_dir, "05_default_threshold_check.tsv")
  full <- rbind(native[c("method", "tp", "fp", "fn")],
                audit[audit$method == "TADCompare (excluding Strength Change)",
                      c("method", "tp", "fp", "fn")])
  wanted <- c("TADmorph3D insulation", "TADCompare native",
              "TADCompare (excluding Strength Change)",
              "TADCompare native filtered to SpectralTAD ends",
              "TADCompare with pre_tads")
  rows <- match(wanted, full$method)
  stopifnot(!anyNA(rows), !anyDuplicated(full$method),
            length(unique(full$tp[rows] + full$fn[rows])) == 1L)
  x <- full[rows, ]
  result <- data.frame(
    Method = c("TADmorph3D (insulation)", "TADCompare (native)",
               "TADCompare excluding Strength Change",
               "TADCompare restricted after calling", "TADCompare with pre_tads"),
    TP = x$tp, FP = x$fp,
    Precision = sprintf("%.1f%%", 100 * x$tp / (x$tp + x$fp)),
    Recall = sprintf("%.1f%%", 100 * x$tp / (x$tp + x$fn)),
    F1 = sprintf("%.1f%%", 200 * x$tp / (2 * x$tp + x$fp + x$fn))
  )
  utils::write.table(result, output, sep = "\t", row.names = FALSE, quote = FALSE)
  invisible(result)
}
