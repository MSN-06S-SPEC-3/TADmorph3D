# TGIF follow-up for the native TADCompare vs TADmorph3D benchmark.
# Requires the existing insulation_vs_TADCompare benchmark directory.
# Source this file, then call run_tadcompare_gap_diagnostic().

.tg_num <- function(x) suppressWarnings(as.numeric(as.character(x)))

.tg_dists <- function(x, ref, resolution) {
  if (!length(ref)) return(rep(NA_real_, length(x)))
  r <- sort(unique(ref))
  i <- findInterval(x, r)
  pmin(abs(x - c(-Inf, r)[i + 1L]), abs(x - c(r, Inf)[i + 1L])) / resolution
}

.tg_native_result <- function(result, grid) {
  f <- as.data.frame(result$TAD_Frame)
  s <- as.data.frame(result$Boundary_Scores)
  if (!all(c("Boundary", "Differential", "Type") %in% names(f)) ||
      !all(c("Boundary", "Gap_Score") %in% names(s))) {
    stop("Unexpected TADCompare output schema.")
  }
  s$position_bp <- .tg_num(s$Boundary)
  s$gap_score <- .tg_num(s$Gap_Score)
  s <- s[is.finite(s$gap_score), , drop = FALSE]
  if (!nrow(s) || any(!s$position_bp %in% grid)) {
    stop("Unexpected coordinates in the finite TADCompare score table.")
  }
  p <- .tg_num(f$Boundary)
  flagged <- tolower(trimws(as.character(f$Differential))) %in% c("differential", "shifted") |
    tolower(trimws(as.character(f$Type))) %in% "shifted"
  valid <- p %in% intersect(s$position_bp, grid[-1L])
  rows <- which(flagged & valid)
  pos <- sort(unique(p[rows]))
  labels <- trimws(as.character(f$Type[rows]))
  labels[is.na(labels) | !nzchar(labels)] <- "Other / unavailable"
  types <- split(labels, match(p[rows], pos))
  label <- vapply(as.character(seq_along(pos)), function(key) {
    t <- unique(types[[key]])
    if (length(t) == 1L) t else "Multiple types"
  }, character(1), USE.NAMES = FALSE)
  calls <- data.frame(position_bp = pos, call_type = label, stringsAsFactors = FALSE)
  list(calls = calls, scores = s, frame_positions = sort(unique(p[valid])))
}

run_tadcompare_gap_diagnostic <- function(
    root = "D:/TADmorphconstruct",
    code_dir = file.path(root, "insulation_vs_TADCompare"),
    public_pairs = combn(1:4, 2, simplify = FALSE),
    public_noise = c(0.1, 0.2, 0.3, 0.4),
    tadcompare_z = c(0, 0.5, 1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10, 14, 20, 30, 45, 70, 100, 200, 500),
    seed = 2026L
) {
  packages <- c("TADCompare", "SpectralTAD")
  available <- vapply(packages, requireNamespace, logical(1), quietly = TRUE)
  if (!all(available)) stop("Install missing packages: ", paste(packages[!available], collapse = ", "))
  if (!"pre_tads" %in% names(formals(TADCompare::TADCompare))) {
    stop("This TADCompare version does not expose pre_tads.")
  }
  noise_grid <- c(0.1, 0.2, 0.3, 0.4)
  ok_pair <- function(p) length(p) == 2L && all(p %in% 1:4) && p[1L] < p[2L]
  if (!length(public_noise) || !all(public_noise %in% noise_grid) ||
      !length(public_pairs) || !all(vapply(public_pairs, ok_pair, logical(1))) ||
      anyDuplicated(vapply(public_pairs, paste, "", collapse = "_"))) {
    stop("Use distinct increasing pairs of TGIF tasks 1-4 and published noise levels.")
  }
  if (!is.numeric(tadcompare_z) || !length(tadcompare_z) || any(!is.finite(tadcompare_z) | tadcompare_z < 0)) {
    stop("Provide finite nonnegative z thresholds.")
  }
  if (length(seed) != 1L || !is.finite(seed) || seed <= 0 || seed %% 1 != 0 || seed >= 1e6) {
    stop("Provide a positive integer seed below 1,000,000.")
  }
  z_values <- sort(unique(c(tadcompare_z, 2)))
  previous_seed <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  } else NULL
  on.exit({
    if (is.null(previous_seed)) {
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    } else assign(".Random.seed", previous_seed, envir = .GlobalEnv)
  }, add = TRUE)

  pipeline_file <- file.path(code_dir, "pipeline.r")
  bench_file <- file.path(code_dir, "benchmark_insulation_vs_TADCompare.R")
  if (!all(file.exists(c(pipeline_file, bench_file)))) stop("Extract the earlier benchmark bundle into: ", code_dir)
  pipeline <- new.env(parent = globalenv())
  bench <- new.env(parent = globalenv())
  sys.source(pipeline_file, envir = pipeline)
  sys.source(bench_file, envir = bench)
  ref <- bench$.b_read_tgif(file.path(code_dir, "TGIF_reference"))
  grid <- ref$grid
  eval_grid <- grid[-1L]
  res <- ref$resolution
  end <- max(grid) + res
  output <- file.path(root, "results", paste0("TADCompare_gap_diagnostic_", format(Sys.time(), "%Y%m%d_%H%M%S")))
  if (!dir.create(output, recursive = TRUE)) stop("Cannot create results directory: ", output)
  write_tsv <- function(x, name) bench$.b_write(x, file.path(output, name))
  writeLines(c(
    "TGIF truth resimulation. Full input bins except first bin. Exact coordinate matching.",
    "Each point is a pair-coordinate observation. Pairs can share the same simulated maps.",
    "Native and pre_tads runs use TAD_Frame calls; both retain Strength Change for comparability.",
    "The posthoc arm restricts native calls to the union of SpectralTAD right endpoints.",
    "The pre_tads arm passes the two independent SpectralTAD domain lists to TADCompare.",
    "Pre-specified candidates are the union of right endpoints on the evaluation grid.",
    "Native and pre_tads are run on identical matrices with the same settings and RNG state.",
    "Distance summaries are descriptive. Scoring uses exact coordinate matches.",
    "TADmorph3D is evaluated at the original default insulation contrast 0.35 only.",
    paste("Seed:", seed), paste("Resolution:", res),
    paste("Pipeline MD5:", unname(tools::md5sum(pipeline_file))),
    paste("Versions:", paste(packages, vapply(packages, function(x)
      as.character(utils::packageVersion(x)), ""), collapse = ", "))
  ), file.path(output, "00_settings.txt"))

  call_tc <- function(a, b, z, pre_tads = NULL) {
    set.seed(seed)
    result <- TADCompare::TADCompare(a, b, resolution = res, z_thresh = z,
                                    window_size = 15, gap_thresh = 0.2, pre_tads = pre_tads)
    .tg_native_result(result, grid)
  }
  arm_native <- "TADCompare native"
  arm_posthoc <- "TADCompare native filtered to SpectralTAD ends"
  arm_pre <- "TADCompare with pre_tads"
  arm_morph <- "TADmorph3D insulation"
  methods <- c(arm_native, arm_posthoc, arm_pre, arm_morph)
  score <- function(pos, target, condition, case, method, threshold) {
    hits <- bench$.b_score(pos, target, 0)
    data.frame(condition = condition, case = case, method = method, threshold = threshold,
      tp = unname(hits["tp"]), fp = unname(hits["fp"]), fn = unname(hits["fn"]))
  }

  metrics <- list()
  unmatched <- list()
  truth_rows <- list()
  candidate_effects <- list()
  ids <- sort(unique(unlist(public_pairs, use.names = FALSE)))
  for (noise in sort(unique(public_noise))) {
    condition <- paste0("noise_", noise)
    index <- match(noise, noise_grid)
    maps <- setNames(lapply(ids, function(task) {
      bench$.b_tgif_counts(grid, grid[ref$truth[, task] == 1L],
                          noise, seed + 20L * index + task)
    }), ids)
    sparse <- lapply(maps, bench$.b_sparse, grid = grid)
    domains <- lapply(sparse, function(m) {
      set.seed(seed)
      pipeline$CallTADs(m, ref$chr, res, end)
    })
    for (pair in public_pairs) {
      aa <- as.character(pair[1L])
      bb <- as.character(pair[2L])
      case <- paste0("01_tgif_", condition, "_task", aa, "_vs_task", bb)
      message(case)
      truth_a <- ref$truth[, pair[1L]] == 1L
      truth_b <- ref$truth[, pair[2L]] == 1L
      target <- intersect(grid[xor(truth_a, truth_b)], eval_grid)
      shared_truth <- intersect(grid[truth_a & truth_b], eval_grid)
      if (!length(target)) stop("No changed truth coordinates in ", case)
      # Use genuine intervals, called from each map independently of TGIF labels.
      pre_tads <- lapply(domains[c(aa, bb)], function(d) {
        data.frame(chr = ref$chr, start = d$start, end = d$end)
      })
      candidate_sets <- lapply(pre_tads, function(d) intersect(d$end, eval_grid))
      candidates <- sort(unique(unlist(candidate_sets, use.names = FALSE)))
      if (!length(candidates)) stop("No SpectralTAD right endpoints on the grid in ", case)

      shared <- pipeline$.SharedDomains(domains[[aa]], domains[[bb]])
      morph <- pipeline$.InsulationGeometry(sparse[[aa]], sparse[[bb]], ref$chr,
        shared, res, end, res, 2 * res, 5 * res, 5 * res, "optimal",
        windows = c(4L, 8L), min_strength = 0.55, min_delta = 0.35, min_contacts = 30)
      morph_pos <- intersect(morph$boundaries$position, eval_grid)
      m <- list(score(morph_pos, target, condition, case, arm_morph, 0.35))
      for (z in z_values) {
        native <- call_tc(maps[[aa]], maps[[bb]], z)
        pre <- call_tc(maps[[aa]], maps[[bb]], z, pre_tads)
        a <- native$calls$position_bp
        b <- intersect(a, candidates)
        cpos <- pre$calls$position_bp
        if (length(setdiff(pre$frame_positions, candidates))) {
          stop("Installed TADCompare returned pre_tads positions outside the requested right endpoints in ", case)
        }
        m[[length(m) + 1L]] <- rbind(
          score(a, target, condition, case, arm_native, z),
          score(b, target, condition, case, arm_posthoc, z),
          score(cpos, target, condition, case, arm_pre, z)
        )
        if (z != 2) next

        added <- setdiff(cpos, b)
        removed <- setdiff(b, cpos)
        score_grid <- intersect(native$scores$position_bp, pre$scores$position_bp)
        native_values <- native$scores$gap_score[match(score_grid, native$scores$position_bp)]
        pre_values <- pre$scores$gap_score[match(score_grid, pre$scores$position_bp)]
        candidate_effects[[case]] <- data.frame(condition = condition, case = case,
          n_candidate_ends = length(candidates),
          native_matched_outside_candidate_ends = sum(setdiff(a, candidates) %in% target),
          native_unmatched_outside_candidate_ends = sum(!setdiff(a, candidates) %in% target),
          pre_tads_added_matched_vs_posthoc = sum(added %in% target),
          pre_tads_added_unmatched_vs_posthoc = sum(!added %in% target),
          pre_tads_removed_matched_vs_posthoc = sum(removed %in% target),
          pre_tads_removed_unmatched_vs_posthoc = sum(!removed %in% target),
          shared_finite_scores = length(score_grid),
          shared_score_differences_gt_1e_8 = sum(abs(native_values - pre_values) > 1e-8))

        x <- native$calls[!a %in% target, , drop = FALSE]
        p <- x$position_bp
        x$condition <- rep(condition, length(p))
        x$case <- rep(case, length(p))
        x$sample_a_candidate_end <- p %in% candidate_sets[[1L]]
        x$sample_b_candidate_end <- p %in% candidate_sets[[2L]]
        x$in_candidate_union <- p %in% candidates
        x$called_with_pre_tads <- p %in% cpos
        x$called_by_tadmorph3d <- p %in% morph_pos
        x$shared_truth_here <- p %in% shared_truth
        x$distance_to_changed_truth_bins <- .tg_dists(p, target, res)
        x$distance_to_shared_truth_bins <- .tg_dists(p, shared_truth, res)
        x$native_gap_score <- native$scores$gap_score[match(p, native$scores$position_bp)]
        unmatched[[case]] <- x[c("condition", "case", setdiff(names(x), c("condition", "case")))]

        truth_rows[[case]] <- data.frame(condition = condition, case = case, position_bp = target,
          in_candidate_union = target %in% candidates,
          finite_native_score = target %in% native$scores$position_bp,
          finite_pre_tads_score = target %in% pre$scores$position_bp,
          in_native_frame = target %in% native$frame_positions,
          in_pre_tads_frame = target %in% pre$frame_positions,
          native = target %in% a, native_posthoc = target %in% b,
          pre_tads = target %in% cpos, tadmorph3d = target %in% morph_pos)
      }
      metrics[[case]] <- do.call(rbind, m)
    }
    rm(maps, sparse, domains)
  }
  by_pair <- do.call(rbind, metrics)
  write_tsv(bench$.b_metrics(by_pair), "01_metrics_by_pair.tsv")
  by_noise <- stats::aggregate(cbind(tp, fp, fn) ~ condition + method + threshold, by_pair, sum)
  pooled <- stats::aggregate(cbind(tp, fp, fn) ~ method + threshold, by_pair, sum)
  pooled$condition <- "all_noise_levels"
  all_metrics <- bench$.b_metrics(rbind(by_noise, pooled[names(by_noise)]))
  all_metrics <- all_metrics[order(all_metrics$condition, match(all_metrics$method, methods),
                                   all_metrics$threshold), , drop = FALSE]
  write_tsv(all_metrics, "02_metrics_pooled.tsv")
  is_default <- with(all_metrics, threshold == ifelse(method == arm_morph, 0.35, 2))
  write_tsv(all_metrics[is_default, , drop = FALSE], "03_default_comparison.tsv")

  x <- do.call(rbind, unmatched)
  write_tsv(x, "04_default_native_unmatched_coordinates.tsv")
  summarize <- function(d, condition) {
    types <- c("Shifted", "Complex", setdiff(sort(unique(d$call_type)), c("Shifted", "Complex")))
    do.call(rbind, lapply(types, function(type) {
      a <- d[d$call_type == type, , drop = FALSE]
      near <- a$distance_to_changed_truth_bins
      data.frame(condition = condition, call_type = type, unmatched = nrow(a),
        within_1_bin_of_changed_truth = sum(near <= 1, na.rm = TRUE),
        within_2_bins_of_changed_truth = sum(near <= 2, na.rm = TRUE),
        within_5_bins_of_changed_truth = sum(near <= 5, na.rm = TRUE),
        exactly_at_shared_truth = sum(a$shared_truth_here),
        in_candidate_union = sum(a$in_candidate_union),
        retained_with_pre_tads = sum(a$called_with_pre_tads),
        also_called_by_tadmorph3d = sum(a$called_by_tadmorph3d))
    }))
  }
  by_condition <- lapply(sort(unique(by_pair$condition)), function(k) summarize(x[x$condition == k, ], k))
  write_tsv(do.call(rbind, c(by_condition, list(summarize(x, "all_noise_levels")))),
            "05_default_native_unmatched_summary.tsv")

  y <- do.call(rbind, truth_rows)
  write_tsv(y, "06_default_changed_truth_coordinates.tsv")
  explain_missed <- function(d, condition) {
    misses <- d[!d$pre_tads, , drop = FALSE]
    data.frame(condition = condition, truth = nrow(d), recovered_by_pre_tads = sum(d$pre_tads),
      missing_from_candidate_union = sum(!misses$in_candidate_union),
      candidate_without_finite_pre_tads_score = sum(misses$in_candidate_union & !misses$finite_pre_tads_score),
      candidate_scored_but_absent_from_frame = sum(misses$in_candidate_union &
        misses$finite_pre_tads_score & !misses$in_pre_tads_frame),
      present_in_frame_without_differential_call = sum(misses$in_candidate_union &
        misses$finite_pre_tads_score & misses$in_pre_tads_frame))
  }
  by_condition <- lapply(sort(unique(y$condition)), function(k) explain_missed(y[y$condition == k, ], k))
  write_tsv(do.call(rbind, c(by_condition, list(explain_missed(y, "all_noise_levels")))),
            "07_pre_tads_missed_truth_summary.tsv")
  write_tsv(do.call(rbind, candidate_effects), "08_default_candidate_effects_by_pair.tsv")
  message("Results: ", normalizePath(output, winslash = "/"))
  invisible(output)
}
