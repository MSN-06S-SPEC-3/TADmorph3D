# Audit TADCompare call types on the previous TGIF PR benchmark.
# Requires insulation_vs_TADCompare/ with the original pipeline, benchmark
# script and TGIF_reference directory. Source this file, then call
# run_tadcompare_type_audit(). Only the benchmarking script is changed.

.tc_types <- c("Strength Change", "Shifted", "Merge", "Split", "Complex",
               "Other / unavailable", "Multiple types")
.tc_filtered_method <- "TADCompare (excluding Strength Change)"

.tc_normalize_type <- function(x) {
  key <- tolower(trimws(as.character(x)))
  key <- gsub("[_[:space:]-]+", " ", key)
  type <- .tc_types[match(key, tolower(.tc_types[seq_len(5L)]))]
  type[is.na(type)] <- "Other / unavailable"
  type
}

.tc_default_coordinates <- function(calls) {
  # Collapse duplicates within a pair so the type totals add up to the original PR counts.
  row_groups <- split(seq_len(nrow(calls)), calls$position_bp)
  groups <- lapply(row_groups, function(rows) unique(calls$call_type[rows]))
  coordinates <- data.frame(
    position_bp = as.numeric(names(row_groups)),
    call_type = vapply(groups, function(g) {
      if (length(g) == 1L) g else "Multiple types"
    }, character(1), USE.NAMES = FALSE),
    reported_types = vapply(row_groups, function(rows) {
      raw <- calls$reported_type[rows]
      raw[is.na(raw) | !nzchar(raw)] <- "<missing>"
      paste(sort(unique(raw)), collapse = " | ")
    }, character(1), USE.NAMES = FALSE),
    retained_without_strength_change = vapply(groups, function(g) {
      any(g != "Strength Change")
    }, logical(1), USE.NAMES = FALSE)
  )
  coordinates[order(coordinates$position_bp), , drop = FALSE]
}

.tc_matched_truth <- function(pred, truth, tolerance) {
  # Both vectors are sorted and unique. Match by the same ordered, one-to-one
  # rule used in the original .b_score(), now retaining matched coordinates.
  matched <- rep(NA_real_, length(pred))
  i <- j <- 1L
  while (i <= length(pred) && j <= length(truth)) {
    d <- pred[i] - truth[j]
    if (abs(d) <= tolerance) {
      matched[i] <- truth[j]
      i <- i + 1L
      j <- j + 1L
    } else if (d < 0) {
      i <- i + 1L
    } else {
      j <- j + 1L
    }
  }
  matched
}

.tc_type_summary <- function(x) {
  x$called <- x$matched + x$unmatched
  x$matched_fraction_within_type <- ifelse(x$called > 0L, x$matched / x$called, NA_real_)
  total_unmatched <- ave(x$unmatched, x$condition, FUN = sum)
  x$share_of_all_unmatched <- ifelse(total_unmatched > 0L,
                                     x$unmatched / total_unmatched, NA_real_)
  all <- x$condition == "all_noise_levels"
  x[order(all, x$condition, match(x$call_type, .tc_types)), , drop = FALSE]
}

.pr_scan_metrics <- function(x) {
  x$called <- x$tp + x$fp
  x$truth <- x$tp + x$fn
  x$precision <- ifelse(x$called > 0, x$tp / x$called, NA_real_)
  x$recall <- ifelse(x$truth > 0, x$tp / x$truth, NA_real_)
  x$f1 <- ifelse(x$called + x$truth > 0, 2 * x$tp / (x$called + x$truth), NA_real_)
  x
}

.pr_scan_match <- function(pooled, targets, kind) {
  methods <- unique(pooled$method)
  settings <- unique(pooled$condition)
  ans <- list()
  for (s in settings) for (cut in targets) for (method in methods) {
    d <- pooled[pooled$condition == s & pooled$method == method, , drop = FALSE]
    feasible <- if (kind == "min_precision") {
      is.finite(d$precision) & d$precision >= cut - 1e-12
    } else d$fp <= cut
    options <- d[feasible & is.finite(d$recall), , drop = FALSE]
    best <- options[FALSE, , drop = FALSE]
    if (nrow(options)) {
      # Maximize recall first; then minimize FP and prefer the higher threshold.
      order_best <- order(-options$recall, options$fp, -options$threshold)
      best <- options[order_best[1L], , drop = FALSE]
    }
    ans[[length(ans) + 1L]] <- data.frame(
      condition = s, method = method, target_type = kind, target = cut,
      feasible = nrow(best) == 1L,
      best_threshold = if (nrow(best)) best$threshold else NA_real_,
      precision = if (nrow(best)) best$precision else NA_real_,
      recall = if (nrow(best)) best$recall else NA_real_,
      fp = if (nrow(best)) best$fp else NA_integer_,
      tp = if (nrow(best)) best$tp else NA_integer_)
  }
  do.call(rbind, ans)
}

plot_tadcompare_type_pr <- function(results_dir) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2 to plot.")
  points <- utils::read.delim(file.path(results_dir, "02_PR_pooled.tsv"),
                             check.names = FALSE)
  keep <- is.finite(points$precision) & is.finite(points$recall)
  points <- points[keep, , drop = FALSE]
  if (!nrow(points)) stop("No thresholds yielded both a precision and a recall estimate.")
  palette <- c("TADmorph3D (insulation)" = "#236C84", "TADCompare" = "#BE6738",
               "TADCompare (excluding Strength Change)" = "#5D4D9A")
  line_styles <- setNames(c("solid", "solid", "22"), names(palette))
  points$method <- factor(points$method, levels = names(palette))
  points <- points[order(points$condition, points$method, -points$threshold), , drop = FALSE]
  settings <- c("all_noise_levels", sort(setdiff(unique(points$condition), "all_noise_levels")))
  labels <- setNames(c("Across noise levels",
                      paste0(as.numeric(sub("^noise_", "", settings[-1L])) * 100, "% noisy pixels")),
                     settings)
  points$panel <- factor(unname(labels[points$condition]), levels = unname(labels))
  points$is_default <- with(points, abs(threshold -
    ifelse(as.character(method) == "TADmorph3D (insulation)", 0.35, 2)) < 1e-12)
  percent <- function(x) paste0(round(100 * x), "%")
  draw <- function(d, title, facets) {
    group <- interaction(d$panel, d$method, drop = TRUE)
    repeated <- duplicated(group) | duplicated(group, fromLast = TRUE)
    d$method <- droplevels(d$method)
    p <- ggplot2::ggplot(d, ggplot2::aes(x = recall, y = precision, colour = method,
                                         linetype = method, group = method)) +
      ggplot2::geom_path(data = d[repeated, , drop = FALSE], linewidth = 0.65) +
      ggplot2::geom_point(size = 1.7) +
      ggplot2::geom_point(data = d[d$is_default, , drop = FALSE],
                           shape = 21, fill = "white", size = 3.4, stroke = 1.1) +
      ggplot2::scale_colour_manual(values = palette) +
      ggplot2::scale_linetype_manual(values = line_styles) +
      ggplot2::guides(colour = ggplot2::guide_legend(nrow = 2, byrow = TRUE)) +
      ggplot2::scale_x_continuous(breaks = seq(0, 1, 0.25), labels = percent) +
      ggplot2::scale_y_continuous(breaks = seq(0, 1, 0.25), labels = percent) +
      ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
      ggplot2::labs(title = title, subtitle = paste0("TGIF truth resimulation | Full input | ",
        unique(d$tolerance_bins), " bin matching tolerance"),
        x = "Recall", y = "Precision", colour = NULL, linetype = NULL,
        caption = "Open circles mark the default thresholds. Lines follow threshold order.") +
      ggplot2::theme_minimal(base_size = 12) +
      ggplot2::theme(legend.position = "bottom", plot.title = ggplot2::element_text(face = "bold"),
                     panel.grid.minor = ggplot2::element_blank(),
                     plot.caption = ggplot2::element_text(hjust = 0))
    if (facets) p <- p + ggplot2::facet_wrap(~ panel, ncol = 2)
    p
  }
  export <- function(p, stem, width, height) {
    pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
    ggplot2::ggsave(file.path(results_dir, paste0(stem, ".pdf")), p,
      width = width, height = height, device = pdf_device, bg = "white")
    ggplot2::ggsave(file.path(results_dir, paste0(stem, ".png")), p,
      width = width, height = height, dpi = 300, bg = "white")
  }
  all <- points[points$condition == "all_noise_levels", , drop = FALSE]
  noisy <- points[points$condition != "all_noise_levels", , drop = FALSE]
  original <- function(d) d[d$method != .tc_filtered_method, , drop = FALSE]
  if (nrow(all)) {
    export(draw(original(all), "Differential boundary precision–recall", FALSE),
           "Fig_PR_pooled", 7.5, 5.4)
    export(draw(all, "Precision–recall after excluding strength changes", FALSE),
           "Fig_PR_type_sensitivity_pooled", 8.6, 5.8)
  }
  if (nrow(noisy)) {
    export(draw(original(noisy), "Precision–recall by noise level", TRUE),
           "Fig_PR_by_noise", 8.6, 7.2)
    export(draw(noisy, "Call-type sensitivity by noise level", TRUE),
           "Fig_PR_type_sensitivity_by_noise", 9.0, 7.5)
  }
  invisible(results_dir)
}

run_tadcompare_type_audit <- function(
    root = "D:/TADmorphconstruct",
    code_dir = file.path(root, "insulation_vs_TADCompare"),
    public_pairs = combn(1:4, 2, simplify = FALSE),
    public_noise = c(0.1, 0.2, 0.3, 0.4),
    insulation_delta = c(0, 0.10, 0.20, 0.25, 0.35, 0.45, 0.55, 0.65, 0.8, 1, 1.2, 1.5, 2, 3, 4, 8),
    tadcompare_z = c(0, 0.5, 1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10, 14, 20, 30, 45, 70, 100, 200, 500),
    tolerance_bins = 0L,
    min_precision = c(0.25, 0.50, 0.70, 0.80, 0.90, 0.95),
    fp_budget = c(0L, 5L, 10L, 20L, 50L, 100L, 200L),
    seed = 2026L,
    make_plots = TRUE
) {
  required <- c("TADCompare", "SpectralTAD", "HiCcompare", if (make_plots) "ggplot2")
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))
  valid_thresholds <- function(x) is.numeric(x) && length(x) &&
    all(is.finite(x) & x >= 0)
  if (!all(vapply(list(insulation_delta, tadcompare_z, min_precision, fp_budget),
                  valid_thresholds, logical(1))) ||
      any(min_precision > 1) || any(fp_budget %% 1 != 0)) {
    stop("Thresholds must be finite and nonnegative. Precision targets must be <=1; FP budgets must be integers.")
  }
  if (!length(public_pairs) || !length(public_noise) ||
      !all(public_noise %in% c(0.1, 0.2, 0.3, 0.4)) ||
      !all(vapply(public_pairs, function(p) length(p) == 2L &&
                   all(p %in% 1:4) && p[1L] < p[2L], logical(1)))) {
    stop("Use TGIF noise values 0.1, 0.2, 0.3 or 0.4, and distinct task pairs in increasing order.")
  }
  if (length(tolerance_bins) != 1L || !tolerance_bins %in% 0:2) {
    stop("tolerance_bins must be 0, 1, or 2.")
  }
  if (anyDuplicated(vapply(public_pairs, paste, "", collapse = "_"))) stop("Duplicate task pairs.")
  if (length(seed) != 1L || !is.finite(seed) || seed <= 0 || seed >= 1e6 || seed %% 1 != 0) {
    stop("seed must be a positive integer below 1,000,000.")
  }
  if (!is.logical(make_plots) || length(make_plots) != 1L || is.na(make_plots)) {
    stop("make_plots must be TRUE or FALSE.")
  }
  insulation_delta <- sort(unique(c(insulation_delta, 0.35)))
  tadcompare_z <- sort(unique(c(tadcompare_z, 2)))
  public_noise <- sort(unique(public_noise))
  min_precision <- sort(unique(min_precision))
  fp_budget <- sort(unique(fp_budget))

  pipeline_file <- file.path(code_dir, "pipeline.r")
  benchmark_file <- file.path(code_dir, "benchmark_insulation_vs_TADCompare.R")
  for (p in c(pipeline_file, benchmark_file)) {
    if (!file.exists(p)) stop("Missing file from the previous benchmark package: ", p)
  }
  pipeline <- new.env(parent = globalenv())
  bench <- new.env(parent = globalenv())
  sys.source(pipeline_file, envir = pipeline)
  sys.source(benchmark_file, envir = bench)
  ref <- bench$.b_read_tgif(file.path(code_dir, "TGIF_reference"))
  grid <- ref$grid
  eval_grid <- grid[-1L]
  res <- ref$resolution
  end <- max(grid) + res
  out <- file.path(root, "results", paste0("PR_TADCompare_call_types_",
                    format(Sys.time(), "%Y%m%d_%H%M%S")))
  if (!dir.create(out, recursive = TRUE)) stop("Cannot create output directory: ", out)
  previous_seed <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
    get(".Random.seed", envir = .GlobalEnv) else NULL
  on.exit({
    if (!is.null(previous_seed)) assign(".Random.seed", previous_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  meta <- c("TGIF published boundary truth. Count resimulation and seeds follow the previous full benchmark.",
    "Everyone is scored over the same full input bins, excluding the first bin.",
    "Insulation: scan the minimum between-map contrast; absolute strength 0.55, windows 4/8, minimum flank counts 30.",
    "TADCompare: rerun native TAD_Frame calls across z_thresh; window 15 and gap_thresh 0.2.",
    "The filtered TADCompare series drops Strength Change rows after native calling, then scores unique remaining coordinates against the same truth.",
    "Default per-type counts attribute matches from the full call set. Coordinates with conflicting types form a separate category.",
    "Default type summaries list matched and unmatched calls. Unmatched truth coordinates have no assigned TADCompare type.",
    "Matching is one-to-one at the specified tolerance. No-calls points have undefined precision and are not plotted.",
    "Lines connect native operating points in descending threshold order. No interpolation is used at precision or FP targets.",
    "TGIF pairs share simulated maps. Pooled figures summarize counts across pairwise tests.",
    paste("Tolerance bins:", tolerance_bins), paste("Seed:", seed),
    paste("Pipeline MD5:", unname(tools::md5sum(pipeline_file))),
    paste("Package versions:", paste(required, vapply(required, function(p)
      as.character(utils::packageVersion(p)), ""), collapse = ", ")))
  writeLines(meta, file.path(out, "00_PR_settings.txt"))

  score <- function(pos, truths, condition, case, method, threshold) {
    matched <- bench$.b_score(intersect(pos, eval_grid), truths, tolerance_bins * res)
    data.frame(condition = condition, case = case, method = method, threshold = threshold,
      tolerance_bins = tolerance_bins, tp = unname(matched["tp"]),
      fp = unname(matched["fp"]), fn = unname(matched["fn"]))
  }

  # The caller's implementation is used at each TADCompare threshold, so
  # threshold-dependent shift labeling is retained.
  call_tc <- function(a, b, z) {
    set.seed(seed)
    result <- TADCompare::TADCompare(a, b, resolution = res, z_thresh = z,
                                    window_size = 15, gap_thresh = 0.2)
    calls <- as.data.frame(result$TAD_Frame)
    scores <- as.data.frame(result$Boundary_Scores)
    if (!all(c("Boundary", "Differential", "Type") %in% names(calls)) ||
        !all(c("Boundary", "Gap_Score") %in% names(scores))) {
      stop("Unexpected TADCompare output. Check the installed version.")
    }
    number <- function(x) suppressWarnings(as.numeric(as.character(x)))
    evaluable <- number(scores$Boundary[is.finite(number(scores$Gap_Score))])
    if (!length(evaluable) || any(!evaluable %in% grid)) {
      stop("TADCompare did not return finite boundary scores on the expected grid.")
    }
    flag <- tolower(trimws(as.character(calls$Differential))) %in% c("differential", "shifted") |
      tolower(trimws(as.character(calls$Type))) %in% "shifted"
    pos <- number(calls$Boundary)
    keep <- flag & pos %in% intersect(evaluable, eval_grid)
    raw_type <- trimws(as.character(calls$Type[keep]))
    data.frame(position_bp = pos[keep],
               call_type = .tc_normalize_type(raw_type),
               reported_type = raw_type, stringsAsFactors = FALSE)
  }

  by_pair <- list()
  default_calls <- list()
  type_by_pair <- list()
  partial <- file.path(out, "01_PR_by_pair.tsv")
  bench$.b_write(score(numeric(), numeric(), "", "", "", 0)[FALSE, ], partial)
  all_ids <- sort(unique(unlist(public_pairs, use.names = FALSE)))
  for (noise in public_noise) {
    condition <- paste0("noise_", noise)
    idx <- match(noise, c(.1, .2, .3, .4))
    # Preserve exactly the draw/seed of each task from the previous full scan.
    maps <- setNames(lapply(all_ids, function(task) {
      bench$.b_tgif_counts(grid, grid[ref$truth[, task] == 1L], noise, seed + 20L * idx + task)
    }), all_ids)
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
      shared <- pipeline$.SharedDomains(domains[[aa]], domains[[bb]])
      target <- intersect(grid[xor(ref$truth[, pair[1L]] == 1L,
                                   ref$truth[, pair[2L]] == 1L)], eval_grid)
      if (!length(target)) stop("No truth changes in ", case)
      mi <- lapply(insulation_delta, function(threshold) {
        run <- pipeline$.InsulationGeometry(sparse[[aa]], sparse[[bb]], ref$chr,
          shared, res, end, res, 2 * res, 5 * res, 5 * res, "optimal",
          windows = c(4L, 8L), min_strength = 0.55,
          min_delta = threshold, min_contacts = 30)
        score(run$boundaries$position, target, condition, case,
              "TADmorph3D (insulation)", threshold)
      })
      tc <- vector("list", length(tadcompare_z))
      for (i in seq_along(tadcompare_z)) {
        z <- tadcompare_z[[i]]
        calls <- call_tc(maps[[aa]], maps[[bb]], z)
        full <- score(calls$position_bp, target, condition, case, "TADCompare", z)
        filtered <- score(calls$position_bp[calls$call_type != "Strength Change"],
                          target, condition, case, .tc_filtered_method, z)
        if (z == 2) {
          coordinates <- .tc_default_coordinates(calls)
          coordinates$matched_truth_bp <- .tc_matched_truth(coordinates$position_bp,
                                                            sort(unique(target)),
                                                            tolerance_bins * res)
          coordinates$match_status <- ifelse(is.na(coordinates$matched_truth_bp),
                                              "Unmatched", "Matched")
          coordinates$offset_bp <- coordinates$position_bp - coordinates$matched_truth_bp
          coordinates$condition <- rep(condition, nrow(coordinates))
          coordinates$case <- rep(case, nrow(coordinates))
          coordinates$z_thresh <- rep(z, nrow(coordinates))
          coordinates$tolerance_bins <- rep(tolerance_bins, nrow(coordinates))
          default_calls[[case]] <- coordinates[c("condition", "case", "z_thresh",
            "tolerance_bins", "position_bp", "call_type", "reported_types",
            "match_status", "matched_truth_bp", "offset_bp",
            "retained_without_strength_change")]
          matched <- !is.na(coordinates$matched_truth_bp)
          type <- factor(coordinates$call_type, levels = .tc_types)
          type_counts <- data.frame(condition = condition, case = case,
            call_type = .tc_types, matched = as.integer(table(type[matched])),
            unmatched = as.integer(table(type[!matched])))
          stopifnot(sum(type_counts$matched) == full$tp,
                    sum(type_counts$unmatched) == full$fp,
                    sum(coordinates$retained_without_strength_change) ==
                      filtered$tp + filtered$fp)
          type_by_pair[[case]] <- type_counts
        }
        tc[[i]] <- rbind(full, filtered)
      }
      joined <- do.call(rbind, c(mi, tc))
      by_pair[[case]] <- joined
      utils::write.table(joined, partial, sep = "\t", quote = FALSE,
        row.names = FALSE, col.names = FALSE, append = TRUE)
    }
    rm(maps, sparse, domains)
  }
  raw <- do.call(rbind, by_pair)
  grouped <- stats::aggregate(cbind(tp, fp, fn) ~ condition + method + threshold + tolerance_bins, raw, sum)
  total <- stats::aggregate(cbind(tp, fp, fn) ~ method + threshold + tolerance_bins, raw, sum)
  total$condition <- "all_noise_levels"
  pooled <- .pr_scan_metrics(rbind(grouped, total[names(grouped)]))
  bench$.b_write(.pr_scan_metrics(raw), partial)
  bench$.b_write(pooled, file.path(out, "02_PR_pooled.tsv"))
  bench$.b_write(.pr_scan_match(pooled, min_precision, "min_precision"),
                  file.path(out, "03_recall_matched_precision.tsv"))
  bench$.b_write(.pr_scan_match(pooled, fp_budget, "max_fp"),
                  file.path(out, "04_recall_matched_FP_budget.tsv"))
  defaults <- pooled[with(pooled, abs(threshold -
    ifelse(method == "TADmorph3D (insulation)", 0.35, 2)) < 1e-12), , drop = FALSE]
  bench$.b_write(defaults, file.path(out, "05_default_threshold_check.tsv"))
  bench$.b_write(do.call(rbind, default_calls), file.path(out, "06_default_TADCompare_coordinates.tsv"))
  pair_types <- do.call(rbind, type_by_pair)
  pair_types$called <- pair_types$matched + pair_types$unmatched
  bench$.b_write(pair_types, file.path(out, "07_default_TADCompare_types_by_pair.tsv"))
  noise_types <- stats::aggregate(cbind(matched, unmatched) ~ condition + call_type, pair_types, sum)
  total_types <- stats::aggregate(cbind(matched, unmatched) ~ call_type, pair_types, sum)
  total_types$condition <- "all_noise_levels"
  type_summary <- .tc_type_summary(rbind(noise_types, total_types[names(noise_types)]))
  type_summary$z_thresh <- 2
  type_summary$tolerance_bins <- tolerance_bins
  bench$.b_write(type_summary, file.path(out, "08_default_TADCompare_types_pooled.tsv"))
  if (make_plots) plot_tadcompare_type_pr(out)
  message("Results: ", normalizePath(out, winslash = "/"))
  invisible(out)
}
