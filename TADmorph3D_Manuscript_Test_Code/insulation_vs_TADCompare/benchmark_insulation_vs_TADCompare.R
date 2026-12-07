# Insulation-supported TADmorph3D vs TADCompare 1D benchmark.
# Install dependencies once: BiocManager::install(c("TADCompare","SpectralTAD","HiCcompare"))
# Source this file and call run_insulation_tadcompare().
# Unzip the bundled TGIF_reference folder next to pipeline.r.

.b_write <- function(x, path) {
  utils::write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE)
}

.b_boundaries <- function(d) sort(unique(c(d$start, d$end)))

.b_interiors <- function(pos, spans) {
  vapply(pos, function(p) any(spans$start < p & p < spans$end), logical(1L))
}

.b_set <- function(x) sort(unique(as.numeric(x)))

.b_score <- function(pred, truth, tolerance) {
  pred <- .b_set(pred)
  truth <- .b_set(truth)
  i <- j <- 1L
  tp <- 0L
  # Ordered matching maximizes the number of one-to-one matches on a line.
  while (i <= length(pred) && j <= length(truth)) {
    d <- pred[i] - truth[j]
    if (abs(d) <= tolerance) {
      tp <- tp + 1L
      i <- i + 1L
      j <- j + 1L
    } else if (d < 0) {
      i <- i + 1L
    } else {
      j <- j + 1L
    }
  }
  c(tp = tp, fp = length(pred) - tp, fn = length(truth) - tp)
}

.b_rate <- function(n, d) ifelse(d > 0, n / d, NA_real_)

.b_metrics <- function(tab) {
  tab$precision <- .b_rate(tab$tp, tab$tp + tab$fp)
  tab$recall <- .b_rate(tab$tp, tab$tp + tab$fn)
  tab$f1 <- .b_rate(2 * tab$tp, 2 * tab$tp + tab$fp + tab$fn)
  tab
}

.b_sparse <- function(m, grid) {
  xy <- which(upper.tri(m, diag = TRUE) & m > 0, arr.ind = TRUE)
  data.frame(x = grid[xy[, 1L]], y = grid[xy[, 2L]], counts = m[xy])
}

.b_call <- function(pipeline, a, b, grid, res, chr, seed) {
  end <- max(grid) + res
  a_sparse <- .b_sparse(a, grid)
  b_sparse <- .b_sparse(b, grid)
  set.seed(seed)
  d1 <- pipeline$CallTADs(a_sparse, chr, res, end)
  set.seed(seed)
  d2 <- pipeline$CallTADs(b_sparse, chr, res, end)
  ok <- function(d) all(d$start %in% grid) && all(d$end %in% c(grid, end))
  if (!ok(d1) || !ok(d2)) stop("SpectralTAD domain coordinates disagree with input bins.")
  shared <- pipeline$.SharedDomains(d1, d2)
  morph <- pipeline$.InsulationGeometry(a_sparse, b_sparse, chr, shared, res, end,
    anchor_bp = res, shift_min_bp = 2 * res, shift_max_bp = 5 * res,
    large_shift_bp = 5 * res, matching = "optimal")
  set.seed(seed)
  tc <- TADCompare::TADCompare(a, b, resolution = res, z_thresh = 2,
                               window_size = 15, gap_thresh = 0.2)
  table <- as.data.frame(tc$TAD_Frame)
  scores <- as.data.frame(tc$Boundary_Scores)
  if (!all(c("Boundary", "Differential", "Type") %in% names(table)) ||
      !all(c("Boundary", "Gap_Score") %in% names(scores))) {
    stop("Unexpected TADCompare output schema.")
  }
  number <- function(x) suppressWarnings(as.numeric(as.character(x)))
  valid <- .b_set(number(scores$Boundary[is.finite(number(scores$Gap_Score))]))
  if (!length(valid) || any(!valid %in% grid)) stop("TADCompare did not score the expected bins.")
  flagged <- tolower(trimws(table$Differential)) %in% c("differential", "shifted") |
    tolower(trimws(table$Type)) %in% "shifted"
  tc_calls <- table[flagged & number(table$Boundary) %in% valid, , drop = FALSE]
  list(morph = morph, tc_calls = tc_calls, tc_sites = .b_set(number(tc_calls$Boundary)),
       common_grid = intersect(valid, morph$evidence$position[morph$evidence$evaluated]),
       geometry_baseline_grid = valid[.b_interiors(valid, shared)])
}

.b_detection <- function(calls, truth, grid, res, case, source, condition) {
  predictions <- list("TADmorph3D (insulation)" = .b_set(calls$morph$boundaries$position),
                      TADCompare = calls$tc_sites)
  full <- grid[-1L]  # the first input coordinate lacks a left neighbor
  masks <- list(full_input = full,
                joint_evaluable = intersect(full, calls$common_grid),
                baseline_shared_mask = intersect(full, calls$geometry_baseline_grid))
  tab <- lapply(names(masks), function(scope) {
    mask <- masks[[scope]]
    if (!length(mask)) return(NULL)
    t <- intersect(truth, mask)
    do.call(rbind, lapply(names(predictions), function(method) {
      p <- intersect(predictions[[method]], mask)
      do.call(rbind, lapply(0:2, function(tolerance) {
        score <- .b_score(p, t, tolerance * res)
        data.frame(source = source, condition = condition, case = case,
          scope = scope, method = method, tolerance_bins = tolerance,
          eligible_bins = length(mask), truth_sites_evaluated = length(t),
          truth_sites_outside_mask = length(setdiff(truth, mask)),
          tp = score["tp"], fp = score["fp"], fn = score["fn"], row.names = NULL)
      }))
    }))
  })
  .b_metrics(do.call(rbind, tab))
}

# Simulation truth is fixed before drawing counts and is independent of the callers.
.b_design <- function(res, seed) {
  types <- c("fusion", "separation", "shift", "complex", "unchanged")
  before <- list(fusion = c(30, 65), separation = 30, shift = 30,
                 complex = c(30, 65), unchanged = c(30, 65))
  after <- list(fusion = 30, separation = c(30, 65), shift = 34,
                complex = 34, unchanged = c(30, 65))
  set.seed(seed)
  types <- sample(types)
  starts <- (seq_along(types) - 1L) * 100L + 20L
  edges <- c(0, starts, max(starts) + 100L, max(starts) + 120L)
  a <- Map(function(l, k) (l + before[[k]]) * res, starts, types)
  b <- Map(function(l, k) (l + after[[k]]) * res, starts, types)
  truth <- data.frame(window_id = sprintf("W%02d", seq_along(types)),
    truth_class = types, anchor_left_bp = starts * res,
    anchor_right_bp = (starts + 100L) * res,
    anchor_relative_A_bins = vapply(types, function(k) paste(before[[k]], collapse = ";"), ""),
    anchor_relative_B_bins = vapply(types, function(k) paste(after[[k]], collapse = ";"), ""),
    internal_A_bp = vapply(a, paste, "", collapse = ";"),
    internal_B_bp = vapply(b, paste, "", collapse = ";"),
    operations = unname(c(fusion = "loss 65", separation = "gain 65", shift = "shift 30 to 34",
                         complex = "shift 30 to 34; loss 65", unchanged = "none")[types]))
  end <- max(edges) * res
  grid <- seq(0, end - res, by = res)
  list(grid = grid, end = end, windows = truth,
       bounds_a = .b_set(c(edges * res, unlist(a, use.names = FALSE))),
       bounds_b = .b_set(c(edges * res, unlist(b, use.names = FALSE))))
}

# Independent negative-binomial draws with the same expectation at unchanged loci.
# depth changes both samples equally. noise shrinks the domain enrichment toward 1.
.b_simulate <- function(grid, bounds, depth, noise, seed) {
  set.seed(seed)
  n <- length(grid)
  ij <- which(upper.tri(matrix(FALSE, n, n), diag = TRUE), arr.ind = TRUE)
  d <- ij[, 2L] - ij[, 1L]
  dom <- findInterval(grid, bounds)
  same <- dom[ij[, 1L]] == dom[ij[, 2L]]
  mu <- depth * 27 / (d + 1)^0.95 * (1 + 6 * (1 - noise) * same)
  m <- matrix(0, n, n)
  m[ij] <- stats::rnbinom(nrow(ij), mu = mu, size = 12)
  m[lower.tri(m)] <- t(m)[lower.tri(m)]
  dimnames(m) <- list(as.character(grid), as.character(grid))
  m
}

.b_windows <- function(g, truth, case, condition, mode) {
  # Assign a predicted event to a window only when the window contains a
  # unique plurality of the event's changed sites. Count all extra events.
  e <- g$events
  event_id <- as.character(e$event_id)
  sites <- split(g$boundaries$position, g$boundaries$event_id)
  assigned <- vapply(event_id, function(id) {
    loc <- unique(sites[[id]])
    votes <- vapply(seq_len(nrow(truth)), function(i) {
      sum(loc > truth$anchor_left_bp[i] & loc < truth$anchor_right_bp[i])
    }, integer(1))
    top <- which(votes == max(votes) & votes > 0L)
    if (length(top) == 1L) truth$window_id[top] else "unassigned"
  }, character(1), USE.NAMES = FALSE)
  h <- truth
  h$n_predictions <- vapply(h$window_id, function(id) sum(assigned == id), integer(1))
  h$prediction <- vapply(h$window_id, function(id) {
    classes <- e$region_type[assigned == id]
    if (!length(classes)) "unchanged" else if (length(classes) == 1L) classes else "multiple_calls"
  }, character(1))
  h <- data.frame(case = case, condition = condition, mode = mode, h)
  ev <- data.frame(case = rep(case, nrow(e)), condition = rep(condition, nrow(e)),
                   mode = rep(mode, nrow(e)), assigned_window = assigned, e)
  list(windows = h, events = ev)
}

.b_event_summary <- function(w, events) {
  types <- c("fusion", "separation", "shift", "complex", "unchanged")
  groups <- split(w, interaction(w$condition, w$mode, drop = TRUE))
  metrics <- lapply(groups, function(g) {
    ev <- events[events$condition == g$condition[1L] & events$mode == g$mode[1L], ,
                 drop = FALSE]
    counts <- lapply(types, function(k) {
      tp <- sum(g$truth_class == k & g$prediction == k)
      n_pred <- if (k == "unchanged") sum(g$prediction == k) else sum(ev$region_type == k)
      data.frame(condition = g$condition[1L], mode = g$mode[1L], class = k,
        tp = tp, fp = n_pred - tp, fn = sum(g$truth_class == k) - tp)
    })
    ans <- .b_metrics(do.call(rbind, counts))
    macro <- data.frame(condition = g$condition[1L], mode = g$mode[1L],
      class = "macro_four_events", tp = NA_integer_, fp = NA_integer_, fn = NA_integer_,
      precision = mean(ans$precision[1:4]), recall = mean(ans$recall[1:4]),
      f1 = mean(ans$f1[1:4]))
    rbind(ans, macro)
  })
  conf <- lapply(groups, function(g) {
    tab <- table(truth = factor(g$truth_class, types),
      prediction = factor(g$prediction, c(types, "multiple_calls")))
    data.frame(condition = g$condition[1L], mode = g$mode[1L], as.data.frame(tab))
  })
  list(metrics = do.call(rbind, metrics), confusion = do.call(rbind, conf))
}

# Lee & Roy's official bin grid and four binary boundary tracks, bundled under
# CC BY 4.0 from the Fig2A_and_SuppFig3A folder of Supplemental_Code_S2.tgz.
# Counts are newly drawn using their documented NB model. These are not the
# original simulated count matrices or an exact reproduction of Figure 2A.
.b_read_tgif <- function(dir) {
  paths <- file.path(dir, c("simulated.bed", "true_boundaries.txt"))
  if (!all(file.exists(paths))) stop("TGIF inputs missing. Extract the supplied ZIP under the project root.")
  bed <- utils::read.delim(paths[1L], header = FALSE)
  truth <- as.matrix(utils::read.delim(paths[2L], header = FALSE))
  res <- unique(bed[[3L]] - bed[[2L]])
  if (length(res) != 1L || res != 40000L || nrow(truth) != nrow(bed) ||
      ncol(truth) != 4L || anyNA(truth) || any(!truth %in% 0:1) ||
      length(unique(bed[[1L]])) != 1L || any(diff(bed[[2L]]) != res)) {
    stop("Unexpected TGIF bin or truth table format.")
  }
  list(chr = bed[[1L]][1L], grid = bed[[2L]], resolution = res, truth = truth)
}

.b_tgif_counts <- function(grid, boundaries, noise, seed) {
  set.seed(seed)
  n <- length(grid)
  d <- findInterval(grid, boundaries)
  m <- matrix(0L, n, n)
  # Sample exactly the specified proportion of upper-triangular cells,
  # including the diagonal, without storing a second dense matrix of means.
  triangle_size <- n * (n + 1) / 2
  noisy <- sort(sample.int(triangle_size, floor(noise * triangle_size)))
  for (i in seq_len(n)) {
    j <- i:n
    offset <- (i - 1) * (2 * n - i + 2) / 2
    range <- findInterval(c(offset, offset + length(j)), noisy)
    mu <- ifelse(d[i] == d[j], 28, 4) * (j - i + 1)^(-0.69)
    if (range[2L] > range[1L]) {
      k <- noisy[seq.int(range[1L] + 1L, range[2L])] - offset
      mu[k] <- mu[k] + 2
    }
    draw <- stats::rnbinom(length(j), size = 100, mu = mu)
    m[i, j] <- m[j, i] <- draw
  }
  dimnames(m) <- list(as.character(grid), as.character(grid))
  m
}

.e_parse <- function(x) {
  if (length(x) == 0L || is.na(x) || !nzchar(x)) return(numeric())
  as.numeric(strsplit(x, ";", fixed = TRUE)[[1L]])
}
.e_ops <- function(type = character(), from = numeric(), to = numeric()) {
  data.frame(operation = type, from_bp = from, to_bp = to)
}
.e_truth_ops <- function(w) {
  a <- .e_parse(w$internal_A_bp)
  b <- .e_parse(w$internal_B_bp)
  shifted <- w$truth_class %in% c("shift", "complex")
  from <- if (shifted) a[1L] else numeric()
  to <- if (shifted) b[1L] else numeric()
  lost <- setdiff(a, c(b, from))
  gained <- setdiff(b, c(a, to))
  rbind(.e_ops(rep("shift", length(from)), from, to),
        .e_ops(rep("loss", length(lost)), lost, rep(NA_real_, length(lost))),
        .e_ops(rep("gain", length(gained)), rep(NA_real_, length(gained)), gained))
}
.e_call_ops <- function(b) {
  shift <- b[b$role == "shift_before", , drop = FALSE]
  lost <- b$position[b$role == "lost"]
  gained <- b$position[b$role == "gained"]
  unresolved <- b[b$role %in% c("unresolved_before", "unresolved_after"), , drop = FALSE]
  rbind(.e_ops(rep("shift", nrow(shift)), shift$position, shift$position + shift$shift_bp),
        .e_ops(rep("loss", length(lost)), lost, rep(NA_real_, length(lost))),
        .e_ops(rep("gain", length(gained)), rep(NA_real_, length(gained)), gained),
        .e_ops(unresolved$role,
            ifelse(unresolved$role == "unresolved_before", unresolved$position, NA_real_),
            ifelse(unresolved$role == "unresolved_after", unresolved$position, NA_real_)))
}
.e_keys <- function(x) {
  if (nrow(x)) paste(x$operation, x$from_bp, x$to_bp, sep = ":") else character()
}

.b_recovery <- function(g, d, case, condition, method) {
  result <- .b_windows(g, d$windows, case, condition, method)
  win <- result$windows
  ev <- result$events
  b <- g$boundaries
  packet <- setNames(lapply(ev$event_id, function(id)
    .e_keys(.e_call_ops(b[b$event_id == id, , drop = FALSE]))), ev$event_id)
  win$evaluable <- vapply(seq_len(nrow(win)), function(i) {
    p <- unique(c(.e_parse(win$internal_A_bp[i]), .e_parse(win$internal_B_bp[i])))
    if (is.null(g$evidence)) all(.b_interiors(p, g$coverage)) else
      all(p %in% g$evidence$position[g$evidence$evaluated])
  }, logical(1))
  win$truth_operations <- win$recovered_operations <- integer(nrow(win))
  win$all_operations_in_one_correct_event <- win$exact_event_recovery <- logical(nrow(win))
  detail <- list()
  for (i in seq_len(nrow(win))) {
    truth <- .e_truth_ops(win[i, , drop = FALSE])
    target <- .e_keys(truth)
    ids <- which(ev$assigned_window == win$window_id[i])
    hits <- if (length(ids)) unique(unlist(packet[ids], use.names = FALSE)) else character()
    win$truth_operations[i] <- length(target)
    win$recovered_operations[i] <- sum(target %in% hits)
    if (length(target)) {
      candidates <- ids[ev$region_type[ids] == win$truth_class[i]]
      win$all_operations_in_one_correct_event[i] <-
        any(vapply(packet[candidates], function(k) all(target %in% k), logical(1)))
      win$exact_event_recovery[i] <- length(ids) == 1L && length(candidates) == 1L &&
        setequal(packet[[candidates]], target)
      detail[[length(detail) + 1L]] <- data.frame(
        case = case, condition = condition, method = method, window = win$window_id[i],
        truth_class = win$truth_class[i], truth, recovered_any_event = target %in% hits)
    } else {
      win$exact_event_recovery[i] <- win$evaluable[i] && !length(ids)
    }
  }
  list(windows = win, events = ev, operations = do.call(rbind, detail))
}


run_insulation_tadcompare <- function(
    root = "D:/TADmorphconstruct",
    code_dir = file.path(root, "insulation_vs_TADCompare"),
    tgif_dir = file.path(code_dir, "TGIF_reference"),
    run_public = TRUE,
    run_synthetic = TRUE,
    public_pairs = combn(1:4, 2, simplify = FALSE),
    public_noise = c(0.1, 0.2, 0.3, 0.4),
    synthetic_replicates = 8L,
    save_synthetic_matrices = FALSE,
    make_plots = TRUE,
    seed = 2026L
) {
  stopifnot(run_public || run_synthetic, length(seed) == 1L, is.finite(seed),
            seed == as.integer(seed), seed > 0 && seed < 1000000)
  packages <- c("TADCompare", "SpectralTAD", "HiCcompare", if (make_plots) "ggplot2")
  available <- vapply(packages, requireNamespace, logical(1), quietly = TRUE)
  if (any(!available)) stop("Install required packages: ", paste(packages[!available], collapse = ", "))
  pipeline_file <- file.path(code_dir, "pipeline.r")
  pipeline <- new.env(parent = globalenv())
  sys.source(pipeline_file, envir = pipeline)
  api <- c("CallTADs", ".SharedDomains", ".InsulationGeometry")
  if (!all(vapply(api, exists, logical(1), envir = pipeline, inherits = FALSE, mode = "function"))) {
    stop("Expected pipeline.r with the insulation module in code_dir.")
  }
  if (run_public) {
    if (!length(public_pairs) || !length(public_noise) || anyNA(public_noise) ||
        any(public_noise < 0 | public_noise > 1) ||
        !all(vapply(public_pairs, function(p) length(p) == 2L && !anyNA(p) &&
                      all(p %in% 1:4) && p[1L] != p[2L], logical(1)))) {
      stop("public_pairs must contain pairs of distinct task numbers 1 to 4.")
    }
    official <- .b_read_tgif(tgif_dir)
  }
  if (run_synthetic && (length(synthetic_replicates) != 1L ||
      !is.finite(synthetic_replicates) || synthetic_replicates < 1 ||
      synthetic_replicates != as.integer(synthetic_replicates))) {
    stop("synthetic_replicates must be a positive integer.")
  }

  out <- file.path(root, "results", paste0(
    "insulation_vs_TADCompare_", format(Sys.time(), "%Y%m%d_%H%M%S")
  ))
  if (!dir.create(out, recursive = TRUE) && !dir.exists(out)) stop("Cannot create ", out)
  settings <- c(
    "01 public: author-supplied 40 kb bins and binary boundary truths, newly simulated counts.",
    "Negative binomial size 100; mean 28 or 4 times (distance_bins + 1)^-0.69; add 2 to selected means.",
    "02 synthetic: 50 kb, prespecified fusion, separation, shift, complex, and unchanged windows.",
    "The complex truth is a shift from relative bin 30 to 34 plus loss at bin 65.",
    "Unchanged windows have the same expected contacts in A and B and independent count draws.",
    "Only the 1D modules are evaluated. No .hic conversion, 3D testing or cCRE annotation.",
    "TADmorph3D uses insulation widths 4 and 8, strength >= 0.55, between-map contrast >= 0.35 and minimum flank sum 30.",
    "TADCompare settings: z_thresh = 2, window_size = 15 bins, gap_thresh = 0.2.",
    "Full input: coordinate grid excluding the first bin. Use this as the primary analysis.",
    "Joint evaluable: insulation scorable and finite TADCompare score.",
    "Baseline shared mask: shared original SpectralTAD coverage and finite TADCompare score, as in the previous benchmark.",
    "Resimulation seeds for TGIF are keyed to the four published noise values, independent of which noise levels are selected.",
    "Boundary metrics use one-to-one site matches without class labels. Shift contributes the before and after coordinates.",
    "Event metrics use preassigned evaluation windows. A uniquely placed, single correctly classified event is a true positive.",
    "Multiple predictions per window enter the multiple_calls column and individual predictions count toward class FP.",
    "Unassigned predicted events count toward class FP and appear in the event list.",
    "Strict event recovery requires a single correctly labeled event containing all truth operations and no extra operations.",
    "TADCompare is compared at the boundary-coordinate level. Event recovery is reported only for TADmorph3D.",
    paste("Public inputs:", normalizePath(tgif_dir, winslash = "/", mustWork = FALSE)),
    "TGIF source: https://doi.org/10.5281/zenodo.14590725 ; model: https://doi.org/10.1101/gr.279930.124",
    paste("Seed:", seed), paste("pipeline.r MD5:", unname(tools::md5sum(pipeline_file))),
    paste("Package versions:", paste(packages, vapply(packages, function(x)
      as.character(utils::packageVersion(x)), ""), collapse = ", "))
  )
  writeLines(settings, file.path(out, "00_readme.txt"))

  all_detection <- list()
  all_windows <- list()
  all_events <- list()
  all_operations <- list()
  save_pair <- function(calls, truth, grid, res, tag, source, condition) {
    where <- file.path(out, tag)
    dir.create(where, showWarnings = FALSE)
    .b_write(calls$morph$events, file.path(where, "TADmorph3D_events.tsv"))
    .b_write(calls$morph$boundaries, file.path(where, "TADmorph3D_boundaries.tsv"))
    .b_write(calls$tc_calls, file.path(where, "TADCompare_boundaries.tsv"))
    .b_write(calls$morph$evidence, file.path(where, "TADmorph3D_insulation.tsv"))
    .b_write(data.frame(position_bp = truth), file.path(where, "differential_boundary_truth.tsv"))
    ans <- .b_detection(calls, truth, grid, res, tag, source, condition)
    .b_write(ans, file.path(where, "boundary_metrics.tsv"))
    ans
  }

  if (run_public) {
    res <- official$resolution
    for (noise in sort(unique(public_noise))) {
      condition <- paste0("tgif_noise_", noise)
      noise_index <- match(noise, c(.1, .2, .3, .4))
      if (is.na(noise_index)) stop("Use TGIF noise values 0.1, 0.2, 0.3, and 0.4.")
      # Use the same matrix for a task across pairs at each noise level.
      task_ids <- sort(unique(as.integer(unlist(public_pairs))))
      maps <- setNames(lapply(task_ids, function(task) {
        limits <- official$grid[official$truth[, task] == 1L]
        .b_tgif_counts(official$grid, limits, noise, seed + noise_index * 20L + task)
      }), task_ids)
      for (pair in public_pairs) {
        tag <- paste0("01_", condition, "_task", pair[1L], "_vs_task", pair[2L])
        message(tag)
        truth <- official$grid[xor(official$truth[, pair[1L]] == 1L,
                                   official$truth[, pair[2L]] == 1L)]
        calls <- .b_call(pipeline, maps[[as.character(pair[1L])]],
                         maps[[as.character(pair[2L])]], official$grid, res, official$chr, seed)
        all_detection[[tag]] <- save_pair(calls, truth, official$grid, res,
                                          tag, "TGIF_truth_resimulation", condition)
      }
      rm(maps)
    }
  }

  if (run_synthetic) {
    res <- 50000L
    conditions <- data.frame(condition = c("baseline", "low_depth_weak_domains"),
                             depth = c(1, 0.35), noise = c(0.1, 0.45))
    for (i in seq_len(synthetic_replicates)) {
      design <- .b_design(res, seed + i)
      for (j in seq_len(nrow(conditions))) {
        condition <- conditions$condition[j]
        tag <- sprintf("02_%s_rep%02d", condition, i)
        message(tag)
        where <- file.path(out, tag)
        dir.create(where, showWarnings = FALSE)
        .b_write(design$windows, file.path(where, "event_truth.tsv"))
        a_seed <- seed + 1000L + i * 10L + 2L * j
        a <- .b_simulate(design$grid, design$bounds_a,
                          conditions$depth[j], conditions$noise[j], a_seed)
        b <- .b_simulate(design$grid, design$bounds_b,
                          conditions$depth[j], conditions$noise[j], a_seed + 1L)
        if (save_synthetic_matrices) {
          saveRDS(list(A = a, B = b, truth = design, resolution = res,
                       seeds = c(A = a_seed, B = a_seed + 1L)),
                  file.path(where, "simulated_pair.rds"))
        }
        calls <- .b_call(pipeline, a, b, design$grid, res, "chrSynthetic", seed)
        truth <- .b_set(c(setdiff(design$bounds_a, design$bounds_b),
                          setdiff(design$bounds_b, design$bounds_a)))
        all_detection[[tag]] <- save_pair(calls, truth, design$grid, res,
                                          tag, "four_class_simulation", condition)
        result <- .b_recovery(calls$morph, design, tag, condition, "insulation")
        all_windows[[tag]] <- result$windows
        all_events[[tag]] <- result$events
        all_operations[[tag]] <- result$operations
      }
    }
  }
  detection <- do.call(rbind, all_detection)
  .b_write(detection, file.path(out, "03_boundary_metrics_by_pair.tsv"))
  totals <- stats::aggregate(cbind(tp, fp, fn, eligible_bins, truth_sites_evaluated, truth_sites_outside_mask) ~
                               source + condition + scope + method + tolerance_bins,
                             detection, sum)
  .b_write(.b_metrics(totals), file.path(out, "04_boundary_metrics_pooled.tsv"))
  if (run_synthetic) {
    windows <- do.call(rbind, all_windows)
    events <- do.call(rbind, all_events)
    result <- .b_event_summary(windows, events)
    .b_write(windows, file.path(out, "05_prespecified_window_predictions.tsv"))
    .b_write(events, file.path(out, "06_predicted_events_and_assignments.tsv"))
    .b_write(result$metrics, file.path(out, "07_event_class_metrics.tsv"))
    .b_write(result$confusion, file.path(out, "08_event_confusion_matrix_long.tsv"))
    .b_write(do.call(rbind, all_operations), file.path(out, "09_operation_recovery.tsv"))
    windows <- transform(windows, truth_windows = 1L, evaluable_windows = as.integer(evaluable),
      exact_recovered = as.integer(exact_event_recovery),
      same_event_all_ops = as.integer(all_operations_in_one_correct_event),
      false_change_in_null = as.integer(truth_class == "unchanged" & n_predictions > 0L))
    summary <- stats::aggregate(cbind(truth_windows, evaluable_windows, exact_recovered,
      same_event_all_ops, truth_operations, recovered_operations, false_change_in_null) ~
        condition + truth_class, windows, sum)
    .b_write(summary, file.path(out, "10_strict_event_recovery.tsv"))
  }
  if (make_plots) plot_insulation_tadcompare(out)
  message("Results: ", normalizePath(out, winslash = "/"))
  invisible(out)
}

plot_insulation_tadcompare <- function(
    results_dir,
    scope = c("full_input", "joint_evaluable", "baseline_shared_mask"),
    tolerance_bins = 0L
) {
  scope <- match.arg(scope)
  if (length(tolerance_bins) != 1L || !tolerance_bins %in% 0:2) {
    stop("tolerance_bins must be 0, 1, or 2.")
  }
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2 to plot.")
  d <- utils::read.delim(file.path(results_dir, "04_boundary_metrics_pooled.tsv"))
  d <- d[d$scope == scope & d$tolerance_bins == tolerance_bins, , drop = FALSE]
  if (!nrow(d)) stop("No boundary metrics for the requested scope and tolerance.")
  metric_levels <- c("Precision", "Recall", "F1")
  long <- do.call(rbind, lapply(tolower(metric_levels), function(k) {
    transform(d, metric = metric_levels[match(k, tolower(metric_levels))], value = d[[k]])
  }))
  long$metric <- factor(long$metric, levels = metric_levels)
  labels <- c(full_input = "Full-input evaluation",
              joint_evaluable = "Jointly evaluable bins",
              baseline_shared_mask = "Original shared-domain evaluation mask")
  methods <- c("TADmorph3D (insulation)" = "#236C84", TADCompare = "#BE6738")
  long$method <- factor(long$method, levels = names(methods))
  pct <- function(x) paste0(round(100 * x), "%")
  common_theme <- ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"),
      legend.position = "bottom", panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold"))
  suffix <- paste0(scope, "_tol", tolerance_bins, "bin")
  subtitle <- paste(labels[[scope]], "| One-to-one tolerance:", tolerance_bins, "bin(s)")
  files <- character()
  save_plot <- function(p, stem, width, height) {
    path <- file.path(results_dir, paste0(stem, "_", suffix))
    pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
    ggplot2::ggsave(paste0(path, ".pdf"), p, device = pdf_device,
      width = width, height = height, units = "in", bg = "white")
    ggplot2::ggsave(paste0(path, ".png"), p,
      width = width, height = height, units = "in", dpi = 300, bg = "white")
    files <<- c(files, paste0(path, c(".pdf", ".png")))
  }

  tg <- long[long$source == "TGIF_truth_resimulation", , drop = FALSE]
  if (nrow(tg)) {
    tg$noise_pct <- 100 * as.numeric(sub("^tgif_noise_", "", tg$condition))
    p <- ggplot2::ggplot(tg, ggplot2::aes(x = noise_pct, y = value,
             colour = method, shape = method, group = method)) +
      ggplot2::geom_point(size = 2.8, na.rm = TRUE) +
      ggplot2::geom_line(data = tg[duplicated(tg[c("method", "metric")]) |
        duplicated(tg[c("method", "metric")], fromLast = TRUE), , drop = FALSE],
        linewidth = 0.75, na.rm = TRUE) +
      ggplot2::facet_wrap(~ metric, nrow = 1) +
      ggplot2::scale_colour_manual(values = methods) +
      ggplot2::scale_shape_manual(values = c(16, 17)) +
      ggplot2::scale_x_continuous(breaks = sort(unique(tg$noise_pct)),
                                  labels = function(x) paste0(x, "%")) +
      ggplot2::scale_y_continuous(breaks = seq(0, 1, 0.25), labels = pct) +
      ggplot2::coord_cartesian(ylim = c(0, 1)) +
      ggplot2::labs(title = "Differential boundary detection on TGIF truth",
        subtitle = paste("40-kb resimulated matrices |", subtitle),
        x = "Noisy pixels", y = "Pooled metric", colour = NULL, shape = NULL) +
      common_theme
    save_plot(p, "Fig1_TGIF_boundary_detection", 9.3, 4.0)
  }

  conditions <- c(baseline = "Baseline", low_depth_weak_domains = "Low depth / weak domains")
  sy <- long[long$source == "four_class_simulation", , drop = FALSE]
  if (nrow(sy)) {
    sy$condition_label <- factor(conditions[sy$condition], levels = unname(conditions))
    p <- ggplot2::ggplot(sy, ggplot2::aes(x = condition_label, y = value, fill = method)) +
      ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.72), width = 0.64,
                        na.rm = TRUE) +
      ggplot2::facet_wrap(~ metric, nrow = 1) +
      ggplot2::scale_fill_manual(values = methods) +
      ggplot2::scale_y_continuous(breaks = seq(0, 1, 0.25), labels = pct) +
      ggplot2::coord_cartesian(ylim = c(0, 1)) +
      ggplot2::labs(title = "Boundary-coordinate recovery in the four-event simulations",
        subtitle = paste("50-kb simulations |", subtitle),
        x = NULL, y = "Pooled metric", fill = NULL) +
      common_theme +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 22, hjust = 1))
    save_plot(p, "Fig2_synthetic_boundary_detection", 9.3, 4.3)
  }

  strict_path <- file.path(results_dir, "10_strict_event_recovery.tsv")
  if (file.exists(strict_path)) {
    w <- utils::read.delim(strict_path)
    w$condition_label <- factor(conditions[w$condition], levels = unname(conditions))
    class_names <- c(fusion = "Fusion", separation = "Separation", shift = "Shift",
                     complex = "Complex", unchanged = "Unchanged")
    w$event <- factor(class_names[w$truth_class], levels = rev(unname(class_names)))
    w$rate <- w$exact_recovered / w$truth_windows
    w$label <- paste0(w$exact_recovered, "/", w$truth_windows)
    p <- ggplot2::ggplot(w, ggplot2::aes(x = rate, y = event)) +
      ggplot2::geom_col(width = 0.6, fill = methods[["TADmorph3D (insulation)"]]) +
      ggplot2::geom_text(ggplot2::aes(x = rate + 0.025, label = label), hjust = 0,
                         size = 3.4) +
      ggplot2::facet_wrap(~ condition_label, nrow = 1) +
      ggplot2::scale_x_continuous(breaks = seq(0, 1, 0.25), labels = pct) +
      ggplot2::coord_cartesian(xlim = c(0, 1.15)) +
      ggplot2::labs(title = "Strict event recovery by TADmorph3D",
        subtitle = "Insulation-supported mode | 50-kb simulations",
        x = "Exactly recovered windows / all truth windows", y = NULL,
        caption = "A true event requires its complete operation set and no extra calls in the window.") +
      common_theme
    # The event chart is independent of the coordinate evaluation filters.
    event_pdf <- file.path(results_dir, "Fig3_TADmorph3D_strict_event_recovery.pdf")
    event_png <- file.path(results_dir, "Fig3_TADmorph3D_strict_event_recovery.png")
    ggplot2::ggsave(event_pdf, p,
      device = if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf,
      width = 8.5, height = 4.1, bg = "white")
    ggplot2::ggsave(event_png, p, width = 8.5, height = 4.1, dpi = 300, bg = "white")
    files <- c(files, event_pdf, event_png)
  }
  invisible(files)
}
