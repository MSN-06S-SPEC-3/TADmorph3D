# GSE179542 pooled HCT116 control -> CTCF depletion.
# Source this file, then call run_GSE179542_validation().
# Requires the insulation-enabled TADmorph3D R package, strawr and TADCompare.

.gse_match <- function(a, b, tolerance_bp) {
  i <- j <- n <- 1L
  a <- sort(unique(a))
  b <- sort(unique(b))
  left <- right <- numeric(min(length(a), length(b)))
  while (i <= length(a) && j <= length(b)) {
    delta <- a[i] - b[j]
    if (abs(delta) <= tolerance_bp) {
      left[n] <- a[i]
      right[n] <- b[j]
      n <- n + 1L
      i <- i + 1L
      j <- j + 1L
    } else if (delta < 0) {
      i <- i + 1L
    } else {
      j <- j + 1L
    }
  }
  keep <- seq_len(n - 1L)
  data.frame(position_a_bp = left[keep], position_b_bp = right[keep])
}

.gse_matrix <- function(pixels, grid) {
  keys <- as.character(grid)
  out <- matrix(0, nrow = length(grid), ncol = length(grid), dimnames = list(keys, keys))
  i <- match(pixels$x, grid)
  j <- match(pixels$y, grid)
  if (anyNA(i) || anyNA(j)) stop("An extracted pixel is off the expected bin grid.")
  out[cbind(i, j)] <- pixels$counts
  out[cbind(j, i)] <- pixels$counts
  out
}

.gse_tc_output <- function(result, grid) {
  frame <- as.data.frame(result$TAD_Frame)
  scores <- as.data.frame(result$Boundary_Scores)
  if (!all(c("Boundary", "Differential", "Type") %in% names(frame)) ||
      !all(c("Boundary", "Gap_Score") %in% names(scores))) {
    stop("Unexpected TADCompare output columns.")
  }
  number <- function(x) suppressWarnings(as.numeric(as.character(x)))
  valid <- number(scores$Boundary[is.finite(number(scores$Gap_Score))])
  if (!length(valid) || any(!valid %in% grid)) stop("Missing or off-grid finite TADCompare scores.")
  flag <- tolower(trimws(as.character(frame$Differential))) %in% c("differential", "shifted") |
    tolower(trimws(as.character(frame$Type))) %in% "shifted"
  positions <- number(frame$Boundary)
  calls <- frame[flag & positions %in% intersect(valid, grid[-1L]), , drop = FALSE]
  calls$position_bp <- number(calls$Boundary)
  list(calls = calls, scores = scores)
}

run_GSE179542_validation <- function(
    root = "D:/GSE",
    chromosomes = "chr8",
    resolution = 50000L,
    include_zeros = FALSE,
    run_tadcompare = TRUE,
    anno_bed = NULL,
    seed = 2026L
) {
  required <- c("TADmorph3D", "strawr", if (run_tadcompare) "TADCompare")
  missing <- required[!vapply(required, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))]
  if (length(missing)) stop("Install required packages first: ", paste(missing, collapse = ", "))
  if (length(resolution) != 1L || !is.finite(resolution) || resolution < 1 || resolution %% 1) {
    stop("Choose a positive integer resolution in base pairs.")
  }
  if (!length(chromosomes) || anyNA(chromosomes)) stop("Select at least one named chromosome.")
  input <- file.path(root, c("GSE179542_Con_HiC.combined.hic",
                             "GSE179542_IAA_HiC.combined.hic"))
  if (!all(file.exists(input))) stop("Missing input: ", paste(input[!file.exists(input)], collapse = ", "))
  available <- lapply(input, strawr::readHicBpResolutions)
  common_res <- sort(intersect(as.numeric(available[[1L]]), as.numeric(available[[2L]])))
  message("Common BP resolutions: ", paste(common_res, collapse = ", "))
  if (!resolution %in% common_res) {
    stop("Requested resolution ", resolution, " is not in both files. See common resolutions above.")
  }
  if (!is.null(anno_bed) && !file.exists(anno_bed)) stop("Annotation file does not exist: ", anno_bed)
  run <- TADmorph3D::RunTADmorph3D
  if (!"boundary_evidence" %in% names(formals(run))) stop("Install the insulation-enabled TADmorph3D package.")
  get_info <- utils::getFromNamespace(".GetChromosomeInfo", "TADmorph3D")
  normalize_chr <- utils::getFromNamespace(".NormalizeChromosomeLabels", "TADmorph3D")
  extract <- utils::getFromNamespace("ExtractHiC", "TADmorph3D")
  h <- lapply(input, get_info)
  chr1 <- unique(normalize_chr(as.character(chromosomes), h[[1L]]$chr))
  chr2 <- normalize_chr(chr1, h[[2L]]$chr)
  chr_len <- h[[1L]]$length[match(chr1, h[[1L]]$chr)]
  chr_len_b <- h[[2L]]$length[match(chr2, h[[2L]]$chr)]
  invalid <- is.na(chr_len) | is.na(chr_len_b) | chr_len != chr_len_b |
    tolower(chr1) %in% c("all", "chrall")
  if (any(invalid)) stop("Absent, incompatible or invalid chromosome(s): ", paste(chr1[invalid], collapse = ", "))

  parent <- file.path(root, "results")
  dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  out <- tempfile(paste0("GSE179542_", resolution, "bp_", format(Sys.time(), "%Y%m%d_%H%M%S"), "_"),
                  tmpdir = parent)
  if (!dir.create(out)) stop("Cannot create output directory: ", out)
  write_tsv <- function(x, path) utils::write.table(
    x, path, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
  read_tsv <- function(path) utils::read.delim(path, check.names = FALSE)
  writeLines(c(
    "GSE179542. HCT116 pooled Hi-C maps, hg19.",
    paste("Sample 1 control:", input[1L]), paste("Sample 2 CTCF depletion:", input[2L]),
    paste("Resolution (bp):", resolution), paste("Chromosomes:", paste(chr1, collapse = ", ")),
    paste("One-sided pixels enabled:", include_zeros), paste("Seed:", seed),
    "Normalization at extraction: NONE.",
    "TADmorph3D 3D correction: chromosome- and distance-stratified BH.",
    "TADCompare native calls include Strength Change.",
    "Coordinate overlap is descriptive. The pooled maps provide no known differential-boundary truth.",
    "Each method runs on its native candidate set. Agreement is scored on deduplicated full-grid coordinates excluding the first bin.",
    paste("Package versions:", paste(required, vapply(required, function(p)
      as.character(utils::packageVersion(p)), character(1)), collapse = ", "))
  ), file.path(out, "00_run_settings.txt"))

  summaries <- classes <- agreements <- list()
  for (k in seq_along(chr1)) {
    chromosome <- chr1[[k]]
    message("Analyzing ", chromosome, " (", k, "/", length(chr1), ")")
    chr_dir <- file.path(out, chromosome)
    if (!dir.create(chr_dir)) stop("Cannot create: ", chr_dir)
    grid <- seq(0, chr_len[k] - 1, by = resolution)
    methods <- c(geometry_only = "TADmorph3D geometry_only", insulation = "TADmorph3D insulation")
    positions <- list()
    for (mode in names(methods)) {
      task_dir <- file.path(chr_dir, mode)
      method <- unname(methods[[mode]])
      set.seed(seed)
      run(hic1 = input[1L], hic2 = input[2L], outdir = task_dir,
          chromosomes = chromosome, resolution = resolution, norm = "NONE",
          boundary_evidence = mode, boundary_matching = "optimal",
          include_zeros = include_zeros, anno_bed = anno_bed, seed = seed,
          generate_plots = FALSE)
      status <- read_tsv(file.path(task_dir, "Chromosome_Analysis_Status.tsv"))
      stopifnot(nrow(status) == 1L)
      sites <- read_tsv(file.path(task_dir, "TADmorph3D_Changed_Boundaries.tsv"))
      events <- read_tsv(file.path(task_dir, "TADmorph3D_1D_Boundary_Events.tsv"))
      contacts <- read_tsv(file.path(task_dir, "TADmorph3D_3D_Differential_Interactions.tsv"))
      key <- paste(chromosome, mode)
      if (status$status_1d == "ok") positions[[method]] <- intersect(sites$position, grid[-1L])
      supported <- status$status_3d == "ok"
      assigned <- sum(!is.na(contacts$primary_event_id) & nzchar(contacts$primary_event_id))
      summaries[[key]] <- data.frame(
        chr = chromosome, method = method, status_1d = status$status_1d, status_3d = status$status_3d,
        called_boundaries = if (status$status_1d == "ok") length(positions[[method]]) else NA_integer_,
        geometry_events = if (status$status_1d == "ok") nrow(events) else NA_integer_,
        significant_cis_contacts = if (supported) nrow(contacts) else NA_integer_,
        contacts_assigned_to_events = if (supported && status$status_1d == "ok") assigned else NA_integer_
      )
      classes[[key]] <- data.frame(chr = chromosome, method = method,
        label = c("fusion", "separation", "shift", "complex"),
        count = if (status$status_1d == "ok") as.integer(table(factor(
          events$region_type, levels = c("fusion", "separation", "shift", "complex")))) else NA_integer_)
      gc(verbose = FALSE)
    }

    if (run_tadcompare) {
      method <- "TADCompare native"
      tc <- tryCatch({
        a <- .gse_matrix(extract(input[1L], chromosome, resolution, "NONE", chr_len[k]), grid)
        b <- .gse_matrix(extract(input[2L], chr2[k], resolution, "NONE", chr_len[k]), grid)
        set.seed(seed)
        .gse_tc_output(TADCompare::TADCompare(a, b, resolution = resolution,
          z_thresh = 2, window_size = 15, gap_thresh = 0.2), grid)
      }, error = function(e) e)
      if (exists("a", inherits = FALSE)) rm(a)
      if (exists("b", inherits = FALSE)) rm(b)
      if (inherits(tc, "error")) {
        msg <- conditionMessage(tc)
        writeLines(msg, file.path(chr_dir, "TADCompare_error.txt"))
        warning(chromosome, " TADCompare failed: ", msg, call. = FALSE)
      } else {
        write_tsv(tc$calls, file.path(chr_dir, "TADCompare_native_calls.tsv"))
        write_tsv(tc$scores, file.path(chr_dir, "TADCompare_boundary_scores.tsv"))
        positions[[method]] <- sort(unique(tc$calls$position_bp))
        type_rows <- unique(tc$calls[c("position_bp", "Type")])
        type_rows$Type[is.na(type_rows$Type) | !nzchar(type_rows$Type)] <- "Other / unavailable"
        type_groups <- split(type_rows$Type, type_rows$position_bp)
        tag <- vapply(type_groups, function(x) {
          x <- unique(as.character(x))
          if (length(x) == 1L) x else "Multiple types"
        }, character(1))
        t <- table(factor(tag, levels = unique(c("Merge", "Split", "Shifted", "Complex",
                                                "Strength Change", sort(unique(tag))))))
        classes[[paste(chromosome, "TADCompare")]] <- data.frame(chr = chromosome,
          method = method, label = names(t), count = as.integer(t))
      }
      good <- !inherits(tc, "error")
      summaries[[paste(chromosome, "TADCompare")]] <- data.frame(chr = chromosome,
        method = method, status_1d = if (good) "ok" else "failed", status_3d = "not_run",
        called_boundaries = if (good) length(positions[[method]]) else NA_integer_,
        geometry_events = NA_integer_, significant_cis_contacts = NA_integer_,
        contacts_assigned_to_events = NA_integer_)
      gc(verbose = FALSE)
    }

    if (length(positions) >= 2L) {
      paired <- combn(names(positions), 2, simplify = FALSE)
      for (pair in paired) {
        x <- positions[[pair[1L]]]
        y <- positions[[pair[2L]]]
        for (tol in 0:2) {
          m <- .gse_match(x, y, tol * resolution)
          n <- nrow(m)
          union <- length(x) + length(y) - n
          key <- paste(chromosome, paste(pair, collapse = " / "), tol)
          agreements[[key]] <- data.frame(chr = chromosome, method_a = pair[1L], method_b = pair[2L],
            tolerance_bins = tol, tolerance_bp = tol * resolution,
            calls_a = length(x), calls_b = length(y), matched_pairs = n,
            calls_only_a = length(x) - n, calls_only_b = length(y) - n,
            jaccard_style_agreement = if (union > 0L) n / union else NA_real_)
        }
      }
    }
    if (length(positions)) {
      figure <- file.path(chr_dir, "Boundary_calls_along_chromosome.pdf")
      grDevices::pdf(figure, width = 9.2, height = 3.4)
      tryCatch({
        graphics::par(mar = c(4, 12.5, 2.6, 1))
        graphics::plot(NA_real_, NA_real_, xlim = c(0, chr_len[k] / 1e6),
          ylim = c(0.5, length(positions) + 0.5), xlab = "Genomic position (Mb)", ylab = "",
          axes = FALSE, main = paste("GSE179542", chromosome, "| Control to CTCF depletion"))
        graphics::axis(1, las = 1)
        loc <- rev(seq_along(positions))
        graphics::axis(2, at = loc, labels = names(positions), las = 1, tick = FALSE, cex.axis = 0.82)
        graphics::abline(h = loc, col = "#E2E2E2")
        palette <- setNames(c("#587B8C", "#10666B", "#985229"),
          c("TADmorph3D geometry_only", "TADmorph3D insulation", "TADCompare native"))
        for (i in seq_along(positions)) {
          p <- positions[[i]] / 1e6
          graphics::segments(p, rep(loc[i] - 0.24, length(p)), p, rep(loc[i] + 0.24, length(p)),
            col = palette[[names(positions)[i]]], lwd = 1)
        }
      }, finally = grDevices::dev.off())
    }
    write_tsv(do.call(rbind, summaries), file.path(out, "01_method_summary.tsv"))
    write_tsv(do.call(rbind, classes), file.path(out, "02_call_types.tsv"))
    if (length(agreements)) write_tsv(do.call(rbind, agreements), file.path(out, "03_boundary_agreement.tsv"))
  }
  message("Results: ", normalizePath(out, winslash = "/"))
  invisible(out)
}
