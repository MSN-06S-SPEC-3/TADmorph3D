# Main-text figure for the GSE179542 pooled HCT116 example.
# A: chromosome tracks. B/C: local maps. D: pixel contrast. E/F: insulation and crossing links.
# Source this file after running run_GSE179542_validation().

.gse_fig_pixels <- function(path, chr, grid, hi, resolution) {
  region <- paste(chr, format(grid[1L], scientific = FALSE, trim = TRUE),
                  format(hi - 1, scientific = FALSE, trim = TRUE), sep = ":")
  m <- as.data.frame(strawr::straw("NONE", path, region, region, "BP", resolution))
  if (ncol(m) != 3L) stop("strawr did not return three pixel columns for ", region)
  names(m) <- c("x", "y", "count")
  low <- pmin(m$x, m$y)
  high <- pmax(m$x, m$y)
  keep <- is.finite(m$count) & m$count > 0 & low < high & low %in% grid & high %in% grid
  p <- data.frame(x = low[keep], y = high[keep], count = m$count[keep])
  if (anyDuplicated(p[c("x", "y")])) p <- stats::aggregate(count ~ x + y, p, sum)
  p
}

.gse_fig_heat <- function(pixels, grid, covered) {
  n <- length(grid)
  m <- matrix(0, n, n)
  keep <- pixels$x %in% covered & pixels$y %in% covered
  p <- pixels[keep, , drop = FALSE]
  denominator <- sum(p$count)
  if (denominator <= 0) stop("No off-diagonal contacts in the jointly covered plotting window.")
  i <- match(p$x, grid)
  j <- match(p$y, grid)
  raw <- matrix(0, n, n)
  raw[cbind(i, j)] <- p$count
  raw[cbind(j, i)] <- p$count
  value <- log2(1 + 1e6 * p$count / denominator)
  m[cbind(i, j)] <- value
  m[cbind(j, i)] <- value
  unavailable <- !grid %in% covered
  m[unavailable, ] <- NA_real_
  m[, unavailable] <- NA_real_
  diag(m) <- NA_real_
  list(matrix = m, raw = raw, denominator = denominator)
}

plot_GSE179542_aligned_scales <- function(
    root = "D:/GSE",
    run_dir = NULL,
    chromosome = "chr8",
    resolution = 50000L,
    event_id = NULL,
    boundary_bp = NULL,
    half_window_mb = 1.5,
    max_arcs = 30L,
    contrast_limit = 1,
    min_pooled_count = 10L,
    outdir = NULL
) {
  if (!requireNamespace("strawr", quietly = TRUE) ||
      !requireNamespace("TADmorph3D", quietly = TRUE)) {
    stop("Install strawr and the TADmorph3D package.")
  }
  if (length(chromosome) != 1L || is.na(chromosome) ||
      !grepl("^(chr)?([0-9]+|X|Y)$", chromosome, ignore.case = TRUE)) {
    stop("Specify one chromosome, for example chr8.")
  }
  scalar <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0
  if (!scalar(resolution) || resolution %% 1 || !scalar(half_window_mb) ||
      !scalar(max_arcs) || max_arcs %% 1) stop("Check resolution, half_window_mb and max_arcs.")
  if (!scalar(contrast_limit) || length(min_pooled_count) != 1L ||
      !is.finite(min_pooled_count) || min_pooled_count < 0 || min_pooled_count %% 1) {
    stop("Provide a positive contrast_limit and nonnegative integer min_pooled_count.")
  }
  half_bins <- as.integer(ceiling(half_window_mb * 1e6 / resolution))
  if (half_bins < 3L) stop("Use a window containing at least three bins on each side.")
  chr_short <- sub("^chr", "", chromosome, ignore.case = TRUE)
  find_chr_dir <- function(path) {
    dirs <- list.dirs(path, full.names = TRUE, recursive = FALSE)
    dirs <- dirs[tolower(sub("^chr", "", basename(dirs), ignore.case = TRUE)) == tolower(chr_short)]
    valid <- file.exists(file.path(dirs, "insulation", "TADmorph3D_Changed_Boundaries.tsv"))
    dirs[valid]
  }
  if (is.null(run_dir)) {
    choices <- list.dirs(file.path(root, "results"), full.names = TRUE, recursive = FALSE)
    choices <- choices[startsWith(basename(choices), paste0("GSE179542_", resolution, "bp_"))]
    choices <- sort(choices, decreasing = TRUE)
    choices <- choices[vapply(choices, function(p) length(find_chr_dir(p)) == 1L, logical(1))]
    if (!length(choices)) stop("No completed run found. Set run_dir to the folder returned by validation.")
    run_dir <- choices[1L]
  }
  paths <- find_chr_dir(run_dir)
  if (length(paths) != 1L) stop("Cannot identify one chromosome directory under: ", run_dir)
  chr_dir <- paths[[1L]]
  ins <- file.path(chr_dir, "insulation")
  config <- file.path(run_dir, "00_run_settings.txt")
  if (file.exists(config)) {
    r <- grep("^Resolution \\(bp\\):", readLines(config, warn = FALSE), value = TRUE)
    if (length(r) && !resolution %in% as.numeric(sub("^[^:]+:[[:space:]]*", "", r))) {
      stop("resolution differs from the validation run.")
    }
  }
  read_table <- function(path, fields) {
    if (!file.exists(path)) stop("Missing validation output: ", path)
    tab <- utils::read.delim(path, check.names = FALSE, colClasses = NA)
    if (!all(fields %in% names(tab))) stop("Missing required columns in ", path)
    tab
  }
  write_tsv <- function(x, name) utils::write.table(x, file.path(outdir, name), sep = "\t",
    quote = FALSE, row.names = FALSE, na = "NA")
  status <- read_table(file.path(ins, "Chromosome_Analysis_Status.tsv"), c("chr", "length_bp", "status_1d", "status_3d"))
  if (nrow(status) != 1L || status$status_1d != "ok") stop("The selected insulation run has no valid 1D result.")
  chr_len <- status$length_bp[[1L]]
  ev <- read_table(file.path(ins, "TADmorph3D_1D_Boundary_Events.tsv"), c("event_id", "region_type", "start", "end"))
  sites <- read_table(file.path(ins, "TADmorph3D_Changed_Boundaries.tsv"), c("event_id", "boundary_id", "role", "position"))
  sig <- read_table(file.path(ins, "TADmorph3D_3D_Differential_Interactions.tsv"),
    c("interaction_id", "x", "y", "log2FC", "p_adj_chr_distance", "primary_event_id"))
  links <- read_table(file.path(ins, "TADmorph3D_Boundary_Interaction_Links.tsv"),
    c("boundary_id", "event_id", "interaction_id", "crosses_boundary"))
  evidence <- read_table(file.path(ins, "TADmorph3D_Boundary_Insulation.tsv"),
    c("position", "score_sample1", "score_sample2"))

  fuse <- sites[sites$event_id %in% ev$event_id[ev$region_type == "fusion"] &
                  sites$role == "lost", , drop = FALSE]
  if (!is.null(event_id)) fuse <- fuse[fuse$event_id %in% event_id, , drop = FALSE]
  if (!is.null(boundary_bp)) fuse <- fuse[fuse$position %in% boundary_bp, , drop = FALSE]
  if (!nrow(fuse)) stop("No lost boundary of a fusion event matches the selection.")
  fuse$window_start_bp <- pmax(0, fuse$position - half_bins * resolution)
  fuse$window_end_bp <- pmin(chr_len, fuse$position + half_bins * resolution)
  fuse$score_control <- evidence$score_sample1[match(fuse$position, evidence$position)]
  fuse$score_depletion <- evidence$score_sample2[match(fuse$position, evidence$position)]
  fuse$insulation_drop_log2 <- fuse$score_control - fuse$score_depletion

  crossing <- function(site) {
    ids <- unique(links$interaction_id[links$boundary_id %in% site$boundary_id &
      links$event_id %in% site$event_id & links$crosses_boundary %in% TRUE])
    all <- sig[match(ids, sig$interaction_id, nomatch = 0L), , drop = FALSE]
    all$primary_for_event <- all$primary_event_id %in% site$event_id
    all$in_window <- all$x >= site$window_start_bp & all$y < site$window_end_bp
    all
  }
  all_cross <- lapply(seq_len(nrow(fuse)), function(i) crossing(fuse[i, , drop = FALSE]))
  fuse$n_crossing_total <- lengths(lapply(all_cross, function(x) x$interaction_id))
  fuse$n_crossing_local <- vapply(all_cross, function(x) sum(x$in_window), integer(1))
  fuse$n_crossing_local_primary <- vapply(all_cross, function(x) sum(x$in_window & x$primary_for_event), integer(1))
  # Deterministic case selection. Rank only candidates from fusion events.
  ids <- order(-fuse$n_crossing_local_primary, -fuse$n_crossing_local,
               -fuse$insulation_drop_log2, fuse$position, fuse$event_id, na.last = TRUE)
  i <- ids[[1L]]
  site <- fuse[i, , drop = FALSE]
  interactions <- all_cross[[i]]
  local <- which(interactions$in_window)
  local <- local[order(!interactions$primary_for_event[local],
                       interactions$p_adj_chr_distance[local],
                       -abs(interactions$log2FC[local]), interactions$interaction_id[local])]
  interactions$plotted <- seq_len(nrow(interactions)) %in% head(local, max_arcs)
  shown <- interactions[interactions$plotted, , drop = FALSE]

  input <- file.path(root, c("GSE179542_Con_HiC.combined.hic", "GSE179542_IAA_HiC.combined.hic"))
  if (!all(file.exists(input))) stop("Missing Hi-C inputs: ", paste(input[!file.exists(input)], collapse = ", "))
  get_info <- utils::getFromNamespace(".GetChromosomeInfo", "TADmorph3D")
  normalize <- utils::getFromNamespace(".NormalizeChromosomeLabels", "TADmorph3D")
  input_chr <- vapply(input, function(path) {
    h <- get_info(path)
    key <- normalize(chromosome, h$chr)
    if (!key %in% h$chr || h$length[match(key, h$chr)] != chr_len) stop("The .hic header does not match validation results.")
    key
  }, character(1), USE.NAMES = FALSE)
  lo <- site$window_start_bp
  hi <- site$window_end_bp
  grid <- seq(lo, hi - 1, by = resolution)
  pixels <- Map(.gse_fig_pixels, input, input_chr, MoreArgs = list(grid = grid, hi = hi, resolution = resolution))
  covered <- Reduce(intersect, lapply(pixels, function(x) unique(c(x$x, x$y))))
  heat <- lapply(pixels, .gse_fig_heat, grid = grid, covered = covered)
  # Subtract the two log2(1 + CPM) maps. With the same mask and coordinates
  # this is the signed log2 ratio of descriptive normalized pixel intensities.
  pixel_contrast <- heat[[2L]]$matrix - heat[[1L]]$matrix
  pooled_counts <- heat[[1L]]$raw + heat[[2L]]$raw
  pixel_contrast[pooled_counts < min_pooled_count] <- NA_real_
  upper <- upper.tri(pixel_contrast)
  n_show <- sum(is.finite(pixel_contrast[upper]))
  if (!n_show) stop("No pixels meet the display mask. Check coverage or lower min_pooled_count.")
  n_clipped <- sum(abs(pixel_contrast[upper]) > contrast_limit, na.rm = TRUE)
  profiles <- evidence[evidence$position >= lo & evidence$position < hi, , drop = FALSE]
  profiles <- profiles[order(profiles$position), , drop = FALSE]
  # Derive one shared color scale from positive values in both matrices.
  values <- unlist(lapply(heat, function(x) x$matrix[is.finite(x$matrix) & x$matrix > 0]))
  cap <- unname(stats::quantile(values, 0.99))
  colors <- grDevices::colorRampPalette(c("#FFFFFF", "#FEE6CE", "#F47D4A", "#8B1630"))(100L)
  contrast_colors <- grDevices::colorRampPalette(c("#225991", "#F8F8F8", "#A82B42"))(101L)
  raw_pos <- function(p, key) {
    if (!file.exists(p)) return(NULL)
    d <- read_table(p, key)[[key]]
    sort(unique(d[is.finite(d) & d > 0 & d < chr_len]))
  }
  tracks <- list(
    "Geometry only" = raw_pos(file.path(chr_dir, "geometry_only", "TADmorph3D_Changed_Boundaries.tsv"), "position"),
    "Insulation" = sort(unique(sites$position[sites$position > 0 & sites$position < chr_len])),
    "TADCompare" = raw_pos(file.path(chr_dir, "TADCompare_native_calls.tsv"), "position_bp")
  )
  tracks <- tracks[!vapply(tracks, is.null, logical(1))]
  if (is.null(outdir)) {
    safe_id <- gsub("[^A-Za-z0-9_-]", "_", site$event_id)
    locus_bp <- format(site$position, scientific = FALSE, trim = TRUE)
    outdir <- file.path(chr_dir, paste0("main_figure_aligned_scales_", safe_id, "_", locus_bp))
  }
  if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)
  if (!dir.exists(outdir)) stop("Cannot create figure directory: ", outdir)
  write_tsv(fuse[ids, ], "01_ranked_fusion_boundaries.tsv")
  write_tsv(site, "02_selected_site.tsv")
  write_tsv(interactions, "03_event_crossing_contacts.tsv")
  write_tsv(profiles, "05_local_insulation_profile.tsv")
  xy <- which(upper & is.finite(pixel_contrast), arr.ind = TRUE)
  write_tsv(data.frame(x_bp = grid[xy[, 1L]], y_bp = grid[xy[, 2L]],
    contrast_log2 = pixel_contrast[xy], pooled_raw_count = pooled_counts[xy],
    color_clipped = abs(pixel_contrast[xy]) > contrast_limit),
    "06_displayed_pixel_contrast.tsv")
  writeLines(c(paste("Validation run:", normalizePath(run_dir, winslash = "/")),
    paste("Event:", site$event_id), paste("Boundary (bp):", site$position),
    paste("Displayed window (bp):", lo, hi), paste("Resolution:", resolution),
    paste("Jointly covered bins:", length(covered)),
    paste("Local off-diagonal count totals, control and depletion:", heat[[1]]$denominator, heat[[2]]$denominator),
    paste("Shared color upper limit:", signif(cap, 6)),
    "Heatmaps show log2(1 + counts per million within the local, jointly covered window).",
    "The diagonal and bins without common coverage are gray.",
    "Contrast is depletion minus control on the log2(1 + local CPM) scale.",
    "B-F use the same genomic limits and ticks. A shows the whole chromosome.",
    "The B/C color scale shows absolute local CPM after log transformation.",
    "The D color scale is centered at zero. Its endpoint labels mark clipped values.",
    "Gray pixels denote the diagonal, excluded bins or below-mask pooled counts.",
    paste("Difference-map minimum pooled raw count:", min_pooled_count),
    paste("Difference-map symmetric color limit:", contrast_limit),
    paste("Distinct off-diagonal pixels displayed / clipped:", n_show, "/", n_clipped),
    "The insulation profile uses the original chromosome-level scores.",
    "Arcs represent significant contacts already assigned a crossing link at this boundary by TADmorph3D.",
    "Primary assignment determines solid versus dashed arcs. Plot ranking uses assignment, adjusted P value and absolute log2FC.",
    "The local heatmap is descriptive. Arc significance comes from the original chromosome-level analysis."
  ), file.path(outdir, "04_figure_settings.txt"))

  mb <- 1e6
  focal <- site$position / mb
  lim <- c(lo, hi) / mb
  tick_inner <- focal + c(-1, 0, 1)
  tick_inner <- tick_inner[tick_inner > lim[1L] & tick_inner < lim[2L]]
  # Suppress almost coincident labels for a locus close to a chromosome end.
  tick_inner <- tick_inner[pmin(tick_inner - lim[1L], lim[2L] - tick_inner) >= diff(lim) * 0.10]
  local_ticks <- sort(unique(c(lim, tick_inner)))
  local_labels <- formatC(local_ticks, digits = 2, format = "f")
  boundary_color <- "#B01D42"
  names_color <- c("Geometry only" = "#587B8C", "Insulation" = "#10666B", "TADCompare" = "#985229")
  increase <- "#A33232"
  decrease <- "#235B86"

  draw <- function() {
    graphics::layout(rbind(c(1,1,1,1,1,1,1), c(2,2,3,3,4,4,5), c(6,6,6,7,7,7,0)),
      widths = c(rep(1, 6), 0.78), heights = c(0.78, 2.43, 1.18))
    graphics::par(mar = c(3.0, 8.4, 2.3, 1.1), xaxs = "i", yaxs = "i")
    y <- rev(seq_along(tracks))
    graphics::plot(NA, xlim = c(0, chr_len / mb), ylim = c(0.45, length(y) + 0.6),
      xlab = "", ylab = "", axes = FALSE, xaxs = "i")
    graphics::rect(lim[1], 0.45, lim[2], length(y) + 0.6, col = "#F7D5DF", border = NA)
    graphics::axis(1, cex.axis = 0.84)
    graphics::axis(2, at = y, labels = names(tracks), las = 1, tick = FALSE, cex.axis = 0.82)
    graphics::mtext("A  Differential boundary calls along the chromosome (Mb)", 3, line = 0.6, adj = 0, font = 2)
    for (i in seq_along(tracks)) {
      p <- tracks[[i]] / mb
      if (length(p)) graphics::segments(p, y[i] - 0.28, p, y[i] + 0.28,
                                       col = names_color[[names(tracks)[i]]], lwd = 0.7)
    }
    graphics::abline(v = focal, col = boundary_color, lty = 2)
    graphics::mtext(sprintf("Inset window %.2f to %.2f Mb", lim[1L], lim[2L]),
      side = 3, line = 0.6, adj = 1, cex = 0.75, col = "#555555")

    plot_heat <- function(v, label, subtitle, palette, limits, add_contacts = FALSE) {
      graphics::par(mar = c(3.1, 3.26, 2.8, 0.52), pty = "s", xaxs = "i", yaxs = "i")
      v[v < limits[1]] <- limits[1]
      v[v > limits[2]] <- limits[2]
      graphics::plot(NA, xlim = lim, ylim = lim, asp = 1, axes = FALSE, xlab = "", ylab = "")
      graphics::rect(lim[1], lim[1], lim[2], lim[2], col = "#E1E1E1", border = NA)
      edges <- c(grid, hi) / mb
      graphics::image(edges, edges, v, zlim = limits, col = palette, add = TRUE, useRaster = TRUE)
      graphics::abline(v = focal, h = focal, col = "#39282E", lty = 2, lwd = 1.1)
      if (add_contacts && nrow(shown)) {
        x <- (shown$x + resolution / 2) / mb
        y <- (shown$y + resolution / 2) / mb
        graphics::points(x, y, pch = 21, bg = NA, col = "#101010", cex = 0.82, lwd = 1.05)
      }
      graphics::axis(1, at = local_ticks, labels = local_labels, cex.axis = 0.75)
      graphics::axis(2, at = local_ticks, labels = local_labels, las = 1, cex.axis = 0.75)
      graphics::mtext("Genomic position (Mb)", 1, line = 2, cex = 0.73)
      graphics::mtext(label, 3, line = 1.35, adj = 0, font = 2)
      graphics::mtext(subtitle, 3, line = 0.12, adj = 0, cex = 0.72)
    }
    plot_heat(heat[[1L]]$matrix, "B  Control", sprintf("Insulation at boundary: %.2f", site$score_control),
              colors, c(0, cap))
    plot_heat(heat[[2L]]$matrix, "C  CTCF depletion", sprintf("Insulation at boundary: %.2f", site$score_depletion),
              colors, c(0, cap))
    plot_heat(pixel_contrast, "D  Depletion / control", "Circles mark the contacts in panel F",
              contrast_colors, c(-contrast_limit, contrast_limit), add_contacts = TRUE)

    graphics::par(mar = c(2.0, 0.1, 2.1, 1.0), pty = "m")
    graphics::plot.new()
    graphics::plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")
    key <- function(y1, y2, colors, labels, title) {
      breaks <- seq(y1, y2, length.out = length(colors) + 1L)
      graphics::rect(.07, head(breaks, -1), .28, tail(breaks, -1), col = colors, border = NA)
      pos <- seq(y1, y2, length.out = length(labels))
      graphics::segments(.28, pos, .36, pos, col = "#555555")
      graphics::text(.42, pos, labels, adj = 0, cex = 0.66, xpd = NA)
      graphics::text(.07, y2 + .08, title, adj = 0, cex = 0.69, xpd = NA)
    }
    fmt <- function(z) formatC(z, digits = 2, format = "f")
    key(.59, .83, colors, c("0", fmt(cap / 2), paste0(">=", fmt(cap))), "B/C  log2(1 + CPM)")
    key(.15, .39, contrast_colors,
        c(paste0("<= -", fmt(contrast_limit)), "0", paste0(">= +", fmt(contrast_limit))),
        "D  Log2 contrast")
    graphics::rect(.07, .035, .28, .078, col = "#E1E1E1", border = NA)
    graphics::text(.42, .056, "Masked", adj = 0, cex = 0.66, xpd = NA)

    graphics::par(mar = c(3.1, 4.2, 3.05, 1.1), xaxs = "i")
    v <- c(profiles$score_sample1, profiles$score_sample2, 0)
    yr <- range(v[is.finite(v)])
    if (diff(yr) == 0) yr <- yr + c(-1, 1)
    graphics::plot(NA, xlim = lim, ylim = yr, axes = FALSE, xlab = "", ylab = "")
    graphics::axis(1, at = local_ticks, labels = local_labels, cex.axis = 0.75)
    graphics::axis(2, las = 1, cex.axis = 0.8)
    graphics::mtext("E  Local insulation profile", 3, line = 1.55, adj = 0, font = 2)
    graphics::mtext("Genomic position (Mb)", 1, line = 1.9, cex = 0.78)
    graphics::mtext("Insulation strength", 2, line = 2.55, cex = 0.78)
    graphics::abline(h = 0, col = "#D0D0D0")
    graphics::abline(v = focal, col = boundary_color, lty = 2)
    graphics::lines(profiles$position / mb, profiles$score_sample1, col = "#235B86", lwd = 1.5)
    graphics::lines(profiles$position / mb, profiles$score_sample2, col = "#A33232", lwd = 1.5)
    graphics::points(rep(focal, 2L), c(site$score_control, site$score_depletion), pch = 19,
      col = c("#235B86", "#A33232"), cex = 0.67)
    graphics::legend("topright", c("Control", "CTCF depletion"), col = c("#235B86", "#A33232"),
      lty = 1, horiz = TRUE, bty = "n", cex = 0.70)

    graphics::par(mar = c(3.1, 4.2, 3.05, 1.1), xaxs = "i", yaxs = "i")
    graphics::plot(NA, xlim = lim, ylim = c(0, 1.15), axes = FALSE, xlab = "", ylab = "")
    graphics::axis(1, at = local_ticks, labels = local_labels, cex.axis = 0.75)
    graphics::mtext("Genomic position (Mb)", 1, line = 2, cex = 0.82)
    graphics::mtext("F  Significant contacts crossing the lost boundary", 3, line = 1.7, adj = 0, font = 2)
    graphics::mtext(sprintf("%s | boundary %.3f Mb | %d/%d local links shown",
      site$event_id, focal, nrow(shown), site$n_crossing_local), 3, line = 0.42, adj = 0, cex = 0.8)
    graphics::abline(v = focal, col = boundary_color, lty = 2)
    graphics::abline(h = 0.12, col = "#AAAAAA")
    if (!nrow(shown)) {
      graphics::text(mean(lim), 0.47, "No significant crossing links with both endpoints in this window", cex = 0.85)
    } else {
      u <- seq(0, 1, length.out = 101L)
      arcs <- order(shown$y - shown$x, decreasing = TRUE)
      for (i in arcs) {
        x <- (shown$x[i] + resolution / 2) / mb
        y <- (shown$y[i] + resolution / 2) / mb
        arc <- 0.12 + (0.17 + 0.58 * sqrt((y - x) / diff(lim))) * sin(pi * u)
        color <- if (shown$log2FC[i] > 0) increase else decrease
        graphics::lines(x + (y - x) * u, arc, col = grDevices::adjustcolor(color, 0.8),
                        lwd = if (shown$primary_for_event[i]) 1.3 else 0.9,
                        lty = if (shown$primary_for_event[i]) 1 else 2)
      }
      graphics::legend("topright", legend = c("Higher after depletion", "Lower after depletion"),
        col = c(increase, decrease), lty = 1, bty = "n", cex = 0.67, horiz = TRUE)
    }
  }

  pdf <- file.path(outdir, "Fig_GSE179542_aligned_scales.pdf")
  png <- file.path(outdir, "Fig_GSE179542_aligned_scales.png")
  grDevices::pdf(pdf, width = 14, height = 8.2, useDingbats = FALSE)
  tryCatch(draw(), finally = grDevices::dev.off())
  grDevices::png(png, width = 14, height = 8.2, units = "in", res = 300, bg = "white")
  tryCatch(draw(), finally = grDevices::dev.off())
  message("Figure directory: ", normalizePath(outdir, winslash = "/"))
  message("Selected ", site$event_id, " at ", site$position, " bp. Local links shown: ", nrow(shown))
  invisible(outdir)
}
