#!/usr/bin/env Rscript
# TADmorph3D: differential TAD boundaries and cis interactions for two .hic maps.
# Coordinates are zero-based, and genomic intervals are half-open [start, end).
# Source this script and call RunTADmorph3D(), or use Rscript pipeline.r --help.
# Two-map inference: BH is local to the chromosome and distance stratum.
# cCRE windows center on changed boundary coordinates, including both sides of
# resolved shifts. They do not center on event footprint endpoints by default.

.FirstMatchingColumn <- function(x, candidates) {
  nms <- tolower(gsub("[^a-zA-Z0-9]", "", names(x)))
  cand <- tolower(gsub("[^a-zA-Z0-9]", "", candidates))
  hit <- match(cand, nms, nomatch = 0L)
  hit <- hit[hit > 0L]
  if (length(hit)) hit[1L] else NA_integer_
}

.NormalizeChromosomeLabels <- function(x, reference) {
  x <- as.character(x)
  convert <- !is.na(x) & !(x %in% reference)
  key <- function(z) sub("^chr", "", z, ignore.case = TRUE)
  ref <- key(reference)
  pos <- match(key(x), ref)
  use <- convert & !is.na(pos) & !(ref[pos] %in% ref[duplicated(ref)])
  x[use] <- reference[pos[use]]
  x
}

.GetChromosomeInfo <- function(hic_file) {
  info <- strawr::readHicChroms(hic_file)
  info <- as.data.frame(info, stringsAsFactors = FALSE)
  if (nrow(info) == 0L || ncol(info) < 2L) {
    stop("Could not obtain chromosome names and lengths from .hic file: ", hic_file)
  }
  
  name_col <- .FirstMatchingColumn(info, c("name", "chr", "chrom", "chromosome"))
  len_col <- .FirstMatchingColumn(info, c("length", "len", "size", "chromlength"))
  if (is.na(name_col)) name_col <- 1L
  if (is.na(len_col)) len_col <- if (ncol(info) >= 2L) 2L else NA_integer_
  if (is.na(len_col)) stop("Chromosome length column was not found in readHicChroms().")
  
  out <- data.frame(
    chr = as.character(info[[name_col]]),
    length = suppressWarnings(as.numeric(info[[len_col]])),
    stringsAsFactors = FALSE
  )
  out <- out[!is.na(out$chr) & nzchar(out$chr) &
               is.finite(out$length) & out$length > 0, , drop = FALSE]
  out <- out[!duplicated(out$chr), , drop = FALSE]
  if (nrow(out) == 0L) stop("No valid chromosome lengths were found in the .hic file.")
  out
}

.GetChromosomeLength <- function(chr, chrom_info, fallback = NA_real_) {
  idx <- match(chr, chrom_info$chr)
  if (is.na(idx)) {
    idx <- match(sub("^chr", "", chr, ignore.case = TRUE),
                 sub("^chr", "", chrom_info$chr, ignore.case = TRUE))
  }
  if (!is.na(idx)) return(as.numeric(chrom_info$length[idx]))
  if (is.finite(fallback) && fallback > 0) return(as.numeric(fallback))
  NA_real_
}

.WriteTSV <- function(x, path, append = FALSE, header = !append) {
  utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE,
                     col.names = header, append = append)
}

.PixelID <- function(chr, x, y) paste(chr, x, y, sep = ":")

ExtractHiC <- function(hic_file, chr, resolution, norm, chromosome_length) {
  mat <- as.data.frame(strawr::straw(norm = norm, fname = hic_file,
    chr1loc = chr, chr2loc = chr, unit = "BP", binsize = resolution))
  if (ncol(mat) != 3L) stop("straw did not return three columns.")
  names(mat) <- c("x", "y", "counts")
  keep <- with(mat, is.finite(x) & is.finite(y) & is.finite(counts) & counts > 0 &
    x >= 0 & y >= 0 & x < chromosome_length & y < chromosome_length &
    x %% resolution == 0 & y %% resolution == 0)
  mat <- mat[keep, , drop = FALSE]
  x <- pmin(mat$x, mat$y)
  mat$y <- pmax(mat$x, mat$y)
  mat$x <- x
  if (anyDuplicated(mat[c("x", "y")])) {
    mat <- stats::aggregate(counts ~ x + y, mat, sum)
  }
  mat[order(mat$x, mat$y), , drop = FALSE]
}

.CoveredBins <- function(mat) {
  off <- mat[mat$x < mat$y, , drop = FALSE]
  sort(unique(c(off$x, off$y)))
}

.MatrixQC <- function(mat, chr, sample, n_bins) {
  nonzero <- sum(mat$x < mat$y)
  n_covered <- length(.CoveredBins(mat))
  data.frame(chr = chr, sample = sample, total_bins = n_bins,
    covered_bins = n_covered, covered_bin_fraction = n_covered / n_bins,
    nonzero_offdiagonal_pixels = nonzero,
    nonzero_pixel_fraction = if (n_bins > 1) nonzero / choose(n_bins, 2) else NA_real_,
    nonzero_pixel_fraction_covered_bins =
      if (n_covered > 1) nonzero / choose(n_covered, 2) else NA_real_)
}

CallTADs <- function(hic_mat, chr, resolution, chromosome_length) {
  # Compare the single level requested by this pipeline.
  domains <- SpectralTAD::SpectralTAD(cont_mat = hic_mat[c("x", "y", "counts")],
    chr = chr, levels = 1, qual_filter = FALSE, resolution = resolution,
    grange = FALSE, out_format = "none")
  if (is.list(domains) && !is.data.frame(domains)) domains <- domains[[1L]]
  domains <- as.data.frame(domains)
  start_col <- .FirstMatchingColumn(domains, c("start", "chromStart"))
  end_col <- .FirstMatchingColumn(domains, c("end", "chromEnd"))
  if (!nrow(domains) || anyNA(c(start_col, end_col))) {
    stop("SpectralTAD returned no usable level-1 domains.")
  }
  out <- unique(data.frame(start = as.numeric(domains[[start_col]]),
                           end = pmin(chromosome_length, as.numeric(domains[[end_col]]))))
  if (any(!is.finite(out$start) | !is.finite(out$end) | out$start < 0 |
          out$start >= out$end | out$start %% resolution != 0 |
          (out$end %% resolution != 0 & out$end != chromosome_length))) {
    stop("SpectralTAD returned invalid BED coordinates.")
  }
  out[order(out$start, out$end), , drop = FALSE]
}

.EmptyInteractions <- function() {
  data.frame(interaction_id = character(), chr = character(), x = numeric(),
    y = numeric(), span_bp = numeric(), distance_bins = numeric(),
    distance_stratum = character(), log2FC = numeric(), p_value = numeric(),
    p_adj_chr_distance = numeric(), IF1 = numeric(), IF2 = numeric(),
    contact_presence = character(), effect_direction = character(),
    normalized_IF1 = numeric(), normalized_IF2 = numeric())
}

.AdjustChromosomeDistances <- function(p, distance) {
  # Exact-distance families up to the first 85% of distinct distances.
  # The longest distances form one family, as in HiCcompare's distance adjustment.
  distances <- sort(unique(distance))
  if (!length(distances)) return(list(p = numeric(), stratum = character()))
  top <- distances[ceiling(.85 * length(distances))]
  stratum <- ifelse(distance <= top, as.character(distance), paste0(">", top))
  adjusted <- rep(NA_real_, length(p))
  testable <- which(is.finite(p))
  for (idx in split(testable, stratum[testable])) {
    adjusted[idx] <- stats::p.adjust(p[idx], method = "BH")
  }
  list(p = adjusted, stratum = stratum)
}

Compare3D <- function(mat1, mat2, chr, resolution, include_zeros, min_interactions) {
  common_bins <- intersect(.CoveredBins(mat1), .CoveredBins(mat2))
  usable <- function(mat) {
    mat[mat$x < mat$y & mat$x %in% common_bins & mat$y %in% common_bins, , drop = FALSE]
  }
  mat1 <- usable(mat1)
  mat2 <- usable(mat2)
  if (min(nrow(mat1), nrow(mat2)) < min_interactions) return(.EmptyInteractions())
  tab <- HiCcompare::create.hic.table(mat1, mat2, chr = chr, scale = TRUE,
                                      include.zeros = include_zeros)
  if (nrow(tab) < min_interactions) return(.EmptyInteractions())
  normalized <- HiCcompare::hic_loess(tab, Plot = FALSE)
  tested <- as.data.frame(HiCcompare::hic_compare(normalized, adjust.dist = FALSE,
                                                 p.method = "none", Plot = FALSE))
  x_col <- .FirstMatchingColumn(tested, c("start1", "region1", "x"))
  y_col <- .FirstMatchingColumn(tested, c("start2", "region2", "y"))
  if (anyNA(c(x_col, y_col)) || !all(c("adj.M", "p.value") %in% names(tested))) {
    stop("HiCcompare did not return contact starts, adj.M and p.value.")
  }
  x <- as.numeric(tested[[x_col]])
  y <- as.numeric(tested[[y_col]])
  id <- .PixelID(chr, x, y)
  if (anyDuplicated(id) || any(!is.finite(x) | !is.finite(y) | x >= y)) {
    stop("HiCcompare returned invalid or duplicated contact coordinates.")
  }
  count <- function(mat) {
    value <- mat$counts[match(id, .PixelID(chr, mat$x, mat$y))]
    replace(value, is.na(value), 0)
  }
  p <- as.numeric(tested$p.value)
  p[!is.finite(p) | p < 0 | p > 1] <- NA_real_
  fc <- as.numeric(tested$adj.M)
  fc[!is.finite(fc)] <- NA_real_
  d <- (y - x) / resolution
  adjust <- .AdjustChromosomeDistances(p, d)
  if (!length(id)) return(.EmptyInteractions())
  i1 <- count(mat1)
  i2 <- count(mat2)
  data.frame(interaction_id = id, chr = chr, x = x, y = y, span_bp = y - x,
    distance_bins = d, distance_stratum = adjust$stratum, log2FC = fc,
    p_value = p, p_adj_chr_distance = adjust$p, IF1 = i1, IF2 = i2,
    contact_presence = ifelse(i1 == 0 & i2 > 0, "sample2_only",
                        ifelse(i1 > 0 & i2 == 0, "sample1_only", "both")),
    effect_direction = ifelse(is.na(fc), NA_character_,
                        ifelse(fc > 0, "higher_in_sample2",
                        ifelse(fc < 0, "higher_in_sample1", "equal"))),
    normalized_IF1 = if ("adj.IF1" %in% names(tested)) as.numeric(tested$adj.IF1) else rep(NA_real_, length(id)),
    normalized_IF2 = if ("adj.IF2" %in% names(tested)) as.numeric(tested$adj.IF2) else rep(NA_real_, length(id)))
}

# Missing raw pixels are observation zeros only in jointly covered bins.
# Recompute one-sided effects for each pseudocount while holding P values fixed.
.ZeroSensitivity <- function(contacts, pseudocounts, fdr_cutoff, effect_cutoff) {
  one_sided <- contacts[contacts$contact_presence %in% c("sample1_only", "sample2_only"), ,
                       drop = FALSE]
  from_one <- one_sided$contact_presence == "sample1_only"
  positive <- ifelse(from_one, one_sided$normalized_IF1, one_sided$normalized_IF2)
  positive[!is.finite(positive) | positive <= 0] <- NA_real_
  one_sided$tested_by_HiCcompare <- is.finite(one_sided$p_value)
  one_sided$passes_local_fdr <- is.finite(one_sided$p_adj_chr_distance) &
    one_sided$p_adj_chr_distance < fdr_cutoff
  one_sided$significant_primary <- one_sided$passes_local_fdr &
    is.finite(one_sided$log2FC) & abs(one_sided$log2FC) >= effect_cutoff
  for (i in seq_along(pseudocounts)) {
    k <- pseudocounts[i]
    suffix <- format(k, digits = 17, trim = TRUE, scientific = TRUE)
    fc <- ifelse(from_one, -1, 1) * (log2(positive + k) - log2(k))
    one_sided[[paste0("sensitivity_log2FC_pseudocount_", suffix)]] <- fc
    one_sided[[paste0("sensitivity_pass_pseudocount_", suffix)]] <- ifelse(
      is.finite(fc), one_sided$passes_local_fdr & abs(fc) >= effect_cutoff, NA)
  }
  one_sided
}

.ReduceRanges <- function(start, end) {
  ord <- order(start, end)
  s <- start[ord]
  e <- end[ord]
  if (!length(s)) return(data.frame(start = numeric(), end = numeric()))
  group <- cumsum(c(TRUE, s[-1L] > head(cummax(e), -1L)))
  data.frame(start = s[!duplicated(group)], end = as.numeric(tapply(e, group, max)))
}

.SharedDomains <- function(a, b) {
  a <- .ReduceRanges(a$start, a$end)
  b <- .ReduceRanges(b$start, b$end)
  j <- findInterval(a$start, b$end) + 1L
  last <- findInterval(a$end - 1, b$start)
  hits <- which(j <= last)
  i <- rep(hits, last[hits] - j[hits] + 1L)
  k <- unlist(Map(seq.int, j[hits], last[hits]), use.names = FALSE)
  .ReduceRanges(pmax(a$start[i], b$start[k]), pmin(a$end[i], b$end[k]))
}

.NearestBoundary <- function(a, b) {
  j <- findInterval(a, b)
  left <- c(-Inf, b)[j + 1L]
  right <- c(b, Inf)[j + 1L]
  ifelse(a - left < right - a, j,
         ifelse(a - left > right - a, j + 1L, NA_integer_))
}

MatchBoundaries <- function(sample1, sample2, tolerance_bp, min_bp = 0) {
  # Reciprocal unique nearest neighbors preserve order. Ties remain unresolved.
  empty <- data.frame(sample1 = numeric(), sample2 = numeric(), delta_bp = numeric())
  a <- sort(unique(sample1))
  b <- sort(unique(sample2))
  if (!length(a) || !length(b)) return(empty)
  to_b <- .NearestBoundary(a, b)
  to_a <- .NearestBoundary(b, a)
  delta <- b[to_b] - a
  i <- which(to_a[to_b] == seq_along(a) & abs(delta) <= tolerance_bp &
             abs(delta) >= min_bp)
  data.frame(sample1 = a[i], sample2 = b[to_b[i]], delta_bp = delta[i])
}

# Best ordered one-to-one correspondence over eligible coordinate pairs.
# Lexicographic objective: retain exact matches, maximize pair count, then
# minimize total absolute displacement. Process each row as a batch so no
# Sample 1 boundary can recur in the same solution. A Fenwick tree stores
# the best chain ending before a Sample 2 index in O(E log m) time for E edges.
.OptimalBoundaryMatches <- function(sample1, sample2, max_bp, min_bp = 0) {
  a <- sort(unique(sample1))
  b <- sort(unique(sample2))
  empty <- data.frame(sample1 = numeric(), sample2 = numeric(), delta_bp = numeric())
  if (!length(a) || !length(b)) return(empty)
  lo <- findInterval(a - max_bp, b, left.open = TRUE) + 1L
  hi <- findInterval(a + max_bp, b)
  candidates <- Map(function(i, j, position) {
    if (i > j) return(integer())
    idx <- seq.int(i, j)
    idx[abs(b[idx] - position) >= min_bp]
  }, lo, hi, a)
  left <- rep(seq_along(a), lengths(candidates))
  right <- as.integer(unlist(candidates, use.names = FALSE))
  if (!length(right)) return(empty)
  delta <- b[right] - a[left]
  n <- length(right)
  # Index 1 represents the empty chain.
  exact <- count <- integer(n + 1L)
  cost <- numeric(n + 1L)
  previous <- rep.int(1L, n + 1L)
  tree <- rep.int(1L, length(b))
  better <- function(x, y) {
    if (exact[x] != exact[y]) return(exact[x] > exact[y])
    if (count[x] != count[y]) return(count[x] > count[y])
    if (cost[x] != cost[y]) return(cost[x] < cost[y])
    x < y
  }
  best <- 1L
  for (group in split(seq_len(n), left)) {
    for (edge in group) {
      cursor <- right[edge] - 1L
      pred <- 1L
      while (cursor > 0L) {
        if (better(tree[cursor], pred)) pred <- tree[cursor]
        cursor <- cursor - bitwAnd(cursor, -cursor)
      }
      current <- edge + 1L
      exact[current] <- exact[pred] + (delta[edge] == 0)
      count[current] <- count[pred] + 1L
      cost[current] <- cost[pred] + abs(delta[edge])
      previous[current] <- pred
      if (better(current, best)) best <- current
    }
    for (edge in group) {
      cursor <- right[edge]
      current <- edge + 1L
      while (cursor <= length(tree)) {
        if (better(current, tree[cursor])) tree[cursor] <- current
        cursor <- cursor + bitwAnd(cursor, -cursor)
      }
    }
  }
  chain <- integer(count[best])
  for (i in rev(seq_along(chain))) {
    chain[i] <- best - 1L
    best <- previous[best]
  }
  data.frame(sample1 = a[left[chain]], sample2 = b[right[chain]], delta_bp = delta[chain])
}

.EmptyAnchors <- function() {
  data.frame(chr = character(), block_start = numeric(), block_end = numeric(),
    sample1 = numeric(), sample2 = numeric(), delta_bp = numeric(),
    direction = character(), matching_method = character())
}

.EmptyEvents <- function() {
  data.frame(event_id = character(), chr = character(), start = numeric(), end = numeric(),
    region_type = character(), event_scope = character(), n_boundaries_sample1 = integer(),
    n_boundaries_sample2 = integer(), net_boundary_change = integer(),
    n_unmatched_sample1 = integer(),
    n_unmatched_sample2 = integer(), n_shift_pairs = integer(),
    boundary_positions_sample1 = character(), boundary_positions_sample2 = character(),
    mean_boundary_shift_bp = numeric(), max_boundary_shift_bp = numeric(),
    shift_direction = character(), shift_severity = character())
}

.EmptyBoundaries <- function() {
  data.frame(event_id = character(), boundary_id = character(), chr = character(),
    position = numeric(), sample = character(), role = character(),
    partner_boundary_id = character(), shift_bp = numeric())
}

.ClassifyChanges <- function(a, b, shifts) {
  if (!length(b)) return("fusion")
  if (!length(a)) return("separation")
  if (length(a) == 1L && length(b) == 1L && nrow(shifts) == 1L) return("shift")
  "complex"
}

.Geometry <- function(a, b, chr, shared, resolution, anchor_bp, shift_min_bp,
                      shift_max_bp, large_shift_bp, matching = "reciprocal") {
  match_sites <- if (matching == "optimal") .OptimalBoundaryMatches else MatchBoundaries
  events <- list()
  boundaries <- list()
  anchors <- list()
  anchor_pairs <- list(.EmptyAnchors())
  positions <- function(x) paste(format(x, scientific = FALSE, trim = TRUE), collapse = ";")
  for (block in seq_len(nrow(shared))) {
    lo <- shared$start[block]
    hi <- shared$end[block]
    aa <- a[a > lo & a < hi]
    bb <- b[b > lo & b < hi]
    stable <- match_sites(aa, bb, anchor_bp)
    if (nrow(stable)) {
      anchor_pairs[[length(anchor_pairs) + 1L]] <- data.frame(
        chr = chr, block_start = lo, block_end = hi, stable,
        direction = ifelse(stable$delta_bp > 0, "right",
                           ifelse(stable$delta_bp < 0, "left", "unchanged")),
        matching_method = matching)
    }
    anchors[[block]] <- unique(c(stable$sample1, stable$sample2))
    a_rem <- setdiff(aa, stable$sample1)
    b_rem <- setdiff(bb, stable$sample2)
    # Cut in each sample at its own conserved coordinates to prevent crossing anchors.
    a_group <- findInterval(a_rem, stable$sample1)
    b_group <- findInterval(b_rem, stable$sample2)
    cuts <- c(lo, floor((stable$sample1 + stable$sample2) / 2), hi)
    for (g in sort(unique(c(a_group, b_group)))) {
      a0 <- a_rem[a_group == g]
      b0 <- b_rem[b_group == g]
      combined <- sort(unique(c(a0, b0)))
      local <- length(cuts) == 2L
      # With no conserved anchors, break at long gaps and use local footprints.
      radius <- max(shift_max_bp, large_shift_bp)
      components <- if (local) cumsum(c(TRUE, diff(combined) > 2 * radius)) else
        rep.int(1L, length(combined))
      for (z in unique(components)) {
        pos <- combined[components == z]
        x <- a0[a0 %in% pos]
        y <- b0[b0 %in% pos]
        pairs <- match_sites(x, y, shift_max_bp, shift_min_bp)
        loss <- setdiff(x, pairs$sample1)
        gain <- setdiff(y, pairs$sample2)
        type <- .ClassifyChanges(x, y, pairs)
        interval_start <- if (local) max(lo, min(pos) - ceiling(radius)) else
          min(cuts[g + 1L], min(pos))
        interval_end <- if (local) min(hi, max(pos) + ceiling(radius)) else
          max(cuts[g + 2L], max(pos) + 1)
        if (type == "shift") {
          interval_start <- min(pos)
          interval_end <- max(pos)
        }
        id <- paste0(chr, "_EV", sprintf("%05d", length(events) + 1L))
        delta <- pairs$delta_bp
        events[[length(events) + 1L]] <- data.frame(
          event_id = id, chr = chr, start = interval_start, end = interval_end,
          region_type = type, event_scope = if (local) "local_unanchored" else "conserved_anchor_block",
          n_boundaries_sample1 = length(x), n_boundaries_sample2 = length(y),
          net_boundary_change = length(y) - length(x),
          n_unmatched_sample1 = length(loss), n_unmatched_sample2 = length(gain),
          n_shift_pairs = nrow(pairs), boundary_positions_sample1 = positions(x),
          boundary_positions_sample2 = positions(y),
          mean_boundary_shift_bp = if (length(delta)) mean(delta) else NA_real_,
          max_boundary_shift_bp = if (length(delta)) max(abs(delta)) else NA_real_,
          shift_direction = if (!length(delta)) NA_character_ else if (all(delta > 0))
            "sample2_right" else if (all(delta < 0)) "sample2_left" else "mixed",
          shift_severity = if (!length(delta)) NA_character_ else if (max(abs(delta)) >= large_shift_bp)
            "large" else "small_to_moderate")
        make_sites <- function(pos, sample, role, other, partner, delta) {
          if (!length(pos)) return(.EmptyBoundaries())
          other_id <- rep(NA_character_, length(pos))
          if (length(partner)) other_id <- paste(chr, other, partner, sep = ":")
          data.frame(event_id = id, boundary_id = paste(chr, sample, pos, sep = ":"),
            chr = chr, position = pos, sample = sample, role = role,
            partner_boundary_id = other_id, shift_bp = delta)
        }
        ambiguous <- function(p, other) {
          j <- findInterval(p, other)
          left <- c(-Inf, other)[j + 1L]
          right <- c(other, Inf)[j + 1L]
          pmin(p - left, right - p) <= shift_max_bp
        }
        boundaries[[length(boundaries) + 1L]] <- rbind(
          make_sites(loss, "sample1", ifelse(ambiguous(loss, y), "unresolved_before", "lost"),
                     "sample2", numeric(), NA_real_),
          make_sites(gain, "sample2", ifelse(ambiguous(gain, x), "unresolved_after", "gained"),
                     "sample1", numeric(), NA_real_),
          make_sites(pairs$sample1, "sample1", "shift_before", "sample2", pairs$sample2, delta),
          make_sites(pairs$sample2, "sample2", "shift_after", "sample1", pairs$sample1, delta))
      }
    }
  }
  list(events = do.call(rbind, c(list(.EmptyEvents()), events)),
       boundaries = do.call(rbind, c(list(.EmptyBoundaries()), boundaries)),
       anchors = sort(unique(unlist(anchors, use.names = FALSE))),
       anchor_pairs = do.call(rbind, anchor_pairs))
}

# Evaluate local cross-boundary insulation on the two maps using identical
# coverage masks. Boundary bin p separates bins p-1 and p. Accumulate each
# sparse upper-triangle pixel into the interval of diamonds it contributes to.
.InsulationStrength <- function(mat, grid, common_coverage, windows, min_contacts) {
  n <- length(grid)
  resolution <- grid[2L] - grid[1L]
  off <- which(mat$x < mat$y & is.finite(mat$counts) & mat$counts > 0 &
                 mat$y - mat$x < 2 * max(windows) * resolution)
  x <- match(mat$x[off], grid)
  y <- match(mat$y[off], grid)
  keep <- which(!is.na(x) & !is.na(y) & common_coverage[x] & common_coverage[y])
  x <- x[keep]
  y <- y[keep]
  counts <- mat$counts[off][keep]
  coverage_sum <- c(0, cumsum(common_coverage))
  prefix <- function(index, values) {
    totals <- numeric(n + 1L)
    if (!length(index)) return(totals)
    grouped <- rowsum(values, index, reorder = FALSE)
    totals[as.integer(rownames(grouped))] <- grouped[, 1L]
    totals
  }
  by_scale <- vapply(windows, function(w) {
    lo <- pmax(x + 1L, y - w + 1L)
    hi <- pmin(y, x + w)
    ok <- lo <= hi
    totals <- head(cumsum(prefix(lo[ok], counts[ok]) -
                         prefix(hi[ok] + 1L, counts[ok])), n)
    centers <- seq.int(w + 1L, n - w + 1L)
    fully_covered <- coverage_sum[centers + w] - coverage_sum[centers - w] == 2L * w
    score <- rep(NA_real_, n)
    score[centers[fully_covered]] <- log2(totals[centers[fully_covered]] + 0.5)
    strength <- rep(NA_real_, n)
    centers <- seq.int(2L * w + 1L, n - 2L * w + 1L)
    # Each flank is a full cross-boundary diamond. Require supporting counts
    # on both flanks before interpreting weak or missing insulation.
    reliable <- pmin(totals[centers - w], totals[centers + w]) >= min_contacts
    strength[centers[reliable]] <- pmin(score[centers[reliable] - w],
      score[centers[reliable] + w]) - score[centers[reliable]]
    strength
  }, numeric(n))
  # Require all scales. Median is robust when more than two are requested.
  if (length(windows) == 2L) rowMeans(by_scale) else
    apply(by_scale, 1L, stats::median)
}

.InsulationPeaks <- function(strength, eligible, threshold, spacing) {
  strength[!is.finite(strength) | !eligible] <- -Inf
  candidates <- which(strength >= threshold & strength >= c(-Inf, head(strength, -1L)) &
                        strength >= c(tail(strength, -1L), -Inf))
  candidates <- candidates[order(-strength[candidates], candidates)]
  blocked <- rep(FALSE, length(strength))
  keep <- logical(length(candidates))
  for (i in seq_along(candidates)) {
    p <- candidates[i]
    if (blocked[p]) next
    keep[i] <- TRUE
    blocked[seq.int(max(1L, p - spacing), min(length(strength), p + spacing))] <- TRUE
  }
  sort(candidates[keep])
}

.InsulationGeometry <- function(mat1, mat2, chr, shared, resolution, chromosome_length,
                                anchor_bp, shift_min_bp, shift_max_bp, large_shift_bp,
                                matching, windows = c(4L, 8L),
                                min_strength = 0.55, min_delta = 0.35,
                                min_contacts = 30) {
  grid <- seq.int(0, chromosome_length - 1, by = resolution)
  n <- length(grid)
  empty <- function() list(events = .EmptyEvents(), boundaries = .EmptyBoundaries(),
    anchors = numeric(), anchor_pairs = .EmptyAnchors(), coverage = shared[FALSE, , drop = FALSE],
    evidence = data.frame(
      chr = character(), position = numeric(), score_sample1 = numeric(),
      score_sample2 = numeric(), status_sample1 = character(), status_sample2 = character(),
      evaluated = logical()))
  if (n < 4 * max(windows) || !nrow(shared)) return(empty())
  common <- grid %in% intersect(.CoveredBins(mat1), .CoveredBins(mat2))
  s1 <- .InsulationStrength(mat1, grid, common, windows, min_contacts)
  s2 <- .InsulationStrength(mat2, grid, common, windows, min_contacts)
  # An unscorable gap breaks a comparison block. Its margins cannot create
  # a loss or gain in one sample just because the other map lacks coverage.
  block <- findInterval(grid, shared$start)
  eligible <- is.finite(s1) & is.finite(s2) &
    grid > c(Inf, shared$start)[block + 1L] & grid < c(-Inf, shared$end)[block + 1L]
  if (!any(eligible)) return(empty())
  # Replace unscorable portions by gaps for the event geometry.
  mask_idx <- which(eligible)
  mask_group <- cumsum(c(TRUE, diff(mask_idx) > 1L | diff(block[mask_idx]) != 0L))
  masks <- split(mask_idx, mask_group)
  scored <- data.frame(start = vapply(masks, function(i) grid[i[1L]] - floor(resolution / 2), numeric(1)),
    end = vapply(masks, function(i) grid[tail(i, 1L)] + ceiling(resolution / 2), numeric(1)))
  scored <- .SharedDomains(shared, scored)
  spacing <- max(1L, floor(min(windows) / 2L))
  x <- .InsulationPeaks(s1, eligible, min_strength, spacing)
  y <- .InsulationPeaks(s2, eligible, min_strength, spacing)
  # Conserved peaks retain their native coordinates. Remaining peaks need a
  # same-coordinate contrast against the other sample before they may enter
  # the original one-to-one geometry matcher.
  status1 <- status2 <- rep("not_peak", n)
  status1[x] <- "weak_between_sample_contrast"
  status2[y] <- "weak_between_sample_contrast"
  scored_id <- findInterval(grid, scored$start)
  match_sites <- if (matching == "optimal") .OptimalBoundaryMatches else MatchBoundaries
  for (k in seq_len(nrow(scored))) {
    a <- x[scored_id[x] == k]
    b <- y[scored_id[y] == k]
    stable <- match_sites(grid[a], grid[b], anchor_bp)
    status1[match(stable$sample1, grid)] <- "conserved_anchor"
    status2[match(stable$sample2, grid)] <- "conserved_anchor"
    a <- a[status1[a] != "conserved_anchor"]
    b <- b[status2[b] != "conserved_anchor"]
    status1[a[s1[a] - s2[a] >= min_delta]] <- "supported_change"
    status2[b[s2[b] - s1[b] >= min_delta]] <- "supported_change"
  }
  keep <- c("conserved_anchor", "supported_change")
  g <- .Geometry(grid[status1 %in% keep], grid[status2 %in% keep], chr, scored,
                 resolution, anchor_bp, shift_min_bp, shift_max_bp, large_shift_bp, matching)
  g$coverage <- scored
  g$evidence <- data.frame(chr = chr, position = grid,
    score_sample1 = s1, score_sample2 = s2,
    status_sample1 = status1, status_sample2 = status2, evaluated = eligible)
  g
}

# A pair is intradomain if at least one called domain contains both endpoint
# bin starts. Separate called domains are required to label a pair interdomain.
.ContactDomainRelation <- function(x, y, domains) {
  if (inherits(domains, "error") || is.null(domains)) return(rep(NA_character_, length(x)))
  if (!nrow(domains)) return(rep("both_outside_domains", length(x)))
  ord <- order(domains$start, domains$end)
  starts <- domains$start[ord]
  ends <- c(-Inf, cummax(domains$end[ord]))
  x_domain_end <- ends[findInterval(x, starts) + 1L]
  y_domain_end <- ends[findInterval(y, starts) + 1L]
  x_inside <- x < x_domain_end
  y_inside <- y < y_domain_end
  ifelse(y < x_domain_end, "intradomain",
    ifelse(x_inside & y_inside, "interdomain",
      ifelse(x_inside | y_inside, "one_outside_domains", "both_outside_domains")))
}

.EmptyEventLinks <- function() {
  data.frame(event_id = character(), region_type = character(),
    interaction_id = character(), association = character(), endpoint_in_region = logical(),
    distance_to_changed_boundary_bp = numeric(), contact_span_bp = numeric(),
    primary_assignment = logical())
}

.EmptyBoundaryLinks <- function() {
  data.frame(event_id = character(), boundary_id = character(), boundary_role = character(),
    boundary_sample = character(), partner_boundary_id = character(), position = numeric(),
    interaction_id = character(), chr = character(), x = numeric(), y = numeric(),
    endpoint_near = logical(), crosses_boundary = logical(),
    shift_crossing_pattern = character(), distance_bp = numeric(),
    contact_presence = character(), effect_direction = character())
}

Integrate1D3D <- function(events, boundaries, sig_hic, buffer_bp, tested_ok) {
  event_links <- list(.EmptyEventLinks())
  boundary_links <- list(.EmptyBoundaryLinks())
  by_event <- split(boundaries, boundaries$event_id)
  px <- order(sig_hic$x)
  py <- order(sig_hic$y)
  x_sorted <- sig_hic$x[px]
  y_sorted <- sig_hic$y[py]
  if (nrow(events) && nrow(sig_hic)) {
    lo <- hi <- numeric(nrow(events))
    for (i in seq_len(nrow(events))) {
      position <- by_event[[events$event_id[i]]]$position
      lo[i] <- min(events$start[i], ceiling(position - buffer_bp))
      hi[i] <- max(events$end[i], floor(position + buffer_bp) + 1)
    }
    from_x <- findInterval(lo - 1, x_sorted)
    to_x <- findInterval(hi - 1, x_sorted)
    from_y <- findInterval(lo - 1, y_sorted)
    to_y <- findInterval(hi - 1, y_sorted)
  }
  endpoints <- function(ord, from, to) {
    if (to <= from) return(integer())
    ord[seq.int(from + 1L, to)]
  }
  for (i in seq_len(nrow(events))) {
    if (!nrow(sig_hic)) break
    ev <- events[i, ]
    site <- by_event[[ev$event_id]]
    idx <- union(endpoints(px, from_x[i], to_x[i]), endpoints(py, from_y[i], to_y[i]))
    s <- sig_hic[idx, , drop = FALSE]
    region <- (s$x >= ev$start & s$x < ev$end) | (s$y >= ev$start & s$y < ev$end)
    score <- integer(nrow(s))
    nearest <- rep(Inf, nrow(s))
    for (j in seq_len(nrow(site))) {
      p <- site$position[j]
      d <- pmin(abs(s$x - p), abs(s$y - p))
      near <- d <= buffer_bp
      crosses <- s$x < p & s$y >= p & (region | near)
      linked <- near | crosses
      score <- pmax(score, ifelse(crosses, 3L, ifelse(near, 2L, 0L)))
      nearest <- pmin(nearest, d)
      if (!any(linked)) next
      pattern <- rep(NA_character_, sum(linked))
      partner <- match(site$partner_boundary_id[j], site$boundary_id)
      if (!is.na(partner)) {
        pp <- site$position[partner]
        crosses_partner <- s$x < pp & s$y >= pp
        crosses_this <- s$x < p & s$y >= p
        old <- if (site$role[j] == "shift_before") crosses_this else crosses_partner
        new <- if (site$role[j] == "shift_before") crosses_partner else crosses_this
        old <- old[linked]
        new <- new[linked]
        pattern <- ifelse(old & new, "both_positions", ifelse(old, "before_only",
                          ifelse(new, "after_only", "neither_position")))
      }
      boundary_links[[length(boundary_links) + 1L]] <- data.frame(
        event_id = ev$event_id, boundary_id = site$boundary_id[j],
        boundary_role = site$role[j], boundary_sample = site$sample[j],
        partner_boundary_id = site$partner_boundary_id[j], position = p,
        interaction_id = s$interaction_id[linked], chr = s$chr[linked],
        x = s$x[linked], y = s$y[linked], endpoint_near = near[linked],
        crosses_boundary = crosses[linked], shift_crossing_pattern = pattern,
        distance_bp = d[linked],
        contact_presence = s$contact_presence[linked],
        effect_direction = s$effect_direction[linked])
    }
    score <- pmax(score, as.integer(region))
    hit <- score > 0
    if (!any(hit)) next
    event_links[[length(event_links) + 1L]] <- data.frame(
      event_id = ev$event_id, region_type = ev$region_type,
      interaction_id = s$interaction_id[hit],
      association = c("region_associated", "boundary_associated", "boundary_spanning")[score[hit]],
      endpoint_in_region = region[hit], distance_to_changed_boundary_bp = nearest[hit],
      contact_span_bp = s$span_bp[hit], primary_assignment = FALSE)
  }
  link <- do.call(rbind, event_links)
  site_link <- do.call(rbind, boundary_links)
  classes <- c("region_associated", "boundary_associated", "boundary_spanning")
  priority <- match(link$association, classes)
  ev <- match(link$event_id, events$event_id)
  ord <- order(link$interaction_id, -priority, link$distance_to_changed_boundary_bp,
               events$end[ev] - events$start[ev], events$start[ev], link$event_id)
  link$primary_assignment[ord] <- !duplicated(link$interaction_id[ord])
  fc <- sig_hic$log2FC[match(link$interaction_id, sig_hic$interaction_id)]
  counts <- function(idx) {
    if (!tested_ok) return(rep(NA_integer_, nrow(events)))
    tabulate(ev[idx], nbins = nrow(events))
  }
  events$involved_sig_hic <- counts(rep(TRUE, nrow(link)))
  events$assigned_unique_interactions <- counts(link$primary_assignment)
  for (cl in classes) events[[paste0(cl, "_interactions")]] <- counts(link$association == cl)
  maximum <- function(x) if (length(x)) max(x) else NA_real_
  means <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
  events$mean_log2FC <- rep(NA_real_, nrow(events))
  events$max_span_bp <- rep(NA_real_, nrow(events))
  events$max_span_region_endpoint_bp <- rep(NA_real_, nrow(events))
  events$max_span_boundary_linked_bp <- rep(NA_real_, nrow(events))
  events$max_span_boundary_spanning_bp <- rep(NA_real_, nrow(events))
  for (ix in split(seq_len(nrow(link)), ev)) {
    i <- ev[ix[1L]]
    spans <- link$contact_span_bp[ix]
    a <- link$association[ix]
    events$mean_log2FC[i] <- means(fc[ix])
    events$max_span_bp[i] <- maximum(spans)
    events$max_span_region_endpoint_bp[i] <- maximum(spans[link$endpoint_in_region[ix]])
    events$max_span_boundary_linked_bp[i] <- maximum(spans[a != "region_associated"])
    events$max_span_boundary_spanning_bp[i] <- maximum(spans[a == "boundary_spanning"])
  }
  list(events = events, events_to_interactions = link, boundaries_to_interactions = site_link)
}

.ReadBed <- function(path, chr_lengths, allow_empty = FALSE) {
  lines <- readLines(path, warn = FALSE)
  lines <- lines[!grepl("^\\s*(#|track([[:space:]]|$)|browser([[:space:]]|$)|$)", lines,
                       perl = TRUE)]
  if (!length(lines)) {
    if (allow_empty) return(data.frame(chr = character(), start = numeric(), end = numeric()))
    stop("BED has no data rows: ", path)
  }
  widths <- lengths(regmatches(lines, gregexpr("\t", lines, fixed = TRUE))) + 1L
  if (any(widths < 3L)) stop("Expected at least three tab-separated BED fields: ", path)
  bed <- utils::read.table(text = lines, sep = "\t", header = FALSE,
    quote = "", comment.char = "", fill = TRUE, colClasses = "character",
    col.names = paste0("V", seq_len(max(widths))))
  names(bed)[1:3] <- c("chr", "start", "end")
  bed$chr <- .NormalizeChromosomeLabels(bed$chr, names(chr_lengths))
  bed$start <- suppressWarnings(as.numeric(bed$start))
  bed$end <- suppressWarnings(as.numeric(bed$end))
  if (any(!is.finite(bed$start) | !is.finite(bed$end) | bed$start < 0 |
          bed$end <= bed$start | bed$start %% 1 != 0 | bed$end %% 1 != 0)) {
    stop("BED coordinates must be zero-based integer intervals with end > start: ", path)
  }
  bed <- bed[bed$chr %in% names(chr_lengths), , drop = FALSE]
  if (!nrow(bed) && !allow_empty) stop("BED has no entries on analyzed chromosomes: ", path)
  if (any(bed$end > chr_lengths[bed$chr])) stop("BED exceeds chromosome bounds: ", path)
  bed
}

.CCREClasses <- function(bed, column) {
  classes <- c("dELS", "pELS", "PLS", "CTCF-only")
  score <- function(x) vapply(classes, function(cl) {
    grepl(paste0("(^|[^[:alnum:]-])", cl, "($|[^[:alnum:]-])"), x, ignore.case = TRUE)
  }, logical(nrow(bed)))
  if (is.null(column)) {
    if (ncol(bed) < 4L) stop("Specify a BED column that contains cCRE category labels.")
    candidate <- seq.int(4L, ncol(bed))
    totals <- vapply(candidate, function(i) sum(score(bed[[i]])), numeric(1))
    if (!max(totals)) stop("No recognized cCRE categories. Set ccre_class_col and check labels.")
    tied <- candidate[totals == max(totals)]
    active <- score(bed[[tied[1L]]])
    if (length(tied) > 1L && any(!vapply(tied[-1L], function(i)
      identical(score(bed[[i]]), active), logical(1)))) {
      stop("Ambiguous cCRE category column. Set ccre_class_col explicitly.")
    }
    column <- tied[1L]
  }
  if (column > ncol(bed)) stop("ccre_class_col exceeds the number of BED fields.")
  # matrix() keeps the row dimension for BED files containing one record.
  categories <- matrix(score(bed[[column]]), nrow = nrow(bed),
                       dimnames = list(NULL, classes))
  if (!any(categories)) stop("No requested cCRE categories in BED column ", column, ".")
  list(categories = categories, column = column)
}

.ContainedIn <- function(start, end, ranges) {
  i <- findInterval(start, ranges$start)
  end <= c(-Inf, ranges$end)[i + 1L]
}

.OverlapsRanges <- function(start, end, ranges) {
  i <- findInterval(start, ranges$end) + 1L
  c(ranges$start, Inf)[i] < end
}

.ValidOffsets <- function(index, eligible) {
  n <- length(eligible)
  offsets <- seq_len(n) - 1L
  for (i in index) {
    offsets <- offsets[eligible[(i - 1L + offsets) %% n + 1L]]
    if (!length(offsets)) break
  }
  offsets
}

# BED4 strata assign a prespecified matching label to each candidate center.
# Use a joint label (for example GC/mappability classes) for joint matching.
.CCREWindowStrata <- function(track, chr, positions) {
  if (is.null(track)) return(rep("all", length(positions)))
  z <- track[track$chr == chr, , drop = FALSE]
  z <- z[order(z$start, z$end), , drop = FALSE]
  if (any(z$start[-1L] < head(z$end, -1L))) {
    stop("Overlapping cCRE stratum intervals on ", chr, ".")
  }
  j <- findInterval(positions, z$start) + 1L
  ifelse(positions < c(-Inf, z$end)[j], c(NA_character_, z[[4L]])[j], NA_character_)
}

.MatchBackground <- function(observed, controls, labels) {
  target <- table(labels[observed])
  pool <- split(controls, labels[controls])
  sizes <- lengths(pool[names(target)])
  list(available = all(sizes >= as.integer(target)), target = target, pool = pool)
}

.DrawMatchedBackground <- function(match) {
  as.integer(unlist(lapply(names(match$target), function(label) {
    pool <- match$pool[[label]]
    pool[sample.int(length(pool), match$target[[label]])]
  }), use.names = FALSE))
}

.WindowOddsRatio <- function(observed, expected, total) {
  # Both observed and control sets have the same number of windows.
  result <- ((observed + .5) / (total - observed + .5)) /
    ((expected + .5) / (total - expected + .5))
  result[observed + expected <= 0 | observed + expected >= 2 * total] <- NA_real_
  result
}

AnnotateBoundaries <- function(final_df, sites, coverage, ccre_bed, chr_lengths,
                               resolution, buffer_bins, n_permutations, seed, outdir,
                               mappability_bed, blacklist_bed, class_col, id_col = NULL,
                               strata_bed = NULL, or_bootstrap = 500L) {
  bed <- .ReadBed(ccre_bed, chr_lengths)
  typed <- .CCREClasses(bed, class_col)
  cls <- typed$categories
  cls <- cbind(cls, enhancer_like = cls[, "dELS"] | cls[, "pELS"])
  coord_ids <- paste(bed$chr, bed$start, bed$end, sep = ":")
  ids <- coord_ids
  if (!is.null(id_col)) {
    if (id_col > ncol(bed)) stop("ccre_id_col exceeds the number of BED fields.")
    ids <- trimws(bed[[id_col]])
    if (anyNA(ids) || any(!nzchar(ids) | ids == ".")) {
      stop("The selected cCRE ID column contains missing IDs.")
    }
    if (anyDuplicated(ids[!duplicated(data.frame(ids, coord_ids))])) {
      stop("At least one cCRE ID refers to multiple distinct genomic intervals.")
    }
  }
  strata <- if (!is.null(strata_bed)) .ReadBed(strata_bed, chr_lengths)
  if (!is.null(strata) && (ncol(strata) < 4L || anyNA(strata[[4L]]) ||
      any(!nzchar(trimws(strata[[4L]])) | trimws(strata[[4L]]) == "."))) {
    stop("ccre_strata_bed requires a nonempty matching label in BED column 4.")
  }
  site_key <- paste(sites$chr, sites$position, sep = ":")
  half <- ceiling(resolution * buffer_bins)
  map <- if (!is.null(mappability_bed)) .ReadBed(mappability_bed, chr_lengths)
  deny <- if (!is.null(blacklist_bed)) .ReadBed(blacklist_bed, chr_lengths, allow_empty = TRUE)
  by_chr <- split(seq_len(nrow(bed)), bed$chr)
  site_rows <- split(seq_len(nrow(sites)), sites$chr)
  indexes <- list()
  ranges_for <- function(bed, chr) {
    if (is.null(bed)) return(.ReduceRanges(numeric(), numeric()))
    .ReduceRanges(bed$start[bed$chr == chr], bed$end[bed$chr == chr])
  }
  sites$enrichment_eligible <- rep(FALSE, nrow(sites))
  report <- list()
  for (chr in names(site_rows)) {
    z <- site_rows[[chr]]
    record <- coverage[[chr]]
    positions <- seq(0, chr_lengths[[chr]] - 1, by = resolution)
    start <- positions - half
    end <- positions + half
    valid <- start >= 0 & end <= chr_lengths[[chr]] &
      .ContainedIn(start, end, record$ranges)
    if (!is.null(map)) valid <- valid & .ContainedIn(start, end, ranges_for(map, chr))
    if (!is.null(deny)) valid <- valid & !.OverlapsRanges(start, end, ranges_for(deny, chr))
    label <- .CCREWindowStrata(strata, chr, positions)
    valid <- valid & !is.na(label)
    index <- match(sites$position[z], positions)
    eligible <- !is.na(index) & valid[index]
    sites$enrichment_eligible[z] <- eligible
    observed <- unique(index[eligible])
    controls <- setdiff(which(valid & positions %in% record$anchors), observed)
    offsets <- if (length(observed)) .ValidOffsets(observed, valid) else integer()
    if (!is.null(strata) && length(offsets) > 1L) {
      codes <- match(label, unique(label[valid]))
      levels <- length(unique(label[valid]))
      signature <- tabulate(codes[observed], levels)
      keep <- vapply(offsets, function(offset) {
        moved <- (observed - 1L + offset) %% length(positions) + 1L
        identical(tabulate(codes[moved], levels), signature)
      }, logical(1))
      offsets <- offsets[keep]
    }
    conserved <- .MatchBackground(observed, controls, label)
    random <- .MatchBackground(observed, setdiff(which(valid), observed), label)
    report[[chr]] <- data.frame(chr = chr, observed_sites = length(observed),
      excluded_sites = length(unique(index[!eligible])), eligible_grid_sites = sum(valid),
      circular_offsets = length(offsets), conserved_controls = length(controls),
      exact_conserved_strata_match = conserved$available,
      exact_random_strata_match = random$available)
    if (!length(observed)) next
    ix <- by_chr[[chr]]
    annotation <- IRanges::NCList(IRanges::IRanges(start = bed$start[ix] + 1,
                                                     end = bed$end[ix]))
    occupancy <- vapply(seq_len(ncol(cls)), function(k) {
      rows <- ix[cls[ix, k]]
      ranges <- .ReduceRanges(bed$start[rows], bed$end[rows])
      .OverlapsRanges(start, end, ranges)
    }, logical(length(positions)))
    indexes[[chr]] <- list(positions = positions, observed = observed,
      conserved = conserved, random = random, offsets = offsets,
      rows = ix, annotation = annotation,
      occupancy = matrix(occupancy, nrow = length(positions)))
  }
  hit_rows <- function(index, where) {
    if (!length(where)) return(integer())
    p <- index$positions[where]
    windows <- IRanges::reduce(IRanges::IRanges(start = p - half + 1, end = p + half))
    h <- IRanges::findOverlaps(windows, index$annotation)
    unique(index$rows[S4Vectors::subjectHits(h)])
  }
  unique_counts <- function(rows) {
    vapply(seq_len(ncol(cls)), function(k) length(unique(ids[rows[cls[rows, k]]])),
           integer(1))
  }
  counted <- lapply(indexes, function(z) hit_rows(z, z$observed))
  obs_rows <- as.integer(unlist(counted, use.names = FALSE))
  observed <- unique_counts(obs_rows)
  hit_out <- unique(data.frame(ccre_id = ids[obs_rows], chr = bed$chr[obs_rows],
    start = bed$start[obs_rows], end = bed$end[obs_rows], cls[obs_rows, , drop = FALSE], check.names = FALSE))
  # Merge duplicate loci even when input rows carry different class tags.
  if (anyDuplicated(hit_out$ccre_id)) {
    hit_out <- stats::aggregate(hit_out[colnames(cls)], hit_out[1:4], any)
  }
  .WriteTSV(hit_out, file.path(outdir, "cCRE_Unique_Observed_Overlaps.tsv"))
  .WriteTSV(do.call(rbind, report), file.path(outdir, "cCRE_Background_QC.tsv"))
  final_df$n_boundary_cCREs <- final_df$n_boundary_enhancers <- rep(0L, nrow(final_df))
  for (i in seq_len(nrow(final_df))) {
    z <- sites[sites$event_id == final_df$event_id[i] & sites$enrichment_eligible, , drop = FALSE]
    if (!nrow(z)) next
    index <- indexes[[z$chr[1L]]]
    rows <- hit_rows(index, match(unique(z$position), index$positions))
    final_df$n_boundary_cCREs[i] <- length(unique(ids[rows]))
    final_df$n_boundary_enhancers[i] <- length(unique(ids[rows[cls[rows, "enhancer_like"]]]))
  }
  old_rng <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
    get(".Random.seed", envir = .GlobalEnv) else NULL
  on.exit({
    if (!is.null(old_rng)) {
      assign(".Random.seed", old_rng, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(seed)
  get_occupancy <- function(index, rows) {
    colSums(index$occupancy[rows, , drop = FALSE])
  }
  n_windows <- lengths(lapply(indexes, function(z) z$observed))
  summarize <- function(background, status, draw) {
    k <- ncol(cls)
    empirical <- expectation <- odds <- rep(NA_real_, k)
    limits <- or_ci <- matrix(NA_real_, nrow = 2L, ncol = k)
    n_chr <- length(indexes)
    if (status == "ok") {
      null <- matrix(NA_real_, nrow = n_permutations, ncol = k)
      observed_windows <- do.call(rbind, lapply(indexes, function(z)
        get_occupancy(z, z$observed)))
      control_windows <- matrix(0, nrow = n_chr, ncol = k)
      for (i in seq_len(n_permutations)) {
        sampled <- vector("list", n_chr)
        for (j in seq_along(indexes)) {
          index <- indexes[[j]]
          where <- draw(index)
          sampled[[j]] <- hit_rows(index, where)
          control_windows[j, ] <- control_windows[j, ] + get_occupancy(index, where)
        }
        null[i, ] <- unique_counts(as.integer(unlist(sampled, use.names = FALSE)))
      }
      expectation <- colMeans(null)
      empirical <- (1 + colSums(sweep(null, 2L, observed, ">="))) / (n_permutations + 1)
      limits <- apply(null, 2L, stats::quantile, probs = c(.025, .975), names = FALSE)
      control_windows <- control_windows / n_permutations
      odds <- .WindowOddsRatio(colSums(observed_windows), colSums(control_windows),
                              sum(n_windows))
      if (or_bootstrap > 0L && n_chr >= 5L) {
        # Resample whole chromosomes so overlapping windows stay together.
        # Keep the auxiliary bootstrap from changing later permutation draws.
        permutation_seed <- get(".Random.seed", envir = .GlobalEnv)
        estimates <- vapply(seq_len(or_bootstrap), function(i) {
          j <- sample.int(n_chr, n_chr, replace = TRUE)
          .WindowOddsRatio(colSums(observed_windows[j, , drop = FALSE]),
                           colSums(control_windows[j, , drop = FALSE]), sum(n_windows[j]))
        }, numeric(k))
        assign(".Random.seed", permutation_seed, envir = .GlobalEnv)
        for (j in seq_len(k)) {
          usable <- estimates[j, is.finite(estimates[j, ])]
          if (length(usable) >= 0.8 * or_bootstrap && length(usable) >= 20L) {
            or_ci[, j] <- stats::quantile(usable, probs = c(.025, .975), names = FALSE)
          }
        }
      }
      .WriteTSV(setNames(as.data.frame(null), colnames(cls)),
                file.path(outdir, paste0("cCRE_Null_", background, ".tsv")))
    }
    data.frame(background = background, status = status, cCRE_class = colnames(cls),
      ccre_class_col = typed$column, ccre_id_basis = if (is.null(id_col)) "coordinates" else "BED_ID",
      observed_unique = observed, unique_boundary_sites = sum(n_windows),
      input_rows_unclassified = sum(!rowSums(cls)),
      expected_unique = expectation, null_q025 = limits[1L, ], null_q975 = limits[2L, ],
      fold_enrichment = ifelse(expectation > 0, observed / expectation, NA_real_),
      empirical_p = empirical, window_occupancy_OR = odds,
      window_occupancy_OR_bootstrap_lower = or_ci[1L, ],
      window_occupancy_OR_bootstrap_upper = or_ci[2L, ],
      n_chromosome_blocks = n_chr,
      permutations = if (status == "ok") n_permutations else 0L,
      mappability_mask = !is.null(map), blacklist_mask = !is.null(deny),
      covariate_strata = !is.null(strata))
  }
  no_sites <- !length(indexes)
  primary_status <- if (no_sites) "no_eligible_sites" else
    if (!any(vapply(indexes, function(z) length(z$offsets) > 1L, logical(1)))) "no_nonidentity_offset" else "ok"
  match_status <- function(key, failure) {
    if (no_sites) return("no_eligible_sites")
    if (!all(vapply(indexes, function(z) z[[key]]$available, logical(1)))) return(failure)
    "ok"
  }
  summary <- rbind(
    summarize("circular_shift", primary_status, function(z) {
      offset <- z$offsets[sample.int(length(z$offsets), 1L)]
      (z$observed - 1L + offset) %% length(z$positions) + 1L
    }),
    summarize("conserved_boundaries", match_status("conserved", "insufficient_conserved_controls"),
              function(z) .DrawMatchedBackground(z$conserved)))
  if (!is.null(strata)) {
    summary <- rbind(summary, summarize("matched_genomic_windows",
      match_status("random", "insufficient_stratified_controls"),
      function(z) .DrawMatchedBackground(z$random)))
  }
  summary$p_adj_permutation_BH <- stats::p.adjust(summary$empirical_p, method = "BH")
  .WriteTSV(summary, file.path(outdir, "cCRE_Enrichment.tsv"))
  list(events = final_df, boundaries = sites)
}

.WriteEventSummaries <- function(events, links, coverage, outdir) {
  types <- c("fusion", "separation", "shift", "complex")
  count <- tabulate(match(events$region_type, types), nbins = length(types))
  counts <- data.frame(region_type = types, events = count,
    proportion = if (sum(count)) count / sum(count) else NA_real_)
  .WriteTSV(counts, file.path(outdir, "1D_Event_Count_Proportions.tsv"))

  length_types <- c(types, "overlapping_event_types", "no_detected_change")
  bp <- setNames(numeric(length(length_types)), length_types)
  for (chr in names(coverage)) {
    e <- events[events$chr == chr, , drop = FALSE]
    shared <- coverage[[chr]]$domains
    for (i in seq_len(nrow(shared))) {
      lo <- shared$start[i]
      hi <- shared$end[i]
      z <- e[e$start < hi & e$end > lo, , drop = FALSE]
      breaks <- sort(unique(c(lo, hi, pmax(lo, z$start), pmin(hi, z$end))))
      left <- head(breaks, -1L)
      masks <- vapply(types, function(type) {
        r <- .ReduceRanges(z$start[z$region_type == type], z$end[z$region_type == type])
        .ContainedIn(left, tail(breaks, -1L), r)
      }, logical(length(left)))
      masks <- matrix(masks, nrow = length(left))
      label <- ifelse(rowSums(masks) == 0, "no_detected_change",
                      ifelse(rowSums(masks) > 1, "overlapping_event_types",
                             types[max.col(masks * 1L, ties.method = "first")]))
      for (k in unique(label)) bp[k] <- bp[k] + sum(diff(breaks)[label == k])
    }
  }
  lengths <- data.frame(region_type = length_types, length_bp = as.numeric(bp),
    proportion = if (sum(bp)) as.numeric(bp) / sum(bp) else NA_real_)
  .WriteTSV(lengths, file.path(outdir, "1D_Genomic_Length_Proportions.tsv"))

  classes <- c("region_associated", "boundary_associated", "boundary_spanning")
  totals <- expand.grid(region_type = types, association = classes, stringsAsFactors = FALSE)
  key <- paste(totals$region_type, totals$association)
  hit <- match(paste(links$region_type, links$association), key)
  totals$event_interaction_links <- tabulate(hit, nrow(totals))
  totals$unique_assigned_interactions <- tabulate(hit[links$primary_assignment], nrow(totals))
  .WriteTSV(totals, file.path(outdir, "3D_Interaction_Counts_by_Event_Type.tsv"))
  list(counts = counts, lengths = lengths, interactions = totals)
}

GenerateVisualizations <- function(summary, events, outdir) {
  pie <- function(df, title, name) {
    df <- df[is.finite(df$proportion) & df$proportion > 0, , drop = FALSE]
    if (!nrow(df)) return(invisible(NULL))
    p <- ggplot2::ggplot(df, ggplot2::aes(x = 1, y = proportion, fill = region_type)) +
      ggplot2::geom_col(width = 1, colour = "white") +
      ggplot2::coord_polar(theta = "y") +
      ggplot2::theme_void() +
      ggplot2::labs(title = title, fill = "Event type")
    ggplot2::ggsave(file.path(outdir, name), p, width = 8, height = 5)
  }
  pie(summary$counts, "Differential events by count", "1D_Event_Count_PieChart.pdf")
  pie(summary$lengths, "Shared TAD-covered sequence by event footprint", "1D_Genomic_Length_PieChart.pdf")
  p <- ggplot2::ggplot(summary$interactions, ggplot2::aes(x = region_type,
    y = unique_assigned_interactions, fill = association)) +
    ggplot2::geom_col(position = "dodge") + ggplot2::theme_minimal() +
    ggplot2::labs(x = "Event type", y = "Unique interactions", fill = "Association",
      caption = "Each interaction is assigned to one event.")
  ggplot2::ggsave(file.path(outdir, "3D_Hits_BarPlot.pdf"), p, width = 9, height = 5)
  plot <- events[which(events$assigned_unique_interactions > 0), , drop = FALSE]
  if (nrow(plot)) {
    p <- ggplot2::ggplot(plot, ggplot2::aes(x = start / 1e6, y = chr,
      size = assigned_unique_interactions, colour = region_type)) +
      ggplot2::geom_point(alpha = .75) + ggplot2::theme_minimal() +
      ggplot2::labs(x = "Event start (Mb)", y = "Chromosome", colour = "Event type",
        size = "Unique interactions")
    ggplot2::ggsave(file.path(outdir, "3D_Assigned_Interaction_Distribution.pdf"), p,
                    width = 10, height = 5)
  }
}

#' Compare TAD boundary geometry and cis interactions between two .hic maps
#'
#' @return A data.frame of differential TAD boundary events, or NULL if none are found.
#' @export
RunTADmorph3D <- function(
    hic1,
    hic2,
    outdir = "./TADmorph3D_Results",
    resolution = 50000,
    gap_threshold = 5,
    chromosomes = NULL,
    anno_bed = NULL,
    norm = "NONE",
    min_interactions = 100,
    match_tolerance_bins = 5,
    anchor_tolerance_bins = 1,
    fdr_cutoff = 0.05,
    min_abs_log2fc = 0.58,
    include_zeros = FALSE,
    boundary_buffer_bins = 1,
    regulatory_buffer_bins = 1.5,
    enrichment_permutations = 1000,
    min_region_interactions = 5,
    generate_plots = TRUE,
    seed = 1,
    min_shift_bins = NULL,
    mappability_bed = NULL,
    blacklist_bed = NULL,
    ccre_class_col = NULL,
    boundary_matching = c("optimal", "reciprocal"),
    zero_pseudocounts = c(0.5, 1, 2),
    ccre_id_col = NULL,
    ccre_strata_bed = NULL,
    ccre_or_bootstrap = 500L,
    boundary_evidence = c("geometry_only", "insulation"),
    insulation_windows = c(4L, 8L),
    insulation_min_strength = 0.55,
    insulation_min_delta = 0.35,
    insulation_min_contacts = 30
) {
  boundary_evidence <- match.arg(boundary_evidence)
  boundary_matching <- match.arg(boundary_matching)
  scalar <- function(value, name, minimum, integer = FALSE) {
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
        value < minimum || (integer && value %% 1 != 0)) {
      stop(name, " must be a finite ", if (integer) "integer" else "number",
           " >= ", minimum, ".")
    }
  }
  for (name in c("hic1", "hic2", "outdir", "norm", "anno_bed", "mappability_bed", "blacklist_bed", "ccre_strata_bed")) {
    value <- get(name)
    if (is.null(value) && name %in% c("anno_bed", "mappability_bed", "blacklist_bed", "ccre_strata_bed")) next
    if (!is.character(value) || length(value) != 1L || is.na(value) || !nzchar(value)) {
      stop(name, " must be a nonempty string.")
    }
    if (!name %in% c("outdir", "norm") && !file.exists(value)) stop(name, " path not found: ", value)
  }
  scalar(resolution, "resolution", 1, TRUE)
  scalar(gap_threshold, "gap_threshold", 1)
  scalar(min_interactions, "min_interactions", 1, TRUE)
  scalar(anchor_tolerance_bins, "anchor_tolerance_bins", 0)
  scalar(match_tolerance_bins, "match_tolerance_bins", 1)
  if (is.null(min_shift_bins)) min_shift_bins <- floor(anchor_tolerance_bins) + 1
  scalar(min_shift_bins, "min_shift_bins", 1)
  if (min_shift_bins <= anchor_tolerance_bins || min_shift_bins > match_tolerance_bins) {
    stop("Require anchor_tolerance_bins < min_shift_bins <= match_tolerance_bins.")
  }
  scalar(min_abs_log2fc, "min_abs_log2fc", 0)
  scalar(fdr_cutoff, "fdr_cutoff", 0)
  if (fdr_cutoff <= 0 || fdr_cutoff >= 1) stop("fdr_cutoff must be between 0 and 1.")
  scalar(boundary_buffer_bins, "boundary_buffer_bins", 0)
  scalar(regulatory_buffer_bins, "regulatory_buffer_bins", 0)
  if (regulatory_buffer_bins <= 0) stop("regulatory_buffer_bins must be positive.")
  scalar(enrichment_permutations, "enrichment_permutations", 1, TRUE)
  scalar(min_region_interactions, "min_region_interactions", 1, TRUE)
  scalar(seed, "seed", 0, TRUE)
  if (seed > .Machine$integer.max) stop("seed exceeds the R integer limit.")
  if (!is.null(ccre_class_col)) scalar(ccre_class_col, "ccre_class_col", 4, TRUE)
  if (!is.null(ccre_id_col)) scalar(ccre_id_col, "ccre_id_col", 4, TRUE)
  scalar(ccre_or_bootstrap, "ccre_or_bootstrap", 0, TRUE)
  if (!is.numeric(insulation_windows) || length(insulation_windows) < 2L ||
      any(!is.finite(insulation_windows) | insulation_windows %% 1 != 0 |
          insulation_windows < 2) || anyDuplicated(insulation_windows)) {
    stop("insulation_windows requires at least two distinct integer widths, each >= 2.")
  }
  insulation_windows <- sort(as.integer(insulation_windows))
  scalar(insulation_min_strength, "insulation_min_strength", 0)
  scalar(insulation_min_delta, "insulation_min_delta", 0)
  scalar(insulation_min_contacts, "insulation_min_contacts", 0)
  if (!is.numeric(zero_pseudocounts) ||
      any(!is.finite(zero_pseudocounts) | zero_pseudocounts <= 0)) {
    stop("zero_pseudocounts must contain finite positive numbers.")
  }
  zero_pseudocounts <- sort(unique(zero_pseudocounts))
  for (name in c("include_zeros", "generate_plots")) {
    x <- get(name)
    if (!is.logical(x) || length(x) != 1L || is.na(x)) stop(name, " must be TRUE or FALSE.")
  }
  packages <- c("strawr", "SpectralTAD", "HiCcompare",
    if (generate_plots) "ggplot2", if (!is.null(anno_bed)) c("IRanges", "S4Vectors"))
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install the required R packages: ", paste(missing, collapse = ", "))
  if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(outdir)) stop("Could not create output directory: ", outdir)
  path <- function(name) file.path(outdir, name)
  log_file <- path("TADmorph3D_run.log")
  writeLines(character(), log_file)
  log_msg <- function(...) {
    line <- paste0(...)
    message(line)
    cat(line, "\n", file = log_file, append = TRUE, sep = "")
  }
  log_msg("Sample 1: ", hic1, " | Sample 2: ", hic2)
  log_msg("3D correction: BH within each chromosome and distance stratum.")
  log_msg("Resolution: ", resolution, " | norm: ", norm, " | include.zeros: ", include_zeros)

  info1 <- .GetChromosomeInfo(hic1)
  info2 <- .GetChromosomeInfo(hic2)
  chrs <- if (is.null(chromosomes)) {
    info1$chr[grepl("^(chr)?([0-9]+|X|Y)$", info1$chr, ignore.case = TRUE)]
  } else unique(.NormalizeChromosomeLabels(chromosomes, info1$chr))
  if (!length(chrs) || anyNA(chrs) || any(!nzchar(chrs)) ||
      any(grepl("[:\t\r\n]", chrs))) {
    stop("Provide nonempty chromosome labels without colon or whitespace delimiters.")
  }
  if (any(tolower(chrs) %in% c("all", "chrall"))) stop("Supply individual chromosomes instead of the .hic All pseudochromosome.")
  for (f in c(hic1, hic2)) {
    available <- tryCatch(strawr::readHicBpResolutions(f), error = function(e) NULL)
    if (length(available) && !resolution %in% as.numeric(available)) {
      stop("Resolution ", resolution, " unavailable in ", f)
    }
  }

  events <- list()
  sites <- list(.EmptyBoundaries())
  anchors <- list(.EmptyAnchors())
  evidence <- list()
  link_template <- .EmptyEventLinks()
  link_template$domain_relation_sample1 <- character()
  link_template$domain_relation_sample2 <- character()
  links <- list(link_template)
  boundary_links <- list(.EmptyBoundaryLinks())
  coverage <- list()
  qc <- list()
  status <- list()
  sig_path <- path("TADmorph3D_3D_Differential_Interactions.tsv")
  template <- .EmptyInteractions()
  template$domain_relation_sample1 <- character()
  template$domain_relation_sample2 <- character()
  template$primary_event_id <- character()
  template$primary_event_association <- character()
  .WriteTSV(template, sig_path)
  zero_path <- path("TADmorph3D_OneSided_Contact_Sensitivity.tsv")
  if (include_zeros) {
    .WriteTSV(.ZeroSensitivity(.EmptyInteractions(), zero_pseudocounts,
                              fdr_cutoff, min_abs_log2fc), zero_path)
  }
  safe <- function(expr) tryCatch(expr, error = identity)
  for (chr in chrs) {
    log_msg("Processing ", chr)
    chr2 <- .NormalizeChromosomeLabels(chr, info2$chr)
    chr_len <- .GetChromosomeLength(chr, info1)
    len2 <- .GetChromosomeLength(chr2, info2)
    s <- data.frame(chr = chr, length_bp = chr_len, shared_tad_length_bp = 0,
      status_1d = "skipped", status_3d = "skipped", finite_p_values = 0,
      significant_interactions = 0, one_sided_candidate_pixels = NA_integer_,
      one_sided_tested_pixels = NA_integer_, note_1d = "", note_3d = "")
    if (!chr %in% info1$chr || !chr2 %in% info2$chr || !is.finite(chr_len) ||
        !is.finite(len2) || chr_len != len2) {
      s$note_1d <- s$note_3d <- "Chromosome missing or length mismatch between .hic files."
      status[[chr]] <- s
      log_msg("  ", s$note_1d)
      next
    }
    mat1 <- safe(ExtractHiC(hic1, chr, resolution, norm, chr_len))
    mat2 <- safe(ExtractHiC(hic2, chr2, resolution, norm, chr_len))
    n_bins <- ceiling(chr_len / resolution)
    if (!inherits(mat1, "error")) qc[[length(qc) + 1L]] <- .MatrixQC(mat1, chr, "sample1", n_bins)
    if (!inherits(mat2, "error")) qc[[length(qc) + 1L]] <- .MatrixQC(mat2, chr, "sample2", n_bins)
    failed <- vapply(list(mat1, mat2), inherits, logical(1), what = "error")
    if (any(failed)) {
      s$note_1d <- s$note_3d <- paste(vapply(list(mat1, mat2)[failed], conditionMessage,
                                              character(1)), collapse = " | ")
      status[[chr]] <- s
      log_msg("  ", s$note_1d)
      next
    }
    if (min(sum(mat1$x < mat1$y), sum(mat2$x < mat2$y)) < min_interactions) {
      s$note_1d <- s$note_3d <- "Below the off-diagonal nonzero pixel threshold."
      status[[chr]] <- s
      next
    }

    tad1 <- safe(CallTADs(mat1, chr, resolution, chr_len))
    tad2 <- safe(CallTADs(mat2, chr, resolution, chr_len))
    bad_tads <- vapply(list(tad1, tad2), inherits, logical(1), what = "error")
    geom <- list(events = .EmptyEvents(), boundaries = .EmptyBoundaries(), anchors = numeric(),
                 anchor_pairs = .EmptyAnchors())
    if (any(bad_tads)) {
      s$status_1d <- "failed"
      s$note_1d <- paste(vapply(list(tad1, tad2)[bad_tads], conditionMessage,
                                character(1)), collapse = " | ")
      log_msg("  SpectralTAD: ", s$note_1d)
    } else {
      shared <- .SharedDomains(tad1, tad2)
      if (nrow(shared)) {
        common <- intersect(.CoveredBins(mat1), .CoveredBins(mat2))
        covered <- .ReduceRanges(common, pmin(common + resolution, chr_len))
        if (boundary_evidence == "insulation") {
          geom <- .InsulationGeometry(mat1, mat2, chr, shared, resolution, chr_len,
            anchor_tolerance_bins * resolution, min_shift_bins * resolution,
            match_tolerance_bins * resolution, gap_threshold * resolution,
            boundary_matching, insulation_windows, insulation_min_strength,
            insulation_min_delta, insulation_min_contacts)
          evidence[[chr]] <- geom$evidence
          shared <- geom$coverage
          if (!nrow(shared)) s$note_1d <- "No jointly scorable insulation bins."
        } else {
          geom <- .Geometry(c(tad1$start, tad1$end), c(tad2$start, tad2$end), chr,
            shared, resolution, anchor_tolerance_bins * resolution,
            min_shift_bins * resolution, match_tolerance_bins * resolution,
            gap_threshold * resolution, boundary_matching)
        }
        if (nrow(shared)) {
          coverage[[chr]] <- list(domains = shared, ranges = .SharedDomains(shared, covered),
                                  anchors = geom$anchors)
          s$shared_tad_length_bp <- sum(shared$end - shared$start)
          s$status_1d <- "ok"
        } else {
          s$status_1d <- "no_testable_bins"
        }
      } else {
        s$note_1d <- "No shared TAD-covered sequence."
      }
    }

    tested <- safe(Compare3D(mat1, mat2, chr, resolution, include_zeros, min_interactions))
    sig <- .EmptyInteractions()
    if (inherits(tested, "error")) {
      s$status_3d <- "failed"
      s$note_3d <- conditionMessage(tested)
      log_msg("  HiCcompare: ", s$note_3d)
    } else {
      if (include_zeros) {
        zero <- .ZeroSensitivity(tested, zero_pseudocounts, fdr_cutoff, min_abs_log2fc)
        s$one_sided_candidate_pixels <- nrow(zero)
        s$one_sided_tested_pixels <- sum(zero$tested_by_HiCcompare)
        if (nrow(zero)) .WriteTSV(zero, zero_path, append = TRUE)
      }
      s$finite_p_values <- sum(is.finite(tested$p_value))
      s$status_3d <- if (s$finite_p_values > 0) "ok" else "no_testable_pixels"
      if (!s$finite_p_values) s$note_3d <- "No finite P values after common-bin filtering and HiCcompare."
      keep <- which(tested$p_adj_chr_distance < fdr_cutoff &
                      is.finite(tested$log2FC) & abs(tested$log2FC) >= min_abs_log2fc)
      sig <- tested[keep, , drop = FALSE]
    }
    s$significant_interactions <- nrow(sig)
    sig$domain_relation_sample1 <- .ContactDomainRelation(sig$x, sig$y, tad1)
    sig$domain_relation_sample2 <- .ContactDomainRelation(sig$x, sig$y, tad2)
    integrated <- Integrate1D3D(geom$events, geom$boundaries, sig,
                               boundary_buffer_bins * resolution, s$status_3d == "ok")
    all_links <- integrated$events_to_interactions
    for (field in c("domain_relation_sample1", "domain_relation_sample2")) {
      all_links[[field]] <- sig[[field]][match(all_links$interaction_id, sig$interaction_id)]
    }
    primary <- all_links[all_links$primary_assignment, , drop = FALSE]
    row <- match(sig$interaction_id, primary$interaction_id)
    sig$primary_event_id <- primary$event_id[row]
    sig$primary_event_association <- primary$association[row]
    if (nrow(sig)) .WriteTSV(sig, sig_path, append = TRUE)
    events[[chr]] <- integrated$events
    sites[[chr]] <- geom$boundaries
    anchors[[chr]] <- geom$anchor_pairs
    links[[chr]] <- all_links
    boundary_links[[chr]] <- integrated$boundaries_to_interactions
    status[[chr]] <- s
    log_msg("  1D events: ", nrow(integrated$events), " | significant 3D interactions: ", nrow(sig))
  }

  qc_template <- .MatrixQC(data.frame(x = numeric(), y = numeric()), "", "", 1)[FALSE, ]
  .WriteTSV(do.call(rbind, c(list(qc_template), qc)), path("HiC_Matrix_QC.tsv"))
  status <- do.call(rbind, status)
  .WriteTSV(status, path("Chromosome_Analysis_Status.tsv"))
  final_df <- do.call(rbind, events)
  if (is.null(final_df)) {
    final_df <- Integrate1D3D(.EmptyEvents(), .EmptyBoundaries(),
                             .EmptyInteractions(), 0, FALSE)$events
  }
  changed <- do.call(rbind, sites)
  all_links <- do.call(rbind, links)
  all_boundary_links <- do.call(rbind, boundary_links)
  annotation_status <- if (is.null(anno_bed)) "not_requested" else "no_1d_events"
  if (!is.null(anno_bed) && nrow(final_df)) {
    chr_lengths <- setNames(status$length_bp[status$status_1d == "ok"],
                            status$chr[status$status_1d == "ok"])
    enriched <- safe(AnnotateBoundaries(final_df, changed, coverage, anno_bed, chr_lengths,
      resolution, regulatory_buffer_bins, enrichment_permutations, seed, outdir,
      mappability_bed, blacklist_bed, ccre_class_col, ccre_id_col,
      ccre_strata_bed, ccre_or_bootstrap))
    if (inherits(enriched, "error")) {
      annotation_status <- paste("failed:", conditionMessage(enriched))
      log_msg("cCRE annotation ", annotation_status)
    } else {
      annotation_status <- "completed"
      final_df <- enriched$events
      changed <- enriched$boundaries
    }
  }
  final_df <- final_df[order(final_df$chr, final_df$start, final_df$end), , drop = FALSE]
  rownames(final_df) <- NULL
  .WriteTSV(final_df, path("TADmorph3D_Integrated_Results.tsv"))
  .WriteTSV(final_df, path("TADmorph3D_Integrated_Results.txt"))
  .WriteTSV(changed, path("TADmorph3D_Changed_Boundaries.tsv"))
  .WriteTSV(do.call(rbind, anchors), path("TADmorph3D_Conserved_Boundary_Pairs.tsv"))
  if (length(evidence)) {
    .WriteTSV(do.call(rbind, evidence), path("TADmorph3D_Boundary_Insulation.tsv"))
  }
  geom_fields <- names(.EmptyEvents())
  .WriteTSV(final_df[geom_fields], path("TADmorph3D_1D_Boundary_Events.tsv"))
  .WriteTSV(all_links, path("TADmorph3D_Event_Interaction_Links.tsv"))
  .WriteTSV(all_boundary_links, path("TADmorph3D_Boundary_Interaction_Links.tsv"))
  bed <- data.frame(chr = final_df$chr, start = final_df$start, end = final_df$end,
    name = if (nrow(final_df)) paste(final_df$event_id, final_df$region_type, sep = "|") else character(),
    score = ifelse(is.na(final_df$involved_sig_hic), 0L, pmin(1000L, final_df$involved_sig_hic)),
    strand = rep(".", nrow(final_df)))
  supported <- which(final_df$involved_sig_hic >= min_region_interactions)
  .WriteTSV(bed, path("Differential_TAD_Boundary_Events.bed"), header = FALSE)
  .WriteTSV(bed[supported, , drop = FALSE], path("MultiInteraction_Supported_Events.bed"),
             header = FALSE)
  summaries <- .WriteEventSummaries(final_df, all_links, coverage, outdir)
  if (generate_plots) GenerateVisualizations(summaries, final_df, outdir)
  writeLines(c(
    paste0("Sample1: ", hic1), paste0("Sample2: ", hic2),
    paste0("Resolution_bp: ", resolution),
    paste0("Extraction_normalization: ", norm),
    paste0("Minimum_nonzero_pixels: ", min_interactions),
    paste0("Interaction_boundary_buffer_bins: ", boundary_buffer_bins),
    paste0("Regulatory_boundary_buffer_bins: ", regulatory_buffer_bins),
    paste0("cCRE_permutations: ", enrichment_permutations),
    paste0("cCRE_annotation_status: ", annotation_status),
    paste0("Random_seed: ", seed),
    paste0("Boundary_matching: ", boundary_matching),
    paste0("Boundary_evidence: ", boundary_evidence),
    if (boundary_evidence == "insulation") c(
      paste0("Insulation_windows_bins: ", paste(insulation_windows, collapse = ",")),
      paste0("Insulation_min_strength_log2: ", insulation_min_strength),
      paste0("Insulation_min_delta_log2: ", insulation_min_delta),
      paste0("Insulation_min_flank_contacts: ", insulation_min_contacts)),
    paste0("Anchor_tolerance_bp: ", anchor_tolerance_bins * resolution),
    paste0("Minimum_shift_bp: ", min_shift_bins * resolution),
    paste0("Maximum_shift_bp: ", match_tolerance_bins * resolution),
    paste0("Large_shift_threshold_bp: ", gap_threshold * resolution),
    paste0("FDR_cutoff: ", fdr_cutoff),
    paste0("Minimum_abs_log2FC: ", min_abs_log2fc),
    paste0("Include_zero_interactions: ", include_zeros),
    if (include_zeros) paste0("One_sided_effect_sensitivity_pseudocounts: ",
                             paste(zero_pseudocounts, collapse = ",")),
    "3D_adjustment: within-chromosome distance-stratified BH",
    "TAD_level: 1",
    paste0("Chromosomes_successful_1D: ", sum(status$status_1d == "ok")),
    paste0("Chromosomes_successful_3D: ", sum(status$status_3d == "ok")),
    paste0("Shared_TAD_covered_bp: ", sum(status$shared_tad_length_bp)),
    paste0("Differential_events: ", nrow(final_df)),
    paste0("Significant_unique_cis_interactions: ", sum(status$significant_interactions)),
    paste0("Significant_unique_cis_interactions_assigned_to_events: ",
           sum(all_links$primary_assignment)),
    paste0("Events_with_at_least_", min_region_interactions, "_associated_interactions: ",
           length(supported)),
    "Design: two input contact maps; descriptive comparisons at the map level."
  ), path("TADmorph3D_Run_Summary.txt"))
  if (startsWith(annotation_status, "failed:")) {
    warning("cCRE annotation ", annotation_status, " See ", log_file, call. = FALSE)
  }
  if (!nrow(final_df)) return(NULL)
  final_df
}

RunTAD_ssf3D_Pipeline <- RunTADmorph3D

# CLI arguments map directly to the public function. Package dependencies apply
# equally to the R and command-line entry points.
.TADmorph3D_CLI <- function(argv) {
  if (!length(argv) || identical(argv, "--help") || identical(argv, "-h")) {
    cat(
      "Usage: Rscript pipeline.r --hic1 A.hic --hic2 B.hic [--outdir DIR] [options]\n",
      "Options take explicit values. Booleans take TRUE or FALSE.\n",
      "Use underscores or hyphens in names. Separate chromosomes or pseudocounts with commas.\n",
      "Key options: --resolution 50000 --boundary-matching optimal --include-zeros TRUE\n",
      "             --anno-bed ccre.bed --ccre-class-col 11 --ccre-id-col 4\n",
      "             --mappability-bed callable.bed --blacklist-bed blacklist.bed\n",
      "             --ccre-strata-bed matched_strata.bed --generate-plots FALSE\n",
      "BED coordinates are 0-based and half-open. Strata BED column 4 supplies\n",
      "a categorical label at the candidate window center.\n",
      "A strata label may combine covariates such as binned GC and mappability.\n",
      "R parameters and defaults:\n", sep = "")
    print(args(RunTADmorph3D))
    return(invisible(NULL))
  }
  if (length(argv) %% 2L) stop("Each option requires one value. See --help.")
  flags <- argv[seq.int(1L, length(argv), by = 2L)]
  if (any(!startsWith(flags, "--"))) stop("Expected a --name before each value.")
  keys <- gsub("-", "_", substring(flags, 3L), fixed = TRUE)
  if (anyDuplicated(keys)) stop("Each option may be supplied once.")
  defaults <- formals(RunTADmorph3D)
  if (any(!keys %in% names(defaults))) {
    stop("Unknown option(s): ", paste(flags[!keys %in% names(defaults)], collapse = ", "))
  }
  values <- setNames(as.list(argv[seq.int(2L, length(argv), by = 2L)]), keys)
  if (!all(c("hic1", "hic2") %in% keys)) stop("--hic1 and --hic2 are required.")
  numeric_optional <- c("min_shift_bins", "ccre_class_col", "ccre_id_col")
  for (key in keys) {
    value <- values[[key]]
    if (key %in% c("chromosomes", "zero_pseudocounts", "insulation_windows")) {
      values[[key]] <- trimws(strsplit(value, ",", fixed = TRUE)[[1L]])
      if (key %in% c("zero_pseudocounts", "insulation_windows")) {
        values[[key]] <- suppressWarnings(as.numeric(values[[key]]))
      }
    } else if (key %in% c("generate_plots", "include_zeros")) {
      if (!toupper(value) %in% c("TRUE", "FALSE")) stop("--", key, " takes TRUE or FALSE.")
      values[[key]] <- toupper(value) == "TRUE"
    } else if (key %in% numeric_optional || is.numeric(defaults[[key]])) {
      values[[key]] <- suppressWarnings(as.numeric(value))
    }
  }
  invisible(do.call(RunTADmorph3D, values))
}

if (sys.nframe() == 0L && any(startsWith(commandArgs(), "--file="))) {
  .TADmorph3D_CLI(commandArgs(trailingOnly = TRUE))
}
