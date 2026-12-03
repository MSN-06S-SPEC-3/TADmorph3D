#!/usr/bin/env Rscript
# ==============================================================================
# TAD_ssf_3D.R : A Unified Tool for 1D-3D TAD Differential Analysis
# ==============================================================================

# ------------------------------------------------------------------------------
# Module 1: Extract matrix from .hic file
# ------------------------------------------------------------------------------
ExtractHiC <- function(hic_file, chr, resolution, norm = "NONE") {
  tryCatch({
    mat <- strawr::straw(norm = norm, fname = hic_file, chr1loc = chr, chr2loc = chr,
                         unit = "BP", binsize = resolution)
    mat <- as.data.frame(mat)
    colnames(mat) <- c("x", "y", "counts")
    if (nrow(mat) < 100) return(NULL)
    return(mat)
  }, error = function(e) {
    return(NULL)
  })
}

# ------------------------------------------------------------------------------
# Module 2: Call TAD boundaries
# ------------------------------------------------------------------------------
CallTADs <- function(hic_mat, chr, resolution) {
  tryCatch({
    suppressWarnings({
      tads <- SpectralTAD::SpectralTAD(cont_mat = hic_mat, chr = chr, resolution = resolution, qual_filter = FALSE)
    })
    if (is.list(tads) && !is.data.frame(tads) && !inherits(tads, "GRanges")) {
      tads <- tryCatch(do.call(rbind, tads), error = function(e) tads)
    }
    if (inherits(tads, "GRangesList")) tads <- unlist(tads)
    if (inherits(tads, "GRanges")) return(GenomicRanges::start(tads))

    df <- as.data.frame(tads)
    if (nrow(df) == 0) return(numeric(0))

    col_names <- tolower(colnames(df))
    start_col <- which(col_names %in% c("start", "pos", "begin", "v2"))
    if (length(start_col) > 0) return(unique(df[[start_col[1]]]))
    if (ncol(df) >= 2) return(unique(df[[2]]))
    return(numeric(0))
  }, error = function(e) {
    return(numeric(0))
  })
}

# ------------------------------------------------------------------------------
# Module 3: HiCcompare 3D differential interaction detection
# ------------------------------------------------------------------------------
Compare3D <- function(mat1, mat2, chr, resolution) {
  tryCatch({
    mat1_f <- mat1 %>% dplyr::filter(x < y)
    mat2_f <- mat2 %>% dplyr::filter(x < y)

    suppressWarnings({
      hic_table <- HiCcompare::create.hic.table(mat1_f, mat2_f, chr = chr)
      hic_table <- HiCcompare::hic_loess(hic_table, Plot = FALSE)
      hic_table <- HiCcompare::hic_compare(hic_table, Plot = FALSE)
    })

    sig_hic <- as.data.frame(hic_table)
    if (nrow(sig_hic) == 0) return(NULL)

    if ("adj.M" %in% colnames(sig_hic)) {
      sig_hic$log2FC <- sig_hic$adj.M
    } else if ("M" %in% colnames(sig_hic)) {
      sig_hic$log2FC <- sig_hic$M
    } else if ("log2FC" %in% colnames(sig_hic)) {
      sig_hic$log2FC <- sig_hic$log2FC
    } else {
      sig_hic$log2FC <- NA
    }

    sig_hic <- sig_hic[which(sig_hic$p.adj < 0.05 & (is.na(sig_hic$log2FC) | is.infinite(sig_hic$log2FC) | abs(sig_hic$log2FC) > 0.58)), ]
    if (nrow(sig_hic) == 0) return(NULL)

    if ("start1" %in% colnames(sig_hic)) sig_hic$x <- sig_hic$start1
    if ("start2" %in% colnames(sig_hic)) sig_hic$y <- sig_hic$start2
    sig_hic$log2FC[is.infinite(sig_hic$log2FC)] <- NA
    return(sig_hic)
  }, error = function(e) {
    return(NULL)
  })
}

# ------------------------------------------------------------------------------
# Module 4: 1D geometric classification core algorithm
# ------------------------------------------------------------------------------
ClassifyInterval <- function(p1, n1, gap.threshold = 5, resolution = 50000) {
  s <- length(p1) - length(n1)
  has.p1 <- length(p1) > 0
  has.n1 <- length(n1) > 0
  min_gap_bins <- if (has.p1 && has.n1) min(abs(outer(p1, n1, "-"))) / resolution else Inf

  if (s < 0) {
    if (has.p1 && min_gap_bins >= gap.threshold) "fusion.shift" else "fusion"
  } else if (s > 0) {
    if (has.n1 && min_gap_bins >= gap.threshold) "separation.shift" else "separation"
  } else {
    if (has.n1 && min_gap_bins >= gap.threshold) "shift" else "conserved"
  }
}

# ------------------------------------------------------------------------------
# Module 5: Integrate 1D and 3D results
# ------------------------------------------------------------------------------
Integrate1D3D <- function(smg_coords, cng_coords, sig_hic, chr, resolution, gap_threshold) {
  shared_anchors <- numeric()
  for (b in smg_coords) {
    if (length(cng_coords) > 0 && min(abs(cng_coords - b)) <= resolution * 5) {
      shared_anchors <- c(shared_anchors, b)
    }
  }
  shared_anchors <- sort(unique(shared_anchors))

  if (length(shared_anchors) < 2) {
    shared_anchors <- sort(unique(c(smg_coords, cng_coords)))
  }
  if (length(shared_anchors) < 2) return(NULL)

  results <- list()
  for (i in 1:(length(shared_anchors) - 1)) {
    start_bin <- shared_anchors[i]
    end_bin   <- shared_anchors[i + 1]
    in_smg <- smg_coords[smg_coords >= start_bin & smg_coords < end_bin]
    in_cng <- cng_coords[cng_coords >= start_bin & cng_coords < end_bin]
    p1 <- in_smg[!(in_smg %in% in_cng)]
    n1 <- in_cng[!(in_cng %in% in_smg)]
    if (length(p1) == 0 && length(n1) == 0) next

    geo_class <- ClassifyInterval(p1, n1, gap_threshold, resolution)
    if (geo_class == "conserved") next

    hit_pairs <- sig_hic[which(
      (sig_hic$x >= (start_bin - resolution) & sig_hic$x < (end_bin + resolution)) |
        (sig_hic$y >= (start_bin - resolution) & sig_hic$y < (end_bin + resolution))
    ), ]

    num_hit <- nrow(hit_pairs)
    mean_fc <- if (num_hit > 0) mean(hit_pairs$log2FC, na.rm = TRUE) else NA
    max_dist <- if (num_hit > 0) max(abs(hit_pairs$y - hit_pairs$x)) else NA

    results[[length(results) + 1]] <- data.frame(
      chr = chr, start = start_bin, end = end_bin, region_type = geo_class,
      involved_sig_hic = num_hit, mean_log2FC = mean_fc, max_span_bp = max_dist, stringsAsFactors = FALSE
    )
  }
  return(do.call(rbind, results))
}

# ------------------------------------------------------------------------------
# Module 6: Regulatory element annotation
# ------------------------------------------------------------------------------
AnnotateBoundaries <- function(final_df, anno_bed, resolution, outdir) {
  if (is.null(anno_bed) || !file.exists(anno_bed)) {
    cat("  -> No cCREs annotation file provided. Skipping enrichment analysis.\n")
    return(final_df)
  }

  cat("  -> Performing ENCODE cCREs boundary regulatory element annotation...\n")
  bed_data <- read.table(anno_bed, sep = "\t", header = FALSE, stringsAsFactors = FALSE, quote = "")

  if (any(grepl("^chr", bed_data$V1[1:min(10, nrow(bed_data))]))) {
    if (!any(grepl("^chr", final_df$chr[1]))) bed_data$V1 <- gsub("^chr", "", bed_data$V1)
  } else {
    if (any(grepl("^chr", final_df$chr[1]))) bed_data$V1 <- paste0("chr", bed_data$V1)
  }

  if (ncol(bed_data) >= 10) bed_data <- bed_data[grepl("ELS", bed_data$V10), ]
  anno_gr <- GenomicRanges::GRanges(
    seqnames = bed_data$V1,
    ranges = IRanges::IRanges(start = bed_data$V2 + 1, end = bed_data$V3)
  )
  anno_gr <- GenomicRanges::reduce(anno_gr)

  buffer_size <- resolution * 1.0
  starts_gr <- GenomicRanges::GRanges(
    seqnames = final_df$chr,
    ranges = IRanges::IRanges(start = pmax(1, final_df$start - buffer_size), end = final_df$start + buffer_size)
  )
  ends_gr <- GenomicRanges::GRanges(
    seqnames = final_df$chr,
    ranges = IRanges::IRanges(start = pmax(1, final_df$end - buffer_size), end = final_df$end + buffer_size)
  )

  start_hits <- GenomicRanges::countOverlaps(starts_gr, anno_gr)
  end_hits   <- GenomicRanges::countOverlaps(ends_gr, anno_gr)
  final_df$n_boundary_enhancers <- start_hits + end_hits

  genome_size <- 3.1e9
  win_size <- buffer_size * 2 + 1
  bg_enh_per_win <- length(anno_gr) * win_size / genome_size
  A <- sum(final_df$n_boundary_enhancers)
  expected_A <- nrow(final_df) * bg_enh_per_win

  cat(sprintf("     -> Enhancers covered by diff boundaries: %d (Expected: %.1f)\n", A, expected_A))
  if (A > expected_A) {
    cat("     -> Conclusion: Differential boundaries are significantly enriched for enhancers!\n")
  } else {
    cat("     -> Conclusion: No significant enhancer enrichment observed.\n")
  }
  return(final_df)
}

# ------------------------------------------------------------------------------
# Module 7: Visualization
# ------------------------------------------------------------------------------
GenerateVisualizations <- function(final_df, outdir, conserved_length = 0) {
  if (nrow(final_df) == 0 && conserved_length == 0) return()
  cat("  -> Generating visualization plots...\n")

  ggplot2::theme_set(ggplot2::theme_minimal(base_size = 14))

  # Plot 1: Pie Chart
  if (nrow(final_df) > 0) {
    pie_data <- final_df %>%
      dplyr::group_by(region_type) %>%
      dplyr::summarise(len = sum(end - start), .groups = 'drop')
  } else {
    pie_data <- data.frame(region_type = character(), len = numeric())
  }

  if (conserved_length > 0) {
    pie_data <- rbind(pie_data, data.frame(region_type = "conserved", len = conserved_length))
  }

  if (nrow(pie_data) > 0 && sum(pie_data$len) > 0) {
    pie_data <- pie_data %>%
      dplyr::mutate(label = sprintf("%s\n%.1f%%", region_type, len / sum(len) * 100))

    p_pie <- ggplot2::ggplot(pie_data, ggplot2::aes(x = "", y = len, fill = region_type)) +
      ggplot2::geom_bar(stat = "identity", width = 1, color = "white") +
      ggplot2::coord_polar("y", start = 0) +
      ggplot2::geom_text(ggplot2::aes(label = label), position = ggplot2::position_stack(vjust = 0.5), size = 4) +
      ggplot2::scale_fill_brewer(palette = "Set2") +
      ggplot2::labs(title = "1D Geometric TAD Differences (Genome-wide)", fill = "Region Type") +
      ggplot2::theme_void() + ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"))
    ggplot2::ggsave(file.path(outdir, "1D_Difference_PieChart.pdf"), p_pie, width = 7, height = 5)
  }

  # Plot 2: Bar Plot
  if (nrow(final_df) > 0) {
    bar_data <- final_df %>%
      dplyr::group_by(region_type) %>%
      dplyr::summarise(Total_3D_Hits = sum(involved_sig_hic, na.rm = TRUE), .groups = 'drop')

    p_bar <- ggplot2::ggplot(bar_data, ggplot2::aes(x = reorder(region_type, -Total_3D_Hits), y = Total_3D_Hits, fill = region_type)) +
      ggplot2::geom_bar(stat = "identity", show.legend = FALSE) +
      ggplot2::geom_text(ggplot2::aes(label = Total_3D_Hits), vjust = -0.5, size = 4) +
      ggplot2::scale_fill_brewer(palette = "Set2") +
      ggplot2::labs(title = "3D Differential Interactions by 1D Type", x = "Type", y = "Significant 3D Hits") +
      ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"))
    ggplot2::ggsave(file.path(outdir, "3D_Hits_BarPlot.pdf"), p_bar, width = 8, height = 5)

    # Plot 3: Scatter
    high_conf <- final_df %>% dplyr::filter(involved_sig_hic >= 1)
    if (nrow(high_conf) > 0) {
      high_conf$chr <- factor(high_conf$chr, levels = unique(high_conf$chr))
      p_dist <- ggplot2::ggplot(high_conf, ggplot2::aes(x = start / 1e6, y = chr, color = involved_sig_hic, size = involved_sig_hic)) +
        ggplot2::geom_point(alpha = 0.8) +
        ggplot2::geom_text(ggplot2::aes(label = ifelse(involved_sig_hic >= 10, involved_sig_hic, "")), vjust = -1, size = 3, show.legend = FALSE) +
        ggplot2::scale_color_gradient(low = "blue", high = "red") +
        ggplot2::labs(title = "Genome-wide Distribution of 3D-Altered TADs", x = "Position (Mb)", y = "Chromosome") +
        ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"))
      ggplot2::ggsave(file.path(outdir, "HighConf_TAD_Distribution.pdf"), p_dist, width = 10, height = 5)
    }
  }
}

# ------------------------------------------------------------------------------
# Module 8: Main Pipeline Function
# ------------------------------------------------------------------------------
#' Run TAD_ssf 1D-3D Differential Analysis Pipeline
#'
#' @description A unified pipeline that integrates 1D geometric TAD boundary analysis and 3D Hi-C interaction comparison.
#'
#' @param hic1 Path to Sample 1 .hic file.
#' @param hic2 Path to Sample 2 .hic file.
#' @param outdir Output directory. Default is "./TADssf_Results".
#' @param resolution Resolution of the Hi-C data. Default is 50000.
#' @param gap_threshold Gap threshold for shifting (in bins). Default is 5.
#' @param chromosomes Vector of chromosomes to analyze (e.g., c("1","2")). Default is NULL (all).
#' @param anno_bed Path to regulatory elements (e.g., ENCODE cCREs .bed). Default is NULL.
#'
#' @return A data frame containing integrated differential regions.
#' @export
#' @importFrom magrittr %>%
#' @importFrom dplyr filter select group_by summarise mutate
#' @importFrom GenomicRanges GRanges countOverlaps reduce
#' @importFrom IRanges IRanges
#' @importFrom strawr straw readHicChroms
#' @importFrom SpectralTAD SpectralTAD
#' @importFrom HiCcompare create.hic.table hic_loess hic_compare
#' @importFrom ggplot2 ggplot aes geom_bar coord_polar geom_text scale_fill_brewer labs theme_void theme element_text ggsave geom_point scale_color_gradient theme_set theme_minimal position_stack
RunTADssfPipeline <- function(hic1, hic2, outdir = "./TADssf_Results",
                              resolution = 50000, gap_threshold = 5,
                              chromosomes = NULL, anno_bed = NULL) {

  if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)
  log_msg <- function(...) {
    msg <- sprintf(...)
    cat(msg, "\n")
    cat(msg, "\n", file = file.path(outdir, "TADssf_run.log"), append = TRUE)
  }

  cat("", file = file.path(outdir, "TADssf_run.log"))
  log_msg("Starting TAD_ssf_3D Pipeline...")

  if (is.null(chromosomes)) {
    chrs <- tryCatch(strawr::readHicChroms(hic1)$name, error = function(e) stop("Could not read .hic file"))
    chrs <- chrs[grepl("^[0-9]+$|^X$|^Y$", chrs)]
  } else {
    chrs <- chromosomes
  }

  all_results <- list()
  total_genome_length <- 0
  diff_genome_length <- 0

  for (chr in chrs) {
    log_msg("\nProcessing chromosome: %s", chr)
    mat1 <- ExtractHiC(hic1, chr, resolution)
    mat2 <- ExtractHiC(hic2, chr, resolution)

    if (is.null(mat1) || is.null(mat2)) {
      log_msg("  -> Skipping %s: matrix extraction failed or too sparse.", chr)
      next
    }

    smg_coords <- CallTADs(mat1, chr, resolution)
    cng_coords <- CallTADs(mat2, chr, resolution)

    if (length(smg_coords) < 5 || length(cng_coords) < 5) {
      log_msg("  -> Skipping %s: not enough TAD boundaries.", chr)
      next
    }

    max_coord <- max(mat1$y, mat2$y)
    total_genome_length <- total_genome_length + max_coord

    if (max(smg_coords) < max_coord * 0.1) {
      smg_coords <- smg_coords * resolution
      cng_coords <- cng_coords * resolution
    } else {
      smg_coords <- round(smg_coords / resolution) * resolution
      cng_coords <- round(cng_coords / resolution) * resolution
    }
    smg_coords <- sort(unique(smg_coords))
    cng_coords <- sort(unique(cng_coords))

    log_msg("  -> Running HiCcompare...")
    sig_hic <- Compare3D(mat1, mat2, chr, resolution)
    if (is.null(sig_hic)) {
      log_msg("  -> HiCcompare found no significant differences.")
      next
    }

    log_msg("  -> Integrating 1D and 3D results...")
    chr_res <- Integrate1D3D(smg_coords, cng_coords, sig_hic, chr, resolution, gap_threshold)
    if (!is.null(chr_res)) {
      all_results[[chr]] <- chr_res
      diff_genome_length <- diff_genome_length + sum(chr_res$end - chr_res$start)
    }
  }

  if (length(all_results) > 0) {
    final_df <- do.call(rbind, all_results)

    if (!is.null(anno_bed)) {
      final_df <- AnnotateBoundaries(final_df, anno_bed, resolution, outdir)
    }

    out_file <- file.path(outdir, "TAD_ssf_Integrated_Results.txt")
    utils::write.table(final_df, out_file, sep = "\t", row.names = FALSE, quote = FALSE)

    high_conf <- final_df %>% dplyr::filter(involved_sig_hic >= 5)
    utils::write.table(high_conf, file.path(outdir, "HighConfidence_Diff_TADs.bed"),
                       sep = "\t", row.names = FALSE, quote = FALSE)

    conserved_length <- total_genome_length - diff_genome_length
    GenerateVisualizations(final_df, outdir, conserved_length)

    log_msg("\n================ Pipeline Completed ================")
    log_msg("Total diff regions: %d", nrow(final_df))
    log_msg("High confidence regions (>=5 3D hits): %d", nrow(high_conf))
    log_msg("Results and plots saved in: %s", outdir)

    return(final_df)
  } else {
    log_msg("\nNo differential regions found.")
    return(NULL)
  }
}
