# Run from the directory containing pipeline.R, or pass its path as argument 1.
args <- commandArgs(trailingOnly = TRUE)
source(if (length(args)) args[1L] else "pipeline.R")

shared <- data.frame(start = 0, end = 1200)
geometry <- function(a, b) {
  .Geometry(a, b, "chr1", shared, 50, 50, 100, 250, 250)
}
fusion <- geometry(c(100, 300, 500, 900), c(100, 500, 900))
reverse <- geometry(c(100, 500, 900), c(100, 300, 500, 900))
shift <- geometry(c(100, 300, 900), c(100, 450, 900))
complex <- geometry(c(50, 200, 550, 1100), c(50, 350, 700, 1100))
tied <- geometry(c(50, 200, 500, 1100), c(50, 350, 1100))
distant <- geometry(c(50, 200, 1100), c(50, 700, 1100))
local <- geometry(c(100, 950), c(200, 1050))
stable <- geometry(c(100, 300), c(150, 300))
stopifnot(fusion$events$region_type == "fusion", fusion$boundaries$role == "lost",
          reverse$events$region_type == "separation", reverse$boundaries$role == "gained",
          shift$events$region_type == "shift", shift$events$mean_boundary_shift_bp == 150,
          all(shift$boundaries$partner_boundary_id == rev(shift$boundaries$boundary_id)),
          complex$events$region_type == "complex", complex$events$n_shift_pairs == 2,
          tied$events$region_type == "complex", tied$events$n_shift_pairs == 0,
          all(grepl("^unresolved_", tied$boundaries$role)),
          distant$events$region_type == "complex", distant$events$n_shift_pairs == 0,
          nrow(local$events) == 2, all(local$events$region_type == "shift"),
          nrow(stable$events) == 0)
stopifnot(identical(.SharedDomains(data.frame(start = 0, end = 100),
                                 data.frame(start = 100, end = 200))$start, numeric()))
stopifnot(identical(.SharedDomains(data.frame(start = 0, end = 100),
                                 data.frame(start = c(10, 40), end = c(20, 60)))$end,
                    c(20, 60)))
pairs <- MatchBoundaries(c(100, 150), 150, 50)
stopifnot(nrow(pairs) == 1L, pairs$sample1 == 150)
adj <- .AdjustChromosomeDistances(c(.02, .04, .03, NA), c(1, 1, 2, 2))
stopifnot(isTRUE(all.equal(adj$p, c(.04, .04, .03, NA_real_))))
tail_strata <- .AdjustChromosomeDistances(rep(.04, 10), 1:10)$stratum
stopifnot(tail_strata[9] == "9", tail_strata[10] == ">9")

geom <- geometry(c(100, 300, 500, 900), c(100, 500, 700, 900))
sig <- data.frame(chr = "chr1", x = c(200, 50, 250), y = c(750, 1000, 260),
                  log2FC = 1, contact_presence = "both", effect_direction = "higher_in_sample2")
sig$interaction_id <- .PixelID(sig$chr, sig$x, sig$y)
sig$span_bp <- sig$y - sig$x
joined <- Integrate1D3D(geom$events, geom$boundaries, sig, 50, TRUE)
links <- joined$events_to_interactions
stopifnot(sum(links$interaction_id == sig$interaction_id[1]) == 2,
          sum(links$primary_assignment) == 2,
          !anyDuplicated(links$interaction_id[links$primary_assignment]),
          !sig$interaction_id[2] %in% links$interaction_id,
          all(joined$boundaries_to_interactions$position %in% c(300, 700)),
          max(joined$events$max_span_boundary_spanning_bp) == 550)
failed <- Integrate1D3D(geom$events, geom$boundaries, .EmptyInteractions(), 50, FALSE)
stopifnot(all(is.na(failed$events$involved_sig_hic)))
out <- tempfile()
dir.create(out)
summaries <- .WriteEventSummaries(joined$events, links,
                         list(chr1 = list(domains = shared)), out)
stopifnot(sum(summaries$lengths$length_bp) == 1200,
          sum(summaries$interactions$unique_assigned_interactions) == 2,
          sum(summaries$interactions$event_interaction_links) == 3)
stopifnot(identical(.ValidOffsets(c(1, 3), c(TRUE, FALSE, TRUE, FALSE)), c(0L, 2L)))

if (requireNamespace("IRanges", quietly = TRUE) && requireNamespace("S4Vectors", quietly = TRUE)) {
  bed <- file.path(out, "ccre.bed")
  writeLines(c("track name=synthetic", "1\t275\t315\tdELS", "chr1\t275\t315\tpELS",
               "chr1\t310\t320\tPLS", "chr1\t590\t600\tCTCF-only"), bed)
  mask <- file.path(out, "mappable.bed")
  writeLines("chr1\t100\t1100", mask)
  black <- file.path(out, "blacklist.bed")
  writeLines("chr1\t630\t650", black)
  result <- AnnotateBoundaries(joined$events, geom$boundaries,
    list(chr1 = list(ranges = shared, anchors = c(150, 500, 900, 1000))),
    bed, c(chr1 = 1200), 50, 1.5, 100, 9, out, mask, black, 4)
  observed <- utils::read.delim(file.path(out, "cCRE_Unique_Observed_Overlaps.tsv"))
  enrich <- utils::read.delim(file.path(out, "cCRE_Enrichment.tsv"))
  stopifnot(nrow(observed) == 2L, sum(observed$enhancer_like) == 1L,
            sum(result$boundaries$enrichment_eligible) == 1L,
            nrow(enrich) == 10L, all(enrich$status == "ok"),
            all(enrich$empirical_p > 0),
            isTRUE(all.equal(enrich$p_adj_permutation_BH, p.adjust(enrich$empirical_p, "BH"))))
  writeLines("chr1\t225\t375", mask)
  AnnotateBoundaries(joined$events, geom$boundaries,
    list(chr1 = list(ranges = shared, anchors = numeric())),
    bed, c(chr1 = 1200), 50, 1.5, 100, 9, out, mask, black, 4)
  enrich <- utils::read.delim(file.path(out, "cCRE_Enrichment.tsv"))
  stopifnot(all(is.na(enrich$empirical_p)), "no_nonidentity_offset" %in% enrich$status,
            "insufficient_conserved_controls" %in% enrich$status)
} else {
  message("IRanges/S4Vectors unavailable; cCRE overlap checks skipped.")
}
message("Synthetic checks passed.")
