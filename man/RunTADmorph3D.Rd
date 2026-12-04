\name{RunTADmorph3D}
\alias{RunTADmorph3D}
\title{Compare TAD Boundary Geometry and Cis Contacts Between Two Hi-C Maps}
\usage{
RunTADmorph3D(hic1, hic2, outdir = "./TADmorph3D_Results", resolution = 50000, 
    gap_threshold = 5, chromosomes = NULL, anno_bed = NULL, norm = "NONE", 
    min_interactions = 100, match_tolerance_bins = 5, anchor_tolerance_bins = 1, 
    fdr_cutoff = 0.05, min_abs_log2fc = 0.58, include_zeros = FALSE, 
    boundary_buffer_bins = 1, regulatory_buffer_bins = 1.5, enrichment_permutations = 1000, 
    min_region_interactions = 5, generate_plots = TRUE, seed = 1, 
    min_shift_bins = NULL, mappability_bed = NULL, blacklist_bed = NULL, 
    ccre_class_col = NULL, boundary_matching = c("optimal", "reciprocal"), 
    zero_pseudocounts = c(0.5, 1, 2), ccre_id_col = NULL, ccre_strata_bed = NULL, 
    ccre_or_bootstrap = 500L, boundary_evidence = c("geometry_only", 
        "insulation"), insulation_windows = c(4L, 8L), insulation_min_strength = 0.55, 
    insulation_min_delta = 0.35, insulation_min_contacts = 30) 
}
\arguments{
  \item{hic1}{Path to the first Hi-C file, used as the reference map.}
  \item{hic2}{Path to the second Hi-C file on the same genome assembly and bin grid.}
  \item{outdir}{Output directory. Use a separate directory for each run.}
  \item{resolution}{Hi-C bin size in base pairs.}
  \item{gap_threshold}{Minimum displacement labeled large, in bins. It also contributes to the local footprint radius.}
  \item{chromosomes}{Chromosomes to process. NULL selects supported autosomal and sex chromosome labels.}
  \item{anno_bed}{Optional cCRE BED or BED.gz on the same genome assembly.}
  \item{norm}{Input normalization accepted by strawr. NONE extracts unnormalized values.}
  \item{min_interactions}{Minimum pixel count for extraction and 3D testability checks.}
  \item{match_tolerance_bins}{Maximum displacement of a candidate shift, in bins.}
  \item{anchor_tolerance_bins}{Maximum displacement for conserved anchors, in bins.}
  \item{fdr_cutoff}{Cutoff for BH-adjusted contact P values within chromosome and distance strata.}
  \item{min_abs_log2fc}{Minimum absolute finite normalized log2 fold change.}
  \item{include_zeros}{Whether to consider one-sided zero pixels within jointly covered bins.}
  \item{boundary_buffer_bins}{Maximum distance from a contact endpoint to a changed boundary, in bins.}
  \item{regulatory_buffer_bins}{Half-width of a cCRE window, in bins.}
  \item{enrichment_permutations}{Number of draws for each available cCRE background.}
  \item{min_region_interactions}{Reporting threshold for the supported-events BED, counting distinct significant cis contacts across all association classes.}
  \item{generate_plots}{Whether to write summary plots.}
  \item{seed}{Random seed for reproducible permutation analysis.}
  \item{min_shift_bins}{Minimum displacement in bins. NULL uses the integer part of the anchor tolerance plus one.}
  \item{mappability_bed}{Optional BED or BED.gz of eligible mappable regions.}
  \item{blacklist_bed}{Optional BED or BED.gz of regions excluded from annotation windows.}
  \item{ccre_class_col}{Optional one-based BED column containing cCRE class labels.}
  \item{boundary_matching}{Optimal one-to-one coordinate matching or reciprocal nearest-neighbor matching.}
  \item{zero_pseudocounts}{Positive pseudocounts used to report one-sided effect sensitivity.}
  \item{ccre_id_col}{Optional one-based BED column containing cCRE identifiers.}
  \item{ccre_strata_bed}{Optional BED with categorical strata in column 4 for the cCRE background.}
  \item{ccre_or_bootstrap}{Number of bootstrap draws for cCRE odds ratio intervals.}
  \item{boundary_evidence}{Use geometry_only for SpectralTAD coordinates or insulation for multiscale, contrast-supported boundary candidates.}
  \item{insulation_windows}{Insulation window scales in bins.}
  \item{insulation_min_strength}{Minimum insulation peak strength in log2 units.}
  \item{insulation_min_delta}{Minimum same-coordinate between-map insulation contrast in log2 units.}
  \item{insulation_min_contacts}{Minimum contact sum in each flanking window.}
}
\description{Runs a directional comparison of two Hi-C maps.}
\details{Both boundary evidence modes use the same geometric classifier.
Cis-contact adjustment is within chromosome and distance strata.
Coordinates are zero-based and interval ends are exclusive.}
\value{A data frame of differential boundary events or NULL when there are no events.
The function also writes results to the requested output directory.}
