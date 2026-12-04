library(TADmorph3D)
stopifnot(is.function(RunTADmorph3D), "boundary_evidence" %in% names(formals(RunTADmorph3D)))
geometry <- getFromNamespace(".Geometry", "TADmorph3D")
run_geometry <- function(a, b) {
  geometry(a, b, "chr8", data.frame(start = 0, end = 100),
           1, 1, 2, 5, 5, "optimal")
}
stopifnot(identical(run_geometry(c(30, 65), 30)$events$region_type, "fusion"))
stopifnot(identical(run_geometry(30, c(30, 65))$events$region_type, "separation"))
stopifnot(identical(run_geometry(30, 34)$events$region_type, "shift"))
# Add conserved anchors on both sides to put the shift and loss in one group.
change <- run_geometry(c(5, 30, 65, 95), c(5, 34, 95))
stopifnot(identical(change$events$region_type, "complex"),
          change$events$n_shift_pairs == 1L, change$events$n_unmatched_sample1 == 1L,
          any(change$boundaries$role == "shift_before" & change$boundaries$shift_bp == 4))
