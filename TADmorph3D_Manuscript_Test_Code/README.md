# TADmorph3D manuscript reproduction code

This directory contains the scripts used to reproduce the TADmorph3D software article. Run the commands below from this directory. The simulation scripts regenerate contact matrices using fixed random seeds. Obtain the pinned analysis script and the original Hi-C files separately.

## Scripts and manuscript outputs

| Manuscript item | Script | Main outputs |
| --- | --- | --- |
| Fig. 1. Schematic of the four geometric event classes | `schematic/draw_geometry.py` | `event-geometry.svg` |
| Fig. 2 and Fig. S1. Pooled and noise-stratified precision–recall curves | `insulation_vs_TADCompare/scan_PR_TADCompare_call_types.R` | `Fig_PR_type_sensitivity_pooled`, `Fig_PR_type_sensitivity_by_noise`, and separate curves for the full call sets |
| Table 1 and candidate-boundary analysis | `insulation_vs_TADCompare/diagnose_TADCompare_gap.R` and `insulation_vs_TADCompare/build_table_1.R` | `Table_1.tsv`, unmatched coordinates, and a breakdown of true changes missed in the `pre_tads` analysis |
| Fig. 3 and Fig. S2. Strict four-class event recovery and boundary-coordinate recovery | `insulation_vs_TADCompare/benchmark_insulation_vs_TADCompare.R` | `Fig3_TADmorph3D_strict_event_recovery`, `Fig2_synthetic_boundary_detection_full_input_tol0bin`, and `10_strict_event_recovery.tsv` |
| Fig. 4. HCT116 CTCF depletion case study | `gse179542/run_GSE179542_real_validation.R` and `gse179542/plot_GSE179542_aligned_scales.R` | Chromosome-level summaries, coordinate agreement, locus-associated contacts, and `Fig_GSE179542_aligned_scales.pdf` |
| Basic regression checks | `tests/test_pipeline_synthetic.R` | Checks for geometric matching, event–contact assignment, and optional cCRE annotation |

Use `scan_PR_insulation_vs_TADCompare.R` to compare the full call sets. Fig. 2 and Fig. S1 show three curves, including the sensitivity analysis that excludes TADCompare calls labelled `Strength Change`.

The `expected/` directory contains the reference output tables used in the manuscript, including the Fig. 2 PR points, inputs to Table 1, strict event-recovery statistics, and chromosome-level summaries for the real-data case. The TGIF reference coordinates and truth labels are in `insulation_vs_TADCompare/TGIF_reference/`. See that directory's `PROVENANCE.txt` for the source and licence.

## 1. Simulation benchmarks

Install R, TADCompare, SpectralTAD, HiCcompare, and ggplot2. The TGIF benchmark recorded TADCompare 1.24.0, SpectralTAD 1.30.0, HiCcompare 1.36.0, and ggplot2 4.0.4. Results may vary with dependency versions. The random seed is `2026`.

Download `pipeline.R` from the [pinned manuscript snapshot](https://github.com/MSN-06S-SPEC-3/TADmorph3D/tree/c4ea2c69826f788ddac467d0795f0afd654ecb8c/R). Check the unmodified file with `tools::md5sum("D:/TADmorphconstruct/pipeline.R")`. The expected MD5 is `a8d909fa621f6fb0b12be2a497055020`. Replace the example path with the location of that file on your computer.

```powershell
Rscript run_manuscript_tests.R quick "D:/TADmorphconstruct/pipeline.R"
Rscript run_manuscript_tests.R simulation "D:/TADmorphconstruct/pipeline.R"
```

The `quick` command runs one TGIF map pair at one noise level and one replicate per synthetic condition to check the dependencies and workflow. The `simulation` command uses the manuscript settings and writes outputs to `results/` under this directory.

To run the analyses separately in RStudio, copy the verified script to `insulation_vs_TADCompare/pipeline.r` and run:

```r
source("insulation_vs_TADCompare/benchmark_insulation_vs_TADCompare.R")
sim <- run_insulation_tadcompare(root = getwd())

source("insulation_vs_TADCompare/scan_PR_TADCompare_call_types.R")
pr <- run_tadcompare_type_audit(root = getwd())

source("insulation_vs_TADCompare/diagnose_TADCompare_gap.R")
gap <- run_tadcompare_gap_diagnostic(root = getwd())

source("insulation_vs_TADCompare/build_table_1.R")
build_table_1(gap, pr, file.path(gap, "Table_1.tsv"))
```

To rebuild Table 1 from the manuscript's reference outputs, run:

```r
source("insulation_vs_TADCompare/build_table_1.R")
build_table_1("expected/tgif_candidates", "expected/tgif_pr", "Table_1.tsv")
```

## 2. HCT116 case study for Fig. 4

Install the TADmorph3D package version that supports the `boundary_evidence` argument, its dependencies, strawr, and TADCompare. Download the two pooled matrices from [GSE179542](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE179542) and retain their original names.

- `GSE179542_Con_HiC.combined.hic`
- `GSE179542_IAA_HiC.combined.hic`

```powershell
Rscript run_manuscript_tests.R gse179542 "D:/GSE"
```

The analysis compares control and CTCF-depleted Hi-C maps on chromosome 8 at 50 kb resolution, with control as the reference. Outputs are written to `results/` under the data directory. Fig. 4 shows event `8_EV00015` and the boundary at `109900000` bp. To run the analysis and plotting separately, pass the output path returned by `run_GSE179542_validation()` as `run_dir`. You can also supply an existing, complete results directory.

```r
source("gse179542/run_GSE179542_real_validation.R")
source("gse179542/plot_GSE179542_aligned_scales.R")
run_dir <- run_GSE179542_validation("D:/GSE")
plot_GSE179542_aligned_scales(
  "D:/GSE", run_dir = run_dir, event_id = "8_EV00015", boundary_bp = 109900000
)
```

## 3. Basic regression checks and schematic

```powershell
Rscript tests/test_pipeline_synthetic.R "D:/TADmorphconstruct/pipeline.R"
python schematic/draw_geometry.py
```

The optional cCRE checks require IRanges and S4Vectors. The Fig. 1 drawing script uses the Python standard library.
