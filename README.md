[README.md](https://github.com/user-attachments/files/35971220/README.md)
# TADmorph3D

TADmorph3D is an R package for comparing topologically associating domain (TAD) boundaries between two Hi-C maps. It matches boundaries one-to-one, classifies local changes as fusion, separation, shift or complex rearrangement, and links altered boundaries to specific differential cis contacts. Boundary events remain in the output when no significant differential contacts are detected. Optional candidate cis-regulatory element (cCRE) annotation summarizes overlap and enrichment near changed boundaries.

[Installation](#installation) · [Quick start](#quick-start) · [Method](#how-it-works) · [Outputs](#outputs) · [Validation](#validation) · [Reproduce the figures](#reproduce-the-manuscript-figures)

## How it works

<img width="1160" height="724" alt="01-event-geometry" src="https://github.com/user-attachments/assets/3800268b-4f32-4309-9a85-cd43be940548" />

SpectralTAD calls level-1 domains independently in each map. TADmorph3D compares boundaries within their shared domain coverage. The default `geometry_only` mode uses SpectralTAD boundary coordinates. The `insulation` mode screens candidate coordinates using local contact insulation at two window scales. Both modes use the same geometric matching and event classification.

Conserved boundary pairs anchor local comparisons. The matcher pairs eligible displacements one-to-one and records signed shifts and sample-specific boundaries. Sample 1 defines the reference direction.

| Class | Change from sample 1 to sample 2 |
| --- | --- |
| **Fusion** | Changed boundaries in the local group are lost |
| **Separation** | Changed boundaries in the local group are gained |
| **Shift** | One changed boundary in each map forms an eligible displacement pair |
| **Complex** | Both maps have changed boundaries and the group cannot be represented by a single shift |

HiCcompare normalizes and tests cis contacts chromosome by chromosome. Contact P values are adjusted within chromosome-specific distance strata. Detailed output distinguishes contacts associated with the event interval, contacts near altered boundaries, and contacts spanning those boundaries. Primary event assignments support deduplicated contact summaries.

## Installation

Install the core dependencies in R. Install `ggplot2` for plots, and `IRanges` plus `S4Vectors` for cCRE annotation.

```r
install.packages(c("BiocManager", "strawr", "ggplot2"))
BiocManager::install(c("SpectralTAD", "HiCcompare"), ask = FALSE, update = FALSE)

# Optional, for cCRE annotation
BiocManager::install(c("IRanges", "S4Vectors"), ask = FALSE, update = FALSE)
```

To install from GitHub, use the slug shown on the repository homepage. The example uses `TADmorph3D` as the repository name. If the repository still uses `TADssf3D`, substitute that slug in the installation command.

```r
install.packages("remotes")
remotes::install_github(
  "MSN-06S-SPEC-3/TADmorph3D",
  ref = "main",
  dependencies = FALSE,
  upgrade = "never"
)
```

If you have the built R source package, select the `TADmorph3D_0.1.0.tar.gz` file using the command below.

```r
install.packages(file.choose(), repos = NULL, type = "source")
```

## Quick start

Provide two `.hic` files in the same genome assembly with the requested bin size. This example uses the pooled HCT116 control and auxin-induced CTCF depletion maps from [GSE179542](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE179542). Place both files in `data/`. The example uses hg19 chromosome 8 at 50 kb and treats the control map as sample 1.

```r
library(TADmorph3D)

hic_a <- file.path("data", "GSE179542_Con_HiC.combined.hic")
hic_b <- file.path("data", "GSE179542_IAA_HiC.combined.hic")
resolution <- 50000L

stopifnot(file.exists(hic_a), file.exists(hic_b))
stopifnot(all(vapply(c(hic_a, hic_b), function(path) {
  resolution %in% as.numeric(strawr::readHicBpResolutions(path))
}, logical(1))))

events <- RunTADmorph3D(
  hic1 = hic_a,
  hic2 = hic_b,
  outdir = file.path("results", "HCT116_chr8_insulation"),
  chromosomes = "chr8",
  resolution = resolution,
  norm = "NONE",
  boundary_evidence = "insulation",
  boundary_matching = "optimal",
  include_zeros = FALSE,
  seed = 2026L,
  generate_plots = TRUE
)
```

Use `?RunTADmorph3D` for the full argument list. Choose `boundary_evidence = "insulation"` to match the manuscript benchmarks. For optional cCRE annotation, supply `anno_bed` in the same assembly as both maps. `mappability_bed` and `blacklist_bed` can restrict eligible annotation windows. The interface compares two maps per run. Replicate-level inference requires a separate analysis.

## Outputs

| File | Contents |
| --- | --- |
| `Chromosome_Analysis_Status.tsv` | Per-chromosome status of boundary analysis and contact testing |
| `TADmorph3D_1D_Boundary_Events.tsv` | Event classes and genomic intervals |
| `TADmorph3D_Changed_Boundaries.tsv` | Changed coordinates, operation roles, and paired displacements |
| `TADmorph3D_Conserved_Boundary_Pairs.tsv` | Matched conserved anchors |
| `TADmorph3D_Boundary_Insulation.tsv` | Boundary scores and evidence in insulation mode |
| `TADmorph3D_3D_Differential_Interactions.tsv` | Significant cis contacts and primary event IDs where available |
| `TADmorph3D_Event_Interaction_Links.tsv` and `TADmorph3D_Boundary_Interaction_Links.tsv` | Detailed links from each event or changed boundary to contacts |
| `Differential_TAD_Boundary_Events.bed` | Event intervals for genome browsers |
| `cCRE_Enrichment.tsv` | Optional permutation enrichment by annotation class and background |

## Validation

### Differential boundary detection

Contact maps were resimulated at 40 kb using published TGIF boundary truth. Called coordinates were matched exactly and one-to-one to truth. At the default thresholds used in the benchmark, insulation-supported TADmorph3D achieved **89.9% precision and 86.1% recall**, and native TADCompare achieved **27.7% precision and 86.0% recall**. The threshold scan includes TADCompare with and without calls labelled `Strength Change`. These are boundary-coordinate metrics under the tested simulation conditions.

<img width="2048" height="1492" alt="02-tgif-precision-recall" src="https://github.com/user-attachments/assets/4a62703d-f515-4e40-b714-1f80c33e3d4d" />

### Four-class event recovery

At 50 kb, the insulation-supported mode exactly recovered **32 of 32** changed windows at baseline and **26 of 32** with lower depth and weaker domain contrast. In the latter condition it recovered **8/8 fusions**, **8/8 separations**, **5/8 shifts** and **5/8 complex events**. Exact recovery required the correct class and all prespecified boundary operations at their expected coordinates, without extra calls in the window.

<img width="2975" height="1435" alt="03-strict-event-recovery" src="https://github.com/user-attachments/assets/c7ee6815-d770-45b2-bd61-cc76fe89728c" />

### Real-data case study

In pooled HCT116 chromosome 8 maps, an illustrative fusion event at **109.90 Mb** linked a lost boundary to **three significantly increased crossing contacts** after CTCF depletion. The insulation score decreased from **0.72 to 0.13** at that coordinate. This selected locus illustrates how to inspect an event and trace its contact links in real data. The comparison uses pooled maps and is descriptive.

<img width="5530" height="3237" alt="04-hct116-ctcf-depletion" src="https://github.com/user-attachments/assets/f8029b52-7bfa-44e1-8d2c-2ea173f9f1b1" />

### Additional benchmark plots

<img width="3150" height="2625" alt="S1-tgif-precision-recall-by-noise" src="https://github.com/user-attachments/assets/2accbff0-e3cd-457c-b942-eceb975e9071" />

<img width="3253" height="1503" alt="S2-synthetic-boundary-recovery" src="https://github.com/user-attachments/assets/91f1d2fe-0de9-4a9c-a19e-6250659e4976" />

## Reproduce the manuscript figures

The manuscript reproduction bundle belongs in `reproducibility/` at the repository root. See `reproducibility/README.md` for the pinned software snapshot and checksum, dependency versions, TGIF truth files, commands and expected outputs for the manuscript figures and Table 1. The installed-package regression checks live in the root `tests/` directory.

From `reproducibility/`, run the quick simulation first to check the environment. Then run the full simulation benchmark or the HCT116 case study. Replace the example paths with the local path to the pinned `pipeline.R` and the folder containing the two GEO maps.

```bash
Rscript run_manuscript_tests.R quick /path/to/pipeline.R
Rscript run_manuscript_tests.R simulation /path/to/pipeline.R
Rscript run_manuscript_tests.R gse179542 /path/to/GSE179542
```

## References and license

- [SpectralTAD](https://doi.org/10.1186/s12859-020-03652-w)
- [HiCcompare](https://doi.org/10.1186/s12859-018-2288-x)
- [TADCompare](https://doi.org/10.3389/fgene.2020.00158)
- [TGIF study](https://doi.org/10.1101/gr.279930.124) and [reference archive](https://doi.org/10.5281/zenodo.14590725)
- [HCT116 CTCF depletion study](https://doi.org/10.1093/nar/gkab1242) and [GSE179542](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE179542)

TADmorph3D is distributed under the MIT license. The reproduced TGIF reference files carry the attribution and license specified in their provenance file.
