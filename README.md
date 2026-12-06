# Alternative splicing in space with long-read spatial transcriptomics

A Bioconductor workshop (90 min) on measuring exon inclusion across the layers
of a tissue from Visium libraries sequenced with Oxford Nanopore long reads.

We start from the output of the **LiteraC** long-read pipeline, review its
quality control, build a `SpatialExperiment` from its gene counts, find the
layers of a mouse olfactory bulb section with BANKSY, and compute the percent
spliced in (PSI) of every exon per layer from the per-spot splicing counts, to
find exons whose inclusion sets one layer apart.

* Workshop page: <https://liniguez.github.io/SpatialSplicingWorkshop>
* Workshop document: [`vignettes/SpatialSplicingWorkshop.Rmd`](vignettes/SpatialSplicingWorkshop.Rmd)

## Outline

| Activity                                                    | Time   |
|-------------------------------------------------------------|--------|
| Introduction: splicing, Visium and long reads               | 10 min |
| LiteraC: the pipeline and its quality control               | 15 min |
| Gene expression in space: `SpatialExperiment`, QC, layers   | 25 min |
| Splicing counts: from reads per spot to PSI per layer       | 15 min |
| Layer-specific exons, a permutation control and examples    | 20 min |
| Wrap-up and questions                                       |  5 min |

## Run the workshop

### With Docker (recommended)

The container has R, RStudio and every package installed:

```bash
docker run -e PASSWORD=bioc -p 8787:8787 ghcr.io/liniguez/spatialsplicingworkshop:latest
```

Open <http://localhost:8787>, log in as `rstudio` with password `bioc`, and
open `vignettes/SpatialSplicingWorkshop.Rmd`.

### In your own R

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("liniguez/SpatialSplicingWorkshop",
                     dependencies = TRUE, build_vignettes = TRUE)
```

The workshop data (about a few hundred MB) is downloaded and cached on first
use by `getWorkshopData()`. To use a copy you already have, point the
environment variable `SPATIALSPLICING_DATA` to its folder.

## Contents

* `vignettes/`: the workshop document.
* `R/`: helper functions — reading LiteraC QC, gene and splicing output
  (`readLiteraCQC()`, `readLiteraCSpatial()`, `readSplicepy()`), PSI per group
  of spots (`pseudobulkPSI()`, `coverageScore()`), layer-specific exons
  (`getGroupSpecificEvents()`), VastDB annotation (`matchVastDB()`).
* `inst/scripts/make_data.R`: how the workshop data was built from a LiteraC
  run.
