# Alternative splicing in space with long-read spatial transcriptomics

A Bioconductor workshop (120 min) on measuring exon inclusion across the layers
of a tissue from Visium libraries sequenced with Oxford Nanopore long reads.

We start from the output of the **LiteraC** long-read pipeline, review its
quality control and build a `SpatialExperiment` from its gene counts. We look
for the layers of a mouse olfactory bulb section three ways: as if the spots
were single cells (UMAP and graph clustering), with the spatial clustering of
BANKSY, and with the authors' annotation. Finally we compute the percent
spliced in (PSI) of every exon per layer from the per-spot splicing counts,
link the exons to VastDB, and find exons whose inclusion sets one layer apart.

* Workshop page: <https://liniguez.github.io/SpatialSplicingWorkshop>
* Workshop document: [`vignettes/SpatialSplicingWorkshop.Rmd`](vignettes/SpatialSplicingWorkshop.Rmd)

## Outline

| Activity                                                        | Time   |
|-----------------------------------------------------------------|--------|
| Introduction: splicing, Visium and long reads                   | 10 min |
| LiteraC: the pipeline and its quality control                   | 15 min |
| A `SpatialExperiment` and spot QC                               | 10 min |
| Finding the layers: single-cell style, BANKSY, authors' layers  | 20 min |
| Splicing counts: from reads per spot to PSI per layer, VastDB   | 15 min |
| Layer-specific exons and a permutation control                  | 15 min |
| Wrap-up and questions                                           |  5 min |

## Run the workshop

### With Docker (recommended)

The container has R 4.6, Bioconductor 3.24, RStudio and every package
installed:

```bash
docker run -e PASSWORD=bioc -p 8787:8787 ghcr.io/liniguez/spatialsplicingworkshop:latest
```

Open <http://localhost:8787>, log in as `rstudio` with password `bioc`, and
open `vignettes/SpatialSplicingWorkshop.Rmd`.

### In your own R

The workshop needs **R 4.6 and Bioconductor 3.24** or later: the vignette
uses arguments of `Banksy` (>= 1.10.0, Bioconductor 3.24) and the `.se`
functions of `scrapper` (>= 1.6.0, Bioconductor 3.23).

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install(version = "3.24")
BiocManager::install("liniguez/SpatialSplicingWorkshop",
                     dependencies = TRUE, build_vignettes = TRUE)
```

The workshop data is small: compressed gene counts, the spot positions and a
low-resolution tissue image, the splicing counts of the exons with reads, the
authors' layer of each spot, the VastDB identifiers of the exons, and a few
LiteraC QC tables. `getWorkshopData()` downloads and caches it on first use. To use a copy you already have, point the
environment variable `SPATIALSPLICING_DATA` to its folder.

## Contents

* `vignettes/`: the workshop document.
* `R/`: helper functions — one reader per LiteraC QC table
  (`readReadFunnel()`, `readReadLengths()`, `readFeatureStats()`,
  `readIntronsPerRead()`, `readSaturation()`), the splicing counts
  (`readSplicepy()`), PSI per spot or group of spots (`calcPSI()`,
  `coverageScore()`), layer-specific exons (`getGroupSpecificEvents()`),
  VastDB annotation (`matchVastDB()`), ALRA imputation of gene expression
  (`runALRA()`) and a plot of one exon (`plotEvent()`).
* `inst/scripts/make_data.R`: how the workshop data was built from a LiteraC
  run.
