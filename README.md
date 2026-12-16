# Alternative splicing in space with long-read spatial transcriptomics

A Bioconductor workshop (120 min) on measuring exon inclusion across the layers
of a tissue from Visium libraries sequenced with Oxford Nanopore long reads.

We start from the output of the **LiteraC** long-read pipeline, review its
quality control and build a `SpatialExperiment` from its gene counts. We look
for the layers of a mouse olfactory bulb section three ways: as if the spots
were single cells (UMAP and graph clustering), with the spatial clustering of
BANKSY, and with the authors' annotation. From the per-spot splicing counts we
compute the percent spliced in (PSI) of every exon per spot and per layer,
test for differences between layers, link the exons to VastDB and find exons
whose inclusion sets one layer apart. We then ask whether microexons are
enriched among the layer-specific exons and skipped in the outer layer
(Fisher's test and an exon set enrichment analysis), and impute the expression of their regulators (*Srrm3*, *Srrm4*, *Ptbp1*) with
ALRA. The section of the bulb comes from Lebrigand *et al.* (2023).

* Workshop page: <https://liniguez.github.io/SpatialSplicingWorkshop>
* Workshop document: [`vignettes/SpatialSplicingWorkshop.Rmd`](vignettes/SpatialSplicingWorkshop.Rmd)
* Introductory slides: [`slides/SpatialSplicingWorkshop_slides.pptx`](slides/SpatialSplicingWorkshop_slides.pptx)

## Outline

| Activity                                                       | Time        |
|----------------------------------------------------------------|-------------|
| Introduction: splicing, Visium and long reads                  | 10 min      |
| LiteraC: the pipeline and its quality control                  | 15 min      |
| A `SpatialExperiment` and spot QC                              | 10 min      |
| Finding the layers: single-cell style, BANKSY, authors' layers | 20 min      |
| Splicing per spot: sparse counts, classes, beta-binomial test  | 20 min      |
| VastDB, PSI per layer and layer-specific exons                 | 15 min      |
| Microexons per layer and ALRA imputation                       | 15 min      |
| What next with a list of exons                                 | 5 min       |
| Wrap-up and questions                                          | 10 min      |
| **Total**                                                      | **120 min** |

## Run the workshop

### In your own R (recommended)

The workshop needs **R 4.6 and Bioconductor 3.24** or later: the vignette
uses arguments of `Banksy` (>= 1.10.0, Bioconductor 3.24) and the `.se`
functions of `scrapper` (>= 1.6.0, Bioconductor 3.23). Install it from
RStudio, which brings Pandoc to build the vignette.

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install(version = "3.24")
## Installing from GitHub needs 'remotes'.
BiocManager::install("remotes")
BiocManager::install("liniguez/SpatialSplicingWorkshop",
                     dependencies = TRUE, build_vignettes = TRUE)
```

Then open the workshop document:

```r
## The rendered page
vignette("SpatialSplicingWorkshop", package = "SpatialSplicingWorkshop")
## A copy of the R Markdown to run chunk by chunk
rmd <- system.file("doc", "SpatialSplicingWorkshop.Rmd",
                   package = "SpatialSplicingWorkshop")
file.copy(rmd, "SpatialSplicingWorkshop.Rmd")
file.edit("SpatialSplicingWorkshop.Rmd")
```

#### On Windows

Windows installs packages already compiled (binaries). When a package has a
newer source version than its binary, R tries to compile it, which fails
without Rtools; for example:

```
installation of package 'S4Arrays' had non-zero exit status
installation of package 'BiocParallel' had non-zero exit status
```

Install the binaries of the packages that failed, then install the workshop
again in the same R session:

```r
options(install.packages.compile.from.source = "never")
BiocManager::install(c("S4Arrays", "BiocParallel"),
                     type = "binary", update = FALSE, ask = FALSE)
BiocManager::install("liniguez/SpatialSplicingWorkshop",
                     dependencies = TRUE, build_vignettes = TRUE)
```

If another package fails the same way, add it to the first list. If no binary
is available, install [Rtools 4.6](https://cran.r-project.org/bin/windows/Rtools/)
and restart RStudio; BiocParallel 1.48 compiled from source also needs the
Boost headers it was written for: `remotes::install_version("BH", "1.87.0-1")`.

### With Docker

The container has R 4.6, Bioconductor 3.24, RStudio and every package
installed:

```bash
docker run -e PASSWORD=bioc -p 8787:8787 ghcr.io/liniguez/spatialsplicingworkshop:latest
```

On a Mac with Apple silicon (M1 or later), add `--platform linux/amd64`. Open
<http://localhost:8787>, log in as `rstudio` with password `bioc`, and open
`vignettes/SpatialSplicingWorkshop.Rmd`.

### The workshop data

The workshop data is small: compressed gene counts, the spot positions and a
low-resolution tissue image, the splicing counts of the exons with reads, the
authors' layer of each spot, the VastDB identifiers of the exons, and a few
LiteraC QC tables. `getWorkshopData()` downloads and caches it on first use.
To use a copy you already have, point the environment variable
`SPATIALSPLICING_DATA` to its folder.

## Contents

* `vignettes/`: the workshop document.
* `R/`: helper functions — one reader per LiteraC QC table
  (`readReadFunnel()`, `readReadLengths()`, `readFeatureStats()`,
  `readIntronsPerRead()`, `readSaturation()`), the splicing counts
  (`readSplicepy()`), PSI per spot or group of spots (`calcPSI()`,
  `coverageScore()`), layer-specific exons (`getGroupSpecificEvents()`),
  VastDB annotation (`matchVastDB()`) and ALRA imputation of gene expression
  (`runALRA()`).
* `inst/scripts/make_data.R`: how the workshop data was built from a LiteraC
  run.
