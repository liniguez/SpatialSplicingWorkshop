## Visium barcodes carry a "-1" suffix in some files; LiteraC writes them without it.
.stripSuffix <- function(x) sub("-1$", "", x)

#' Read the per-spot splicing counts of LiteraC (splicepy)
#'
#' Reads `results/splicepy/<id>.rawbc.h5ad`, which holds, for every exon and
#' every barcode, the reads that include the exon (`incl_acceptor`,
#' `incl_donor`, `incl_both`) or skip it (`excl`). See [pseudobulkPSI()] for
#' what each layer counts.
#'
#' @param h5ad Path to the `.rawbc.h5ad` file.
#' @param spe Optional `SpatialExperiment` of the same section. The splicing
#'   object is then reduced to its spots, in the same order, and takes its
#'   `colData` (layers, clusters, coordinates...).
#' @param drop_empty Drop exons without any read in the kept spots.
#'
#' @return A `SingleCellExperiment` with exons in rows and spots in columns.
#'   The `rowData` column names are upper case (`CHROM`, `STARTS`, `ENDS`,
#'   `GENE_NAME`...).
#' @export
readSplicepy <- function(h5ad, spe = NULL, drop_empty = TRUE) {
    sce <- anndataR::read_h5ad(h5ad, as = "SingleCellExperiment")
    rd <- SummarizedExperiment::rowData(sce)
    colnames(rd) <- toupper(colnames(rd))
    SummarizedExperiment::rowData(sce) <- rd
    colnames(sce) <- .stripSuffix(colnames(sce))

    if (!is.null(spe)) {
        bc <- colnames(spe)
        found <- bc %in% colnames(sce)
        if (!all(found)) {
            warning(sum(!found), " spots of 'spe' have no splicing counts ",
                    "and are left out.")
        }
        sce <- sce[, match(bc[found], colnames(sce))]
        cd <- SummarizedExperiment::colData(spe)[found, , drop = FALSE]
        rownames(cd) <- colnames(sce)
        SummarizedExperiment::colData(sce) <- cd
    }
    if (drop_empty) {
        layers <- intersect(c("excl", "incl_acceptor", "incl_donor", "incl_both"),
                            SummarizedExperiment::assayNames(sce))
        covered <- Reduce(`|`, lapply(layers, function(a) {
            Matrix::rowSums(SummarizedExperiment::assay(sce, a) > 0) > 0
        }))
        sce <- sce[covered, ]
    }
    sce
}

#' Download the workshop data
#'
#' Downloads (once; later calls use the cache) and unpacks the data of the
#' workshop: a mouse olfactory bulb Visium section sequenced with Oxford
#' Nanopore and processed with LiteraC. See the README of the data folder, or
#' `inst/scripts/make_data.R`, for its content.
#'
#' Set the environment variable `SPATIALSPLICING_DATA` to a folder that
#' already holds the unpacked data to skip the download.
#'
#' @param url Address of the data archive (`.tar.gz`).
#' @param cache A `BiocFileCache` folder.
#'
#' @return The path of the data folder.
#' @export
getWorkshopData <- function(url = getOption("SpatialSplicingWorkshop.data_url",
                                            .DATA_URL),
                            cache = tools::R_user_dir("SpatialSplicingWorkshop", "cache")) {
    local <- Sys.getenv("SPATIALSPLICING_DATA")
    if (nzchar(local)) {
        if (!dir.exists(local)) stop("SPATIALSPLICING_DATA is not a folder: ", local)
        return(normalizePath(local))
    }
    bfc <- BiocFileCache::BiocFileCache(cache, ask = FALSE)
    tarball <- BiocFileCache::bfcrpath(bfc, url)
    ## One folder per archive, so a new data release is unpacked again instead
    ## of reusing the files of an older one.
    dest <- file.path(cache, "data", names(tarball))
    data_dir <- file.path(dest, .DATA_DIR)
    done <- file.path(dest, ".unpacked")
    if (!file.exists(done)) {
        unlink(dest, recursive = TRUE)
        utils::untar(tarball, exdir = dest)
        file.create(done)
    }
    data_dir
}

## The data archive is a release asset of the workshop repository.
.DATA_URL <- "https://github.com/liniguez/SpatialSplicingWorkshop/releases/download/data-v0.2/SpatialSplicingWorkshop_data.tar.gz"
.DATA_DIR <- "SpatialSplicingWorkshop_data"
