## Visium barcodes carry a "-1" suffix in Space Ranger files; LiteraC writes them without it.
.stripSuffix <- function(x) sub("-1$", "", x)

.readPositions <- function(spatial_dir) {
    v2 <- file.path(spatial_dir, "tissue_positions.csv")
    v1 <- file.path(spatial_dir, "tissue_positions_list.csv")
    cols <- c("barcode", "in_tissue", "array_row", "array_col",
              "pxl_row_in_fullres", "pxl_col_in_fullres")
    if (file.exists(v2)) {
        pos <- data.table::fread(v2, header = TRUE)
    } else if (file.exists(v1)) {
        pos <- data.table::fread(v1, header = FALSE, col.names = cols)
    } else {
        stop("No tissue_positions.csv or tissue_positions_list.csv in ", spatial_dir)
    }
    pos <- as.data.frame(pos)[, cols]
    pos$barcode <- .stripSuffix(pos$barcode)
    pos
}

#' Build a SpatialExperiment from the gene counts of LiteraC
#'
#' Reads the gene x barcode matrix that LiteraC writes with oarfish
#' (`results/oarfish/<id>.OF_mod.genes.*`) and joins it to the spot positions
#' and the tissue image of the Space Ranger `spatial/` folder. Only barcodes
#' that are Visium spots are kept.
#'
#' @param oarfish_prefix Path prefix of the three matrix files, for example
#'   `"results/oarfish/MOB1_spatial.OF_mod.genes."` (the files are
#'   `<prefix>matrix.mtx`, `<prefix>features.tsv` and `<prefix>barcodes.tsv`).
#' @param spatial_dir Space Ranger `spatial/` folder: `tissue_positions*.csv`,
#'   `scalefactors_json.json` and the tissue images.
#' @param sample_id Sample name.
#' @param image Read the tissue image (needs `scalefactors_json.json`).
#'
#' @return A `SpatialExperiment` with a `counts` assay; `colData` holds the
#'   barcode, `in_tissue`, the array and pixel coordinates; `rowData` holds
#'   the gene `ID` and `Symbol`.
#' @export
readLiteraCSpatial <- function(oarfish_prefix, spatial_dir, sample_id = "sample01",
                               image = TRUE) {
    counts <- DropletUtils::read10xCounts(oarfish_prefix, type = "prefix",
                                          col.names = TRUE, row.names = "id",
                                          sample.names = sample_id)
    colnames(counts) <- .stripSuffix(colnames(counts))
    pos <- .readPositions(spatial_dir)
    pos <- pos[pos$barcode %in% colnames(counts), ]
    if (!nrow(pos)) {
        stop("No barcode of the count matrix is a spot of ", spatial_dir,
             ". Was the right barcode whitelist used?")
    }
    counts <- counts[, pos$barcode]
    pos$in_tissue <- as.logical(pos$in_tissue)
    rownames(pos) <- pos$barcode

    img <- NULL
    if (image) {
        img <- SpatialExperiment::readImgData(spatial_dir, sample_id = sample_id)
    }
    SpatialExperiment::SpatialExperiment(
        assays = list(counts = SummarizedExperiment::assay(counts, "counts")),
        rowData = SummarizedExperiment::rowData(counts),
        colData = S4Vectors::DataFrame(pos, check.names = FALSE),
        sample_id = sample_id,
        spatialCoordsNames = c("pxl_col_in_fullres", "pxl_row_in_fullres"),
        imgData = img)
}

#' Read the per-spot splicing counts of LiteraC (splicepy)
#'
#' Reads `results/splicepy/<id>.rawbc.h5ad`, which holds, for every exon of
#' the annotation and every barcode, the reads that include it
#' (`incl_acceptor`, `incl_donor`, `incl_both`) or skip it (`excl`). See
#' [pseudobulkPSI()] for what each layer counts.
#'
#' @param h5ad Path to the `.rawbc.h5ad` file.
#' @param spe Optional `SpatialExperiment` (from [readLiteraCSpatial()]): the
#'   splicing object is then reduced to its spots, in the same order, and
#'   takes its `colData`, so spot annotations such as layers can be used
#'   directly.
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
        bc <- spe$barcode
        found <- bc %in% colnames(sce)
        if (!all(found)) {
            warning(sum(!found), " spots of 'spe' have no splicing counts; ",
                    "they get zero counts.")
        }
        sce <- sce[, match(bc[found], colnames(sce))]
        spe <- spe[, found]
        cd <- SummarizedExperiment::colData(spe)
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
#' Downloads (once; later calls use the cache) and unpacks the data used in
#' the workshop: the LiteraC QC tables, the gene counts and the splicing counts
#' of a mouse olfactory bulb Visium section sequenced with Oxford Nanopore, the
#' Space Ranger spatial folder and a layer annotation of the spots.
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
    dest <- file.path(cache, "data")
    data_dir <- file.path(dest, .DATA_DIR)
    if (!dir.exists(data_dir)) {
        utils::untar(tarball, exdir = dest)
    }
    data_dir
}

## TODO: replace with the Zenodo record once the data archive is uploaded.
.DATA_URL <- "https://zenodo.org/records/XXXXXXX/files/SpatialSplicingWorkshop_data.tar.gz"
.DATA_DIR <- "SpatialSplicingWorkshop_data"
