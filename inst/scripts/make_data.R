## Build the workshop data archive (SpatialSplicingWorkshop_data.tar.gz):
## small, fast-to-load files taken from a LiteraC run of a Visium section.
## Run once by the workshop authors; upload the archive to Zenodo and set its
## address in R/io.R (.DATA_URL).
##
## Needs: data.table, Matrix, jsonlite, pdftools and anndataR.

## ---- Inputs -----------------------------------------------------------------
## Local copies of the LiteraC output of the MOB section (ONT Visium), of the
## slide's spatial folder and of the authors' layer annotation.
sample_id   <- "MOB1_spatial"
qc_dir      <- "/Users/danielamarin/Downloads/QC"                # LiteraC QC/
counts_dir  <- "/Users/danielamarin/Documents/CRG_LPI/Spatial"   # oarfish genes + splicepy h5ad
spatial_dir <- "/Users/danielamarin/Google Drive/My Drive/CRG_tempdata/SC-LR/Spatial/spatial"
layers_file <- "/Users/danielamarin/Google Drive/My Drive/CRG_tempdata/SC-LR/Spatial/AnnotationsMOB.csv"
vastdb_file <- "https://vastdb.crg.eu/downloads/mm10/EVENT_INFO-mm10.tab.gz"  # VastDB, mouse mm10
min_exon_reads <- 10   # keep exons with at least this many reads in the section

counts_prefix <- file.path(counts_dir, paste0(sample_id, "_OF_mod.genes."))
h5ad          <- file.path(counts_dir, paste0(sample_id, ".rawbc.h5ad"))
positions     <- file.path(spatial_dir, "tissue_positions_list.csv")
scalefactors  <- file.path(spatial_dir, "scalefactors_json.json")
image         <- file.path(spatial_dir, "tissue_lowres_image.png")
qc <- function(folder, suffix) file.path(qc_dir, folder, paste0(sample_id, ".", suffix))

inputs <- c(paste0(counts_prefix, c("matrix.mtx", "features.tsv", "barcodes.tsv")),
            h5ad, positions, scalefactors, image, layers_file,
            qc("summaries", "number_summary.txt"), qc("readlength", "mapped_length.tab"),
            qc("feature_stats", "feature_stats.txt"), qc("saturation", "satperBC.tab.gz"),
            qc("CIGAR_stats", "cigar_stats.tsv.gz"),
            qc("coverage", "TranscriptCoverage.pdf"), qc("coverage", "RefTranscriptLengt.pdf"))
if (any(!file.exists(inputs))) {
    stop("Missing input files:\n", paste(inputs[!file.exists(inputs)], collapse = "\n"))
}

out_dir <- "SpatialSplicingWorkshop_data"
for (d in c("QC", "counts", "spatial", "splicing", "annotation")) {
    dir.create(file.path(out_dir, d), recursive = TRUE, showWarnings = FALSE)
}
strip <- function(x) sub("-1$", "", x)
out <- function(...) file.path(out_dir, ...)

## ---- 1. Spots: positions, in tissue, image ------------------------------------
pos <- data.table::fread(positions, header = FALSE,
                         col.names = c("barcode", "in_tissue", "array_row", "array_col",
                                       "pxl_row_in_fullres", "pxl_col_in_fullres"))
pos$barcode <- strip(pos$barcode)
data.table::fwrite(pos, out("spatial", "spots.tsv.gz"), sep = "\t")

sf <- jsonlite::read_json(scalefactors)
file.copy(image, out("spatial", "tissue_lowres_image.png"), overwrite = TRUE)
write.table(data.frame(image_id = "lowres", file = "tissue_lowres_image.png",
                       scale_factor = sf$tissue_lowres_scalef,
                       spot_diameter_fullres = sf$spot_diameter_fullres),
            out("spatial", "images.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

## ---- 2. Gene counts: Visium spots only, genes with counts -----------------------
counts <- Matrix::readMM(paste0(counts_prefix, "matrix.mtx"))
features <- data.table::fread(paste0(counts_prefix, "features.tsv"), header = FALSE)
barcodes <- strip(readLines(paste0(counts_prefix, "barcodes.tsv")))
keep_bc <- barcodes %in% pos$barcode
counts <- methods::as(counts, "CsparseMatrix")[, keep_bc]
barcodes <- barcodes[keep_bc]
keep_gene <- Matrix::rowSums(counts) > 0
counts <- counts[keep_gene, ]
features <- features[keep_gene, 1:2]
## Spots without counts get an empty column, so every spot of the slide is there.
missing <- setdiff(pos$barcode, barcodes)
counts <- cbind(counts, Matrix::Matrix(0, nrow(counts), length(missing), sparse = TRUE))
barcodes <- c(barcodes, missing)
counts <- counts[, match(pos$barcode, barcodes)]
## writeMM() cannot write to a gzip connection: write, then compress.
mtx <- out("counts", paste0(sample_id, ".genes.matrix.mtx"))
Matrix::writeMM(counts, mtx)
writeLines(readLines(mtx), gzfile(paste0(mtx, ".gz")))
unlink(mtx)
data.table::fwrite(features, out("counts", paste0(sample_id, ".genes.features.tsv.gz")),
                   sep = "\t", col.names = FALSE)
writeLines(pos$barcode, gzfile(out("counts", paste0(sample_id, ".genes.barcodes.tsv.gz"))))

## ---- 3. Splicing counts: spots under the tissue, exons with enough reads ---------
sce <- anndataR::read_h5ad(h5ad, as = "SingleCellExperiment")
## The exon annotation has a "strand" column, a reserved name in rowRanges:
## the object becomes invalid when subset. Upper case avoids it (STRAND).
rd <- SummarizedExperiment::rowData(sce)
colnames(rd) <- toupper(colnames(rd))
SummarizedExperiment::rowData(sce) <- rd
colnames(sce) <- strip(colnames(sce))
sce <- sce[, colnames(sce) %in% pos$barcode[pos$in_tissue == 1]]
a <- function(n) SummarizedExperiment::assay(sce, n)
reads <- Matrix::rowSums(a("incl_acceptor") + a("incl_donor") - a("incl_both") + a("excl"))
sce <- sce[reads >= min_exon_reads, ]
anndataR::write_h5ad(sce, out("splicing", paste0(sample_id, ".rawbc.h5ad")),
                     compression = "gzip")

## ---- 4. Annotations: authors' layers and VastDB -----------------------------------
layers <- read.csv(layers_file)
layers <- data.frame(barcode = strip(layers$BC), layer = layers$ClusterName)
write.table(layers, out("annotation", "layers.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE)

## VastDB cassette exons of the genes in the section; the vignette matches
## them to the exons by coordinates.
rd <- as.data.frame(SummarizedExperiment::rowData(sce))
colnames(rd) <- toupper(colnames(rd))
vast <- data.table::fread(vastdb_file,
                          select = c("GENE", "EVENT", "COORD_o", "LE_o", "FULL_CO"))
vast <- vast[grepl("EX", vast$EVENT) & vast$GENE %in% rd$GENE_NAME, ]
data.table::fwrite(vast, out("annotation", "vastdb_mm10_exons.tab"), sep = "\t")
writeLines(readLines(out("annotation", "vastdb_mm10_exons.tab")),
           gzfile(out("annotation", "vastdb_mm10_exons.tab.gz")))
unlink(out("annotation", "vastdb_mm10_exons.tab"))

## ---- 5. QC: small tables and LiteraC's own coverage plots ----------------------
file.copy(qc("summaries", "number_summary.txt"), out("QC"))
file.copy(qc("readlength", "mapped_length.tab"), out("QC"))
file.copy(qc("feature_stats", "feature_stats.txt"), out("QC"))
file.copy(qc("saturation", "satperBC.tab.gz"), out("QC"))
## The per-read CIGAR table is large: keep the number of reads per intron count.
n <- data.table::fread(qc("CIGAR_stats", "cigar_stats.tsv.gz"), select = "N")[["N"]]
data.table::fwrite(as.data.frame(table(N = n), responseName = "Reads"),
                   out("QC", paste0(sample_id, ".introns_per_read.tsv")), sep = "\t")
## PDF plots -> PNG, to show them in the HTML vignette.
for (plot in c("TranscriptCoverage", "RefTranscriptLengt")) {
    pdftools::pdf_convert(qc("coverage", paste0(plot, ".pdf")),
                          format = "png", dpi = 150, pages = 1,
                          filenames = out("QC", paste0(sample_id, ".", plot, ".png")))
}

## ---- 6. Archive ------------------------------------------------------------------
tar("SpatialSplicingWorkshop_data.tar.gz", out_dir, compression = "gzip")
message("Archive size: ",
        round(file.size("SpatialSplicingWorkshop_data.tar.gz") / 2^20, 1), " MB")
