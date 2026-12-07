## Build the workshop data archive (SpatialSplicingWorkshop_data.tar.gz):
## small, fast-to-load files taken from a LiteraC run of a Visium section.
## Run once by the workshop authors; upload the archive to Zenodo and set its
## address in R/io.R (.DATA_URL).
##
## Needs: data.table, Matrix, jsonlite, pdftools and anndataR.

## ---- Inputs -----------------------------------------------------------------
literac_dir <- "path/to/literac_run"           # LiteraC output (results/, QC/)
sample_id   <- "MOB1_spatial"                  # sample_id in samples.tsv
positions   <- "path/to/tissue_positions_list.csv"  # barcode positions of the slide
scalefactors <- "path/to/scalefactors_json.json"    # image scale factors
image       <- "path/to/tissue_lowres_image.png"    # low-resolution tissue image
layers_file <- "path/to/barcode_layer.tsv"     # authors' annotation: barcode, layer
vastdb_file <- "https://vastdb.crg.eu/downloads/mm10/EVENT_INFO-mm10.tab.gz"  # VastDB, mouse mm10
min_exon_reads <- 10   # keep exons with at least this many reads in the section

out_dir <- "SpatialSplicingWorkshop_data"
for (d in c("QC", "counts", "spatial", "splicing", "annotation")) {
    dir.create(file.path(out_dir, d), recursive = TRUE, showWarnings = FALSE)
}
strip <- function(x) sub("-1$", "", x)
res <- function(...) file.path(literac_dir, "results", ...)
qc <- function(...) file.path(literac_dir, "QC", ...)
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
prefix <- res("oarfish", paste0(sample_id, ".OF_mod.genes."))
counts <- Matrix::readMM(paste0(prefix, "matrix.mtx"))
features <- data.table::fread(paste0(prefix, "features.tsv"), header = FALSE)
barcodes <- strip(readLines(paste0(prefix, "barcodes.tsv")))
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
sce <- anndataR::read_h5ad(res("splicepy", paste0(sample_id, ".rawbc.h5ad")),
                           as = "SingleCellExperiment")
colnames(sce) <- strip(colnames(sce))
sce <- sce[, colnames(sce) %in% pos$barcode[pos$in_tissue == 1]]
a <- function(n) SummarizedExperiment::assay(sce, n)
reads <- Matrix::rowSums(a("incl_acceptor") + a("incl_donor") - a("incl_both") + a("excl"))
sce <- sce[reads >= min_exon_reads, ]
anndataR::write_h5ad(sce, out("splicing", paste0(sample_id, ".rawbc.h5ad")),
                     compression = "gzip")

## ---- 4. Annotations: authors' layers and VastDB -----------------------------------
layers <- data.table::fread(layers_file)
layers <- data.frame(barcode = strip(layers[[1]]), layer = layers[[2]])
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

## ---- 5. QC: small tables and LiteraC's own coverage plot ------------------------
file.copy(qc("summaries", paste0(sample_id, ".number_summary.txt")), out("QC"))
file.copy(qc("readlength", paste0(sample_id, ".mapped_length.tab")), out("QC"))
file.copy(qc("feature_stats", paste0(sample_id, ".feature_stats.txt")), out("QC"))
file.copy(qc("saturation", paste0(sample_id, ".satperBC.tab.gz")), out("QC"))
n <- data.table::fread(qc("CIGAR_stats", paste0(sample_id, ".cigar_stats.tsv.gz")),
                       select = "N")[["N"]]
data.table::fwrite(as.data.frame(table(N = n), responseName = "Reads"),
                   out("QC", paste0(sample_id, ".introns_per_read.tsv")), sep = "\t")
pdftools::pdf_convert(qc("coverage", paste0(sample_id, ".TranscriptCoverage.pdf")),
                      format = "png", dpi = 150, pages = 1,
                      filenames = out("QC", paste0(sample_id, ".TranscriptCoverage.png")))

## ---- 6. Archive ------------------------------------------------------------------
tar("SpatialSplicingWorkshop_data.tar.gz", out_dir, compression = "gzip")
message("Archive size: ",
        round(file.size("SpatialSplicingWorkshop_data.tar.gz") / 2^20, 1), " MB")
