## Build the workshop data archive (SpatialSplicingWorkshop_data.tar.gz)
## from a LiteraC run, the Space Ranger spatial folder and the GSE153859 layer
## annotation. Run once by the workshop authors; upload the archive to Zenodo
## and set its address in R/io.R (.DATA_URL).
##
## Inputs (set the paths below):
## * literac_dir: LiteraC output folder (with results/ and QC/)
## * sample_id:   the sample_id of the run in samples.tsv
## * spatial_dir: Space Ranger spatial/ folder of the same section
## * reference:   GSE153859_MOB.rds (Seurat object with a ClusterName column)

literac_dir <- "path/to/literac_run"
sample_id <- "MOB1_spatial"
spatial_dir <- "path/to/spatial"
reference <- "path/to/GSE153859_MOB.rds"
out_dir <- "SpatialSplicingWorkshop_data"

dir.create(out_dir, showWarnings = FALSE)
for (d in c("QC", "oarfish", "spatial", "splicepy", "reference")) {
    dir.create(file.path(out_dir, d), showWarnings = FALSE)
}

## 1. QC tables (small); the per-read CIGAR table is summarised.
qc_files <- c(
    file.path("summaries", paste0(sample_id, ".number_summary.txt")),
    file.path("readlength", paste0(sample_id, ".mapped_length.tab")),
    file.path("feature_stats", paste0(sample_id, ".feature_stats.txt")),
    file.path("genebody_cov_plot", paste0(sample_id, ".geneBodyCoverage.txt")),
    file.path("read_distribution", paste0(sample_id, ".read_distribution.txt")),
    file.path("saturation", paste0(sample_id, ".satperBC.tab.gz")))
for (f in qc_files) {
    dir.create(file.path(out_dir, "QC", dirname(f)), showWarnings = FALSE)
    file.copy(file.path(literac_dir, "QC", f), file.path(out_dir, "QC", f),
              overwrite = TRUE)
}
n_introns <- data.table::fread(
    file.path(literac_dir, "QC", "CIGAR_stats",
              paste0(sample_id, ".cigar_stats.tsv.gz")), select = "N")[["N"]]
dir.create(file.path(out_dir, "QC", "CIGAR_stats"), showWarnings = FALSE)
introns <- as.data.frame(table(N = n_introns), responseName = "Reads")
write.table(introns,
            file.path(out_dir, "QC", "CIGAR_stats",
                      paste0(sample_id, ".introns_per_read.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)

## 2. Spot positions and images.
spatial_files <- intersect(
    c("tissue_positions_list.csv", "tissue_positions.csv",
      "scalefactors_json.json", "tissue_lowres_image.png",
      "tissue_hires_image.png"),
    list.files(spatial_dir))
file.copy(file.path(spatial_dir, spatial_files), file.path(out_dir, "spatial"),
          overwrite = TRUE)
spots <- SpatialSplicingWorkshop:::.readPositions(spatial_dir)$barcode

## 3. Gene counts, reduced to the Visium spots.
prefix <- file.path(literac_dir, "results", "oarfish",
                    paste0(sample_id, ".OF_mod.genes."))
genes <- DropletUtils::read10xCounts(prefix, type = "prefix", col.names = TRUE,
                                     row.names = "id")
genes <- genes[, sub("-1$", "", colnames(genes)) %in% spots]
DropletUtils::write10xCounts(
    file.path(out_dir, "oarfish", "tmp"), SummarizedExperiment::assay(genes),
    gene.id = SummarizedExperiment::rowData(genes)$ID,
    gene.symbol = SummarizedExperiment::rowData(genes)$Symbol,
    barcodes = colnames(genes), version = "3")
tmp <- file.path(out_dir, "oarfish", "tmp")
out_prefix <- file.path(out_dir, "oarfish", paste0(sample_id, ".OF_mod.genes."))
gunzip_to <- function(from, to) {
    con <- gzfile(from, "rb")
    out <- file(to, "wb")
    on.exit({close(con); close(out)})
    repeat {
        chunk <- readBin(con, "raw", 1e7)
        if (!length(chunk)) break
        writeBin(chunk, out)
    }
}
for (f in c("matrix.mtx", "features.tsv", "barcodes.tsv")) {
    gunzip_to(file.path(tmp, paste0(f, ".gz")), paste0(out_prefix, f))
}
unlink(tmp, recursive = TRUE)

## 4. Splicing counts, reduced to the Visium spots and to exons with reads.
adata <- anndataR::read_h5ad(
    file.path(literac_dir, "results", "splicepy", paste0(sample_id, ".rawbc.h5ad")),
    as = "SingleCellExperiment")
adata <- adata[, sub("-1$", "", colnames(adata)) %in% spots]
covered <- Reduce(`|`, lapply(SummarizedExperiment::assayNames(adata), function(a) {
    Matrix::rowSums(SummarizedExperiment::assay(adata, a) > 0) > 0
}))
adata <- adata[covered, ]
anndataR::write_h5ad(adata, file.path(out_dir, "splicepy",
                                      paste0(sample_id, ".rawbc.h5ad")))

## 5. Layer annotation of the spots.
ref <- readRDS(reference)
ref <- ref[[]]
layers <- data.frame(barcode = sub("-1$", "", rownames(ref)),
                     layer = as.character(ref$ClusterName))
write.table(layers, file.path(out_dir, "reference", "MOB_layers_GSE153859.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

## 6. Archive.
tar("SpatialSplicingWorkshop_data.tar.gz", out_dir, compression = "gzip")
