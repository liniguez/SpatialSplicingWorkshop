## Temporary: compare BANKSY settings against the authors' layers (ARI).
suppressPackageStartupMessages({
    library(SpatialExperiment); library(Banksy)
})
data_dir <- SpatialSplicingWorkshop::getWorkshopData()
sample_id <- "MOB1_spatial"
cf <- function(s) file.path(data_dir, "counts", paste0(sample_id, ".genes.", s))
counts <- as(Matrix::readMM(cf("matrix.mtx.gz")), "CsparseMatrix")
genes <- read.delim(cf("features.tsv.gz"), header = FALSE, col.names = c("ID", "Symbol"))
dimnames(counts) <- list(genes$ID, readLines(cf("barcodes.tsv.gz")))
spots <- read.delim(file.path(data_dir, "spatial", "spots.tsv.gz"))
spe <- SpatialExperiment(assays = list(counts = counts[, spots$barcode]),
                         rowData = DataFrame(genes, row.names = genes$ID),
                         colData = DataFrame(spots, row.names = spots$barcode),
                         spatialCoordsNames = c("pxl_col_in_fullres", "pxl_row_in_fullres"))
spe <- spe[, spe$in_tissue == 1 & colSums(counts(spe)) > 0]
spe <- scrapper::normalizeRnaCounts.se(spe)
spe <- scrapper::chooseRnaHvgs.se(spe)
hvg <- rowData(spe)$hvg
cat("HVGs:", sum(hvg), "\n")
layers <- read.delim(file.path(data_dir, "annotation", "layers.tsv"))
spe$Layer <- layers$layer[match(spe$barcode, layers$barcode)]
ann <- !is.na(spe$Layer)
cat("spots:", ncol(spe), " annotated:", sum(ann), "\n")
## Visium hex grid: neighbours on a row are 2 array_col apart, rows are
## sqrt(3) apart in those units.
spe$hx <- spe$array_col; spe$hy <- spe$array_row * sqrt(3)
spe$px <- spatialCoords(spe)[, 1]; spe$py <- spatialCoords(spe)[, 2]

ari <- function(x) round(bluster::pairwiseRand(spe$Layer[ann], x[ann], mode = "index"), 3)
last_clust <- function(o, pat = "^clust_") tail(grep(pat, colnames(colData(o)), value = TRUE), 1)

run <- function(label, obj, coords, k_geom, lambdas, agf = TRUE,
                res = c(0.3, 0.5, 0.8, 1.2), k_nn = 50) {
    obj <- computeBanksy(obj, assay_name = "logcounts", coord_names = coords,
                         compute_agf = agf, k_geom = k_geom, verbose = FALSE)
    out <- NULL
    for (lam in lambdas) {
        obj <- runBanksyPCA(obj, npcs = 20, lambda = lam, use_agf = agf, lazy = FALSE, seed = 1)
        dr <- paste0("PCA_M", as.integer(agf), "_lam", lam)
        for (r in res) {
            o <- clusterBanksy(obj, dimred = dr, resolution = r, k_neighbors = k_nn, seed = 1)
            cn <- last_clust(o)
            o <- tryCatch(smoothLabels(o, cluster_names = cn, k = 6L, verbose = FALSE),
                          error = function(e) o)
            sm <- last_clust(o, "smooth")
            out <- rbind(out, data.frame(
                variant = label, lambda = lam, res = r,
                n_clust = length(unique(colData(o)[[cn]])),
                ARI = ari(colData(o)[[cn]]),
                ARI_smooth = if (length(sm)) ari(colData(o)[[sm]]) else NA))
        }
    }
    print(out, row.names = FALSE); flush.console()
    out
}

lams <- c(0.1, 0.2, 0.5, 0.8)
res <- list(
    run("all genes, array coords, k10 (current)", spe, c("array_row", "array_col"), 10, lams),
    run("all genes, hex coords, k6", spe, c("hx", "hy"), 6, lams),
    run("all genes, hex coords, k18", spe, c("hx", "hy"), 18, lams),
    run("HVG, hex coords, k18", spe[hvg, ], c("hx", "hy"), 18, lams),
    run("HVG, pixel coords, k18", spe[hvg, ], c("px", "py"), 18, lams),
    run("HVG, hex coords, k18, no AGF", spe[hvg, ], c("hx", "hy"), 18, lams, agf = FALSE),
    run("HVG, hex coords, k6", spe[hvg, ], c("hx", "hy"), 6, lams))
all <- do.call(rbind, res)
cat("\n==== TOP 15 by ARI ====\n")
print(head(all[order(-all$ARI), ], 15), row.names = FALSE)
cat("\n==== TOP 10 by smoothed ARI ====\n")
print(head(all[order(-all$ARI_smooth), ], 10), row.names = FALSE)
