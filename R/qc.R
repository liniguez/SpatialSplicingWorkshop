## Path of a LiteraC QC file: QC/<folder>/<sample>.<suffix>
.qcFile <- function(qc_dir, folder, sample, suffix) {
    candidates <- c(file.path(qc_dir, folder, paste0(sample, ".", suffix)),
                    file.path(qc_dir, paste0(sample, ".", suffix)))
    hit <- candidates[file.exists(candidates)]
    if (length(hit)) hit[1] else NA_character_
}

#' Read the QC tables written by LiteraC
#'
#' LiteraC writes its QC under `QC/` in the run folder. This function reads
#' the tables used in the workshop into a list of tibbles. A table whose file
#' is missing is `NULL`.
#'
#' | Element | LiteraC file | Content |
#' |---------|--------------|---------|
#' | `funnel` | `summaries/<id>.number_summary.txt` | reads left after each step |
#' | `read_lengths` | `readlength/<id>.mapped_length.tab` | aligned length of the mapped reads |
#' | `features` | `feature_stats/<id>.feature_stats.txt` | Picard CollectRnaSeqMetrics: share of bases in CDS, UTR, introns, intergenic |
#' | `introns` | `CIGAR_stats/<id>.cigar_stats.tsv.gz` | number of introns (N operations) per read |
#' | `genebody` | `genebody_cov_plot/<id>.geneBodyCoverage.txt` | RSeQC coverage along the gene body (percentiles 5' to 3') |
#' | `read_distribution` | `read_distribution/<id>.read_distribution.txt` | RSeQC tags per genomic feature |
#' | `saturation` | `saturation/<id>.satperBC.tab.gz` | reads per barcode before and after UMI deduplication |
#'
#' @param qc_dir The `QC/` folder of a LiteraC run (the files can also sit
#'   directly in it).
#' @param sample The sample id of the run (`sample_id` in the sample sheet).
#'
#' @return A named list of tibbles.
#' @export
readLiteraCQC <- function(qc_dir, sample) {
    f <- c(
        funnel = .qcFile(qc_dir, "summaries", sample, "number_summary.txt"),
        read_lengths = .qcFile(qc_dir, "readlength", sample, "mapped_length.tab"),
        features = .qcFile(qc_dir, "feature_stats", sample, "feature_stats.txt"),
        introns = .qcFile(qc_dir, "CIGAR_stats", sample, "cigar_stats.tsv.gz"),
        introns_summary = .qcFile(qc_dir, "CIGAR_stats", sample, "introns_per_read.tsv"),
        genebody = .qcFile(qc_dir, "genebody_cov_plot", sample, "geneBodyCoverage.txt"),
        read_distribution = .qcFile(qc_dir, "read_distribution", sample, "read_distribution.txt"),
        saturation = .qcFile(qc_dir, "saturation", sample, "satperBC.tab.gz"))
    readers <- list(
        funnel = .readFunnel, read_lengths = .readTable,
        features = .readFeatureStats, introns = .readIntrons,
        introns_summary = .readTable, genebody = .readGeneBody,
        read_distribution = .readReadDistribution, saturation = .readTable)
    out <- Map(function(path, reader) if (is.na(path)) NULL else reader(path),
               f, readers[names(f)])
    ## The workshop data ships the intron counts already summarised.
    if (is.null(out$introns)) out$introns <- out$introns_summary
    out$introns_summary <- NULL
    out
}

.readTable <- function(path) {
    tibble::as_tibble(data.table::fread(path))
}

.readFunnel <- function(path) {
    steps <- c("RawReads", "ReadswithBarcodes", "MappedReads",
               "DeduplicatedReads", "Filtered_Reads", "Reads_Assigned2gene")
    x <- data.table::fread(path, header = FALSE, col.names = c("Step", "Reads"),
                           fill = TRUE)
    x <- tibble::as_tibble(x)
    x$Reads <- suppressWarnings(as.numeric(x$Reads))
    x$Step <- factor(x$Step, levels = unique(c(steps, x$Step)))
    x
}

.readFeatureStats <- function(path) {
    x <- data.table::fread(path)
    x <- tibble::tibble(metric = colnames(x),
                        value = suppressWarnings(as.numeric(unlist(x[1, ]))))
    x
}

.readIntrons <- function(path) {
    n <- data.table::fread(path, select = "N")[["N"]]
    counts <- table(n)
    tibble::tibble(N = as.integer(names(counts)), Reads = as.numeric(counts))
}

.readGeneBody <- function(path) {
    lines <- readLines(path)
    lines <- lines[nzchar(lines)]
    fields <- strsplit(lines, "\t", fixed = TRUE)
    pct <- as.numeric(fields[[1]][-1])
    rows <- lapply(fields[-1], function(r) {
        tibble::tibble(sample = r[1], Percentile = pct,
                       Coverage = as.numeric(r[-1]))
    })
    dplyr::bind_rows(rows)
}

.readReadDistribution <- function(path) {
    lines <- trimws(readLines(path))
    fields <- strsplit(lines, "[[:space:]]+")
    table_rows <- vapply(fields, function(r) {
        length(r) == 4L && r[1] != "Group" && !is.na(suppressWarnings(as.numeric(r[2])))
    }, logical(1))
    rows <- do.call(rbind, fields[table_rows])
    tibble::tibble(Group = rows[, 1],
                   Total_bases = as.numeric(rows[, 2]),
                   Tag_count = as.numeric(rows[, 3]),
                   Tags_per_Kb = as.numeric(rows[, 4]))
}
