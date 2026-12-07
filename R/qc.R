## Readers for the QC tables that LiteraC writes under QC/. One function per
## table, each taking the path of the file.

#' Read the read funnel of a LiteraC run
#'
#' LiteraC counts the reads left after each step of the pipeline in
#' `QC/summaries/<id>.number_summary.txt`.
#'
#' @param path Path of `<id>.number_summary.txt`.
#' @param main_steps Steps to keep, in order. `NULL` keeps them all.
#'
#' @return A tibble with `Step` (a factor in pipeline order), `Reads` and
#'   `Percent` (of the raw reads).
#' @export
readReadFunnel <- function(path,
                           main_steps = c("RawReads", "ReadswithBarcodes",
                                          "MappedReads", "DeduplicatedReads",
                                          "Filtered_Reads",
                                          "Reads_Assigned2gene")) {
    x <- utils::read.delim(path, header = FALSE, col.names = c("Step", "Reads"))
    x$Reads <- suppressWarnings(as.numeric(x$Reads))
    raw <- x$Reads[x$Step == "RawReads"][1]
    if (!is.null(main_steps)) x <- x[x$Step %in% main_steps, ]
    levels <- if (is.null(main_steps)) unique(x$Step) else intersect(main_steps, x$Step)
    tibble::tibble(Step = factor(x$Step, levels = levels),
                   Reads = x$Reads,
                   Percent = 100 * x$Reads / raw)
}

#' Read the aligned read lengths of a LiteraC run
#'
#' @param path Path of `QC/readlength/<id>.mapped_length.tab`: the number of
#'   mapped reads (`Count`) of each aligned length (`Length`).
#' @return A tibble with `Length` and `Count`.
#' @export
readReadLengths <- function(path) {
    tibble::as_tibble(utils::read.delim(path))
}

#' Read where the aligned bases fall (Picard CollectRnaSeqMetrics)
#'
#' @param path Path of `QC/feature_stats/<id>.feature_stats.txt`.
#' @return A tibble with the fraction of aligned bases in `CDS`, `UTR`,
#'   `Intronic` and `Intergenic` regions (`Feature`, `Fraction`).
#' @export
readFeatureStats <- function(path) {
    x <- utils::read.delim(path)
    metrics <- c(CDS = "PCT_CODING_BASES", UTR = "PCT_UTR_BASES",
                 Intronic = "PCT_INTRONIC_BASES",
                 Intergenic = "PCT_INTERGENIC_BASES")
    tibble::tibble(Feature = factor(names(metrics), levels = names(metrics)),
                   Fraction = as.numeric(unlist(x[1, metrics])))
}

#' Read the number of introns per read
#'
#' LiteraC writes one line per read in `QC/CIGAR_stats/<id>.cigar_stats.tsv.gz`
#' (the `N` column is the number of introns of the alignment). The workshop
#' data holds a summary, `<id>.introns_per_read.tsv`, with columns `N` and
#' `Reads`; both files are accepted.
#'
#' @param path Path of either file.
#' @return A tibble with `N` (introns in a read) and `Reads`.
#' @export
readIntronsPerRead <- function(path) {
    x <- data.table::fread(path)
    if (!"Reads" %in% colnames(x)) {
        counts <- table(x[["N"]])
        return(tibble::tibble(N = as.integer(names(counts)),
                              Reads = as.numeric(counts)))
    }
    tibble::as_tibble(x[, c("N", "Reads")])
}

#' Read the sequencing saturation of each barcode
#'
#' @param path Path of `QC/saturation/<id>.satperBC.tab.gz`: for each barcode
#'   the reads before (`Count_File1`) and after (`Count_File2`) UMI
#'   deduplication.
#' @return A tibble with `Barcode`, `Reads`, `Molecules` and
#'   `Saturation` (1 - molecules / reads).
#' @export
readSaturation <- function(path) {
    x <- utils::read.delim(path)
    tibble::tibble(Barcode = x$Barcode,
                   Reads = x$Count_File1,
                   Molecules = x$Count_File2,
                   Saturation = suppressWarnings(as.numeric(x$Saturation)))
}
