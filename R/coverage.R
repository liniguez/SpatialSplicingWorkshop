#' Classify the read coverage of a cassette exon
#'
#' Assigns a coverage class to each exon from its inclusion and exclusion read
#' counts. The classes follow the coverage scores used by vast-tools: an exon
#' is well covered when it has enough exclusion reads, or enough inclusion
#' reads on *both* of its junctions.
#'
#' | Class  | Meaning |
#' |--------|---------|
#' | `SOK`  | well covered, and at least 100 reads in total |
#' | `OK`   | well covered: >= 20 exclusion reads, or >= 20 + 15 inclusion reads on the two junctions |
#' | `LOW`  | >= 15 exclusion reads, or >= 15 + 10 inclusion reads |
#' | `VLOW` | >= 10 exclusion reads, or >= 10 + 5 inclusion reads |
#' | `UNBL` | unbalanced: inclusion reads come mostly from one junction |
#' | `SUFF` | at least 10 reads, but none of the above |
#' | `N`    | fewer than 10 reads |
#'
#' @param total_reads Total reads supporting the event (inclusion + exclusion).
#' @param excl Exclusion reads (reads that skip the exon).
#' @param incl_upstream Inclusion reads on the upstream junction (they end on
#'   the exon's acceptor site).
#' @param incl_downstream Inclusion reads on the downstream junction (they
#'   start at the exon's donor site).
#'
#' @return A character vector with one class per exon.
#' @export
#' @examples
#' coverageScore(total_reads = c(150, 40, 5), excl = c(30, 0, 2),
#'               incl_upstream = c(60, 25, 2), incl_downstream = c(60, 18, 1))
coverageScore <- function(total_reads, excl, incl_upstream, incl_downstream) {
    both_junctions <- function(a, b) {
        (incl_upstream >= a & incl_downstream >= b) |
            (incl_upstream >= b & incl_downstream >= a)
    }
    ok   <- excl >= 20 | both_junctions(20, 15)
    low  <- excl >= 15 | both_junctions(15, 10)
    vlow <- excl >= 10 | both_junctions(10, 5)
    dplyr::case_when(
        total_reads >= 100 & ok ~ "SOK",
        total_reads < 100 & ok ~ "OK",
        low ~ "LOW",
        vlow ~ "VLOW",
        excl < 10 & (incl_upstream >= 20 | incl_downstream >= 20) ~ "UNBL",
        total_reads >= 10 ~ "SUFF",
        .default = "N"
    )
}
