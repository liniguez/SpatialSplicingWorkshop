## Sum the columns of a features x spots matrix by group: returns a sparse
## features x groups matrix.
.sumByGroup <- function(x, groups) {
    design <- Matrix::t(Matrix::fac2sparse(groups))
    x <- methods::as(x, "CsparseMatrix")
    methods::as(x %*% design, "CsparseMatrix")
}

## The non-zero cells of a sparse matrix: their 0-based linear index (column
## by column, so already sorted) and their values.
.cellKeys <- function(m) {
    m <- methods::as(m, "CsparseMatrix")
    list(key = m@i + rep(seq_len(ncol(m)) - 1, diff(m@p)) * as.numeric(nrow(m)),
         x = m@x)
}

## Values of a sparse matrix at the cells given by their 0-based linear index.
## match() hashes its second argument, so the (few) wanted cells are hashed,
## not every cell of the matrix.
.valuesAt <- function(m, key) {
    cells <- .cellKeys(m)
    pos <- match(cells$key, key)
    hit <- !is.na(pos)
    v <- numeric(length(key))
    v[pos[hit]] <- cells$x[hit]
    v
}

.splicingAssays <- function(sce, assays) {
    missing <- setdiff(assays, SummarizedExperiment::assayNames(sce))
    if (length(missing)) {
        stop("Assay(s) not found: ", paste(missing, collapse = ", "),
             ". Is this the splicepy output of LiteraC?")
    }
    lapply(assays, function(a) SummarizedExperiment::assay(sce, a))
}

#' Percent spliced in (PSI) of every exon, per spot or per group of spots
#'
#' `calcPSI()` computes the PSI of each exon in each spot (the default) or,
#' given a `group`, adds up the reads of all the spots in each group (a tissue
#' layer, a cluster...) and computes the PSI from the pooled counts. A single
#' Visium spot holds only a few reads on any one exon, so pooling gives far
#' more precise PSI values.
#'
#' The four splicepy layers count, per exon and spot:
#' * `incl_acceptor`: reads with a junction that ends at the exon's acceptor
#'   (upstream inclusion junction);
#' * `incl_donor`: reads with a junction that starts at the exon's donor
#'   (downstream inclusion junction);
#' * `incl_both`: reads that contain both inclusion junctions. Long reads often
#'   span the whole exon, so these reads are already in the two counts above;
#' * `excl`: reads with a junction that skips the exon.
#'
#' Each read is counted once:
#' inclusion = `incl_acceptor` + `incl_donor` - `incl_both`, and
#' PSI = inclusion / (inclusion + `excl`).
#'
#' @param sce A `SummarizedExperiment` (or `SingleCellExperiment`) with the
#'   splicepy layers as assays: exons in rows, spots in columns.
#' @param group Name of a `colData` column, or a vector with one value per
#'   spot, that gives the group of each spot. Spots with `NA` are left out.
#'   Defaults to the column names, that is, one group per spot (barcode).
#' @param assays Names of the four assays, in the order excl, acceptor, donor,
#'   both.
#' @param keep_uncovered Keep exons with coverage class `N` (fewer than 10
#'   reads). Default `FALSE`.
#'
#' @return A tibble with one row per exon and group with reads on the exon:
#'   `ID` (the row name of the exon), `group`, the summed counts (`excl`,
#'   `incl_acceptor`, `incl_donor`, `incl_both`, `inclusion`, `TOTREADS`),
#'   `PSI`, the coverage class `SCORE` (see [coverageScore()]), the number of
#'   spots with exclusion (`BC_excl`) or inclusion (`BC_incl`) reads, and
#'   `Class`: `Cons` (PSI > 0.9), `Cryp` (PSI < 0.1) or `AS`.
#' @export
#' @examples
#' sce <- SummarizedExperiment::SummarizedExperiment(
#'     assays = list(
#'         excl = matrix(c(5, 0, 6, 1, 0, 9), 2,
#'                       dimnames = list(c("e1", "e2"), paste0("s", 1:3))),
#'         incl_acceptor = matrix(c(10, 4, 0, 8, 12, 2), 2),
#'         incl_donor = matrix(c(9, 5, 1, 7, 11, 1), 2),
#'         incl_both = matrix(c(8, 4, 0, 6, 10, 1), 2)))
#' ## One PSI per spot
#' calcPSI(sce, keep_uncovered = TRUE)
#' ## Pooling the spots of each group
#' calcPSI(sce, group = c("A", "A", "B"), keep_uncovered = TRUE)
calcPSI <- function(sce, group = colnames(sce),
                    assays = c(excl = "excl",
                               acceptor = "incl_acceptor",
                               donor = "incl_donor",
                               both = "incl_both"),
                    keep_uncovered = FALSE) {
    if (is.null(group)) group <- as.character(seq_len(ncol(sce)))
    if (length(group) == 1L && ncol(sce) != 1L) {
        group <- SummarizedExperiment::colData(sce)[[group]]
    }
    if (length(group) != ncol(sce)) {
        stop("'group' needs one value per spot (column).")
    }
    keep <- !is.na(group)
    sce <- sce[, keep]
    group <- group[keep]
    ## One spot per group (the default): no sums are needed, and the groups
    ## keep the order of the columns.
    one_per_group <- !anyDuplicated(group)
    if (is.factor(group)) {
        group <- droplevels(group)
        one_per_group <- one_per_group && identical(levels(group), as.character(group))
    } else {
        group <- if (one_per_group) factor(group, levels = unique(group)) else factor(group)
    }

    a <- .splicingAssays(sce, assays)
    names(a) <- c("excl", "acceptor", "donor", "both")
    events <- rownames(sce)
    if (is.null(events)) events <- as.character(seq_len(nrow(sce)))

    sum_by <- if (one_per_group) {
        function(m) methods::as(m, "CsparseMatrix")
    } else {
        function(m) .sumByGroup(m, group)
    }
    sums <- lapply(a, sum_by)
    bc_excl <- sum_by(a$excl > 0)
    bc_incl <- sum_by((a$acceptor > 0) | (a$donor > 0))
    rm(a)

    ## Only exon x group cells with reads (10 or more unless keep_uncovered)
    ## can have a PSI: work on those alone, so that one group per spot stays
    ## small. Fewer than 10 reads is exactly the coverage class "N".
    total <- .cellKeys(sums$acceptor + sums$donor - sums$both + sums$excl)
    sel <- total$x > 0 & (keep_uncovered | total$x >= 10)
    key <- total$key[sel]
    rm(total)
    nr <- as.numeric(length(events))
    out <- tibble::tibble(
        ID = events[key %% nr + 1],
        group = factor(levels(group)[key %/% nr + 1], levels = levels(group)),
        excl = .valuesAt(sums$excl, key),
        incl_acceptor = .valuesAt(sums$acceptor, key),
        incl_donor = .valuesAt(sums$donor, key),
        incl_both = .valuesAt(sums$both, key),
        BC_excl = .valuesAt(bc_excl, key),
        BC_incl = .valuesAt(bc_incl, key)
    )
    out <- dplyr::mutate(
        out,
        inclusion = .data$incl_acceptor + .data$incl_donor - .data$incl_both,
        TOTREADS = .data$inclusion + .data$excl,
        PSI = .data$inclusion / .data$TOTREADS,
        SCORE = coverageScore(.data$TOTREADS, .data$excl,
                              .data$incl_acceptor, .data$incl_donor)
    )
    if (!keep_uncovered) out <- dplyr::filter(out, .data$SCORE != "N")
    out <- dplyr::filter(out, !is.na(.data$PSI))
    dplyr::mutate(out, Class = dplyr::case_when(
        .data$PSI > 0.9 ~ "Cons",
        .data$PSI < 0.1 ~ "Cryp",
        .default = "AS"))
}

#' Inclusion and exclusion reads of one exon in every spot
#'
#' @inheritParams calcPSI
#' @param event Row name (or index) of the exon.
#'
#' @return A tibble with one row per spot: `spot` (the column name), the four
#'   read counts, `inclusion`, `TOTREADS` and `PSI` (`NA` for spots without
#'   reads on the exon).
#' @export
perSpotPSI <- function(sce, event,
                       assays = c(excl = "excl",
                                  acceptor = "incl_acceptor",
                                  donor = "incl_donor",
                                  both = "incl_both")) {
    a <- .splicingAssays(sce[event, ], assays)
    v <- lapply(a, function(m) as.vector(as.matrix(m)))
    out <- tibble::tibble(
        spot = colnames(sce),
        excl = v[[1]], incl_acceptor = v[[2]],
        incl_donor = v[[3]], incl_both = v[[4]])
    dplyr::mutate(
        out,
        inclusion = .data$incl_acceptor + .data$incl_donor - .data$incl_both,
        TOTREADS = .data$inclusion + .data$excl,
        PSI = ifelse(.data$TOTREADS > 0, .data$inclusion / .data$TOTREADS,
                     NA_real_))
}
