#' Find events whose PSI sets one group apart from all the others
#'
#' Compares every group (for example a tissue layer) with all the other groups
#' pooled together, one event at a time. An event is specific to a group when
#' * its mean PSI differs from the mean of the other groups by at least
#'   `min_dPSI`, and
#' * the PSI values of the group and of the others do not overlap: the gap
#'   between the two ranges is at least `min_range`.
#'
#' Events that are constitutive in every group (every PSI above `cons_psi`)
#' or cryptic in every group (every PSI below `cryp_psi`) are removed first:
#' they cannot be specific, and they would only inflate the background of
#' tested events returned with `all_events = TRUE`.
#'
#' With pseudobulk data (one PSI per layer, see [calcPSI()]) each group
#' has a single value, so set `sample_col` to the group column and
#' `min_replicates = 1`. With replicates (several samples per group) give the
#' sample column in `sample_col`; each sample must belong to a single group.
#'
#' All the contrasts are computed in one pass: the rows are summarised once per
#' event and group, and the values of "the other groups" come from the totals
#' of the event minus those of the group.
#'
#' @param psiTable A data frame with one row per event and sample, with
#'   columns `PSI` and `TOTREADS` and the columns named below.
#' @param group_col Column with the group of each row.
#' @param sample_col Column with the sample (replicate) of each row.
#' @param event_col Column with the event identifier.
#' @param min_groups Keep only events quantified in at least this many groups.
#' @param min_replicates Minimum number of samples of the group itself.
#' @param min_replicates_other Minimum number of samples among the other
#'   groups.
#' @param min_dPSI Minimum absolute difference of mean PSI (0-1 scale).
#' @param min_range Minimum gap between the PSI ranges (0-1 scale).
#' @param cons_psi,cryp_psi Remove the events whose PSI is above `cons_psi`
#'   (constitutive) or below `cryp_psi` (cryptic) in every group, as the
#'   classes `Cons` and `Cryp` of [calcPSI()]. `NULL` keeps them.
#' @param all_events If `TRUE`, return every event and group that was tested
#'   (enough samples in the group and in the others), whether specific or not,
#'   with a logical column `Specific`. Useful to compare the specific events
#'   with all the events that could have been found.
#'
#' @return A tibble with one row per specific event and group: the event
#'   identifier (named as `event_col`), `EnrichedGrp`, `Mean.PSI` of the group
#'   and `Mean.PSI_Other`, `dPSI` (group - others; positive means more
#'   inclusion in the group), `RangeGap`, the reads (`TotReads`,
#'   `TotReads_Other`) and the samples (`N.Reps`, `N.Reps_Other`) of each side.
#'   With `all_events = TRUE`, one row per tested event and group, plus the
#'   column `Specific`.
#' @export
#' @examples
#' psi <- data.frame(
#'     event = rep(c("ex1", "ex2"), each = 4),
#'     layer = rep(c("GCL", "MCL", "EPL", "GL"), 2),
#'     PSI = c(0.9, 0.2, 0.25, 0.3, 0.5, 0.55, 0.45, 0.5),
#'     TOTREADS = 100)
#' getGroupSpecificEvents(psi, group_col = "layer", sample_col = "layer",
#'                        event_col = "event", min_replicates = 1)
getGroupSpecificEvents <- function(psiTable, group_col, sample_col = group_col,
                                   event_col = "ID", min_groups = 2,
                                   min_replicates = 2,
                                   min_replicates_other = min_replicates,
                                   min_dPSI = 0.25, min_range = 0.15,
                                   cons_psi = 0.9, cryp_psi = 0.1,
                                   all_events = FALSE) {
    needed <- c(group_col, sample_col, event_col, "PSI", "TOTREADS")
    missing <- setdiff(needed, colnames(psiTable))
    if (length(missing)) {
        stop("Column(s) not found in psiTable: ", paste(missing, collapse = ", "))
    }
    grp <- psiTable[[group_col]]
    groups <- if (is.factor(grp)) levels(droplevels(grp)) else sort(unique(as.character(grp)))

    rows <- data.table::data.table(
        event = psiTable[[event_col]], group = as.character(grp),
        rep = psiTable[[sample_col]], PSI = psiTable$PSI,
        TOTREADS = psiTable$TOTREADS)
    rows <- rows[!is.na(rows$PSI)]
    by <- c("event", "group")

    ## 1. One row per event and group (data.table's fast built-in sums,
    ##    minima and maxima).
    by_group <- rows[, list(n = .N, sumPSI = sum(PSI), TotReads = sum(TOTREADS),
                            MinPSI = min(PSI), MaxPSI = max(PSI)), by = by]
    n_reps <- unique(rows, by = c(by, "rep"))[, list(N.Reps = .N), by = by]
    by_group <- n_reps[by_group, on = by]

    ## 2. Per event: totals, and the two lowest minima and two highest maxima,
    ##    to get the PSI range of "the other groups" without the group itself.
    data.table::setorderv(by_group, c("event", "MinPSI"))
    lows <- by_group[, list(min1 = MinPSI[1L], min2 = MinPSI[2L]), by = "event"]
    data.table::setorderv(by_group, c("event", "MaxPSI"), order = c(1L, -1L))
    totals <- by_group[, list(max1 = MaxPSI[1L], max2 = MaxPSI[2L],
                              nGroups = .N, N.Reps_all = sum(N.Reps),
                              n_all = sum(n), sumPSI_all = sum(sumPSI),
                              TotReads_all = sum(TotReads)), by = "event"]
    totals <- totals[totals$nGroups >= min_groups]
    res <- lows[totals, on = "event"][by_group, on = "event", nomatch = NULL]
    ## Always constitutive or always cryptic: min1 and max1 are the lowest and
    ## highest PSI of the event over all the groups.
    if (!is.null(cons_psi)) res <- res[!(res$min1 > cons_psi)]
    if (!is.null(cryp_psi)) res <- res[!(res$max1 < cryp_psi)]

    ## 3. Each group against the rest.
    res[, `:=`(
        N.Reps_Other = N.Reps_all - N.Reps,
        Mean.PSI = sumPSI / n,
        Mean.PSI_Other = (sumPSI_all - sumPSI) / (n_all - n),
        TotReads_Other = TotReads_all - TotReads,
        MinOther = ifelse(MinPSI == min1, min2, min1),
        MaxOther = ifelse(MaxPSI == max1, max2, max1))]
    res[, `:=`(dPSI = Mean.PSI - Mean.PSI_Other,
               RangeGap = pmax(0, pmax(MinPSI, MinOther) - pmin(MaxPSI, MaxOther)))]
    ## A value exactly on a threshold passes, whatever the rounding.
    tol <- sqrt(.Machine$double.eps)
    res <- res[res$N.Reps >= min_replicates &
                   res$N.Reps_Other >= max(1, min_replicates_other)]
    specific <- !is.na(res$RangeGap) & res$RangeGap >= min_range - tol &
        abs(res$dPSI) >= min_dPSI - tol
    if (!all_events) res <- res[specific]

    out <- tibble::tibble(
        event = res$event,
        EnrichedGrp = factor(res$group, levels = groups),
        Mean.PSI = res$Mean.PSI, Mean.PSI_Other = res$Mean.PSI_Other,
        dPSI = res$dPSI, RangeGap = res$RangeGap,
        TotReads = res$TotReads, TotReads_Other = res$TotReads_Other,
        N.Reps = res$N.Reps, N.Reps_Other = res$N.Reps_Other)
    if (all_events) out$Specific <- specific
    out <- out[order(out$EnrichedGrp, out[[1]]), ]
    names(out)[1] <- event_col
    out
}

## data.table syntax (`:=`, .N) inside the package without importing it whole.
.datatable.aware <- TRUE

## Columns used inside data.table expressions.
utils::globalVariables(c(
    ".N", ":=", "N.Reps", "n", "sumPSI", "TotReads", "MinPSI", "MaxPSI",
    "PSI", "TOTREADS", "N.Reps_all", "n_all", "sumPSI_all", "TotReads_all",
    "min1", "min2", "max1", "max2", "Mean.PSI", "Mean.PSI_Other", "MinOther",
    "MaxOther", "rep", "nGroups"))
