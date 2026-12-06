## One group against all the others, for every event.
.contrastOneVsOther <- function(tab, g, min_replicates, min_replicates_other,
                                min_range, min_dPSI) {
    side_min <- c(Group = min_replicates, Other = min_replicates_other)
    res <- tab %>%
        dplyr::mutate(.side = ifelse(.data$.group == g, "Group", "Other")) %>%
        dplyr::group_by(.data$.event, .data$.side) %>%
        dplyr::summarise(
            N.Reps = dplyr::n_distinct(.data$.rep),
            Mean.PSI = mean(.data$PSI),
            TotReads = sum(.data$TOTREADS),
            MinPSI = min(.data$PSI),
            MaxPSI = max(.data$PSI),
            .groups = "drop") %>%
        dplyr::filter(.data$N.Reps >= side_min[.data$.side]) %>%
        dplyr::group_by(.data$.event) %>%
        dplyr::filter(dplyr::n() == 2L) %>%
        ## Gap between the PSI ranges of the two sides: 0 if they overlap.
        dplyr::mutate(RangeGap = pmax(0, max(.data$MinPSI) - min(.data$MaxPSI))) %>%
        dplyr::ungroup() %>%
        dplyr::filter(.data$RangeGap >= min_range)
    if (!nrow(res)) return(NULL)
    res %>%
        dplyr::select(-"MinPSI", -"MaxPSI") %>%
        tidyr::pivot_wider(id_cols = c(".event", "RangeGap"),
                           names_from = ".side",
                           values_from = c("TotReads", "Mean.PSI", "N.Reps"),
                           names_glue = "{.value}_{.side}") %>%
        dplyr::transmute(
            .data$.event,
            EnrichedGrp = g,
            Mean.PSI = .data$Mean.PSI_Group,
            Mean.PSI_Other = .data$Mean.PSI_Other,
            dPSI = .data$Mean.PSI_Group - .data$Mean.PSI_Other,
            RangeGap = .data$RangeGap,
            TotReads = .data$TotReads_Group,
            TotReads_Other = .data$TotReads_Other,
            N.Reps = .data$N.Reps_Group,
            N.Reps_Other = .data$N.Reps_Other) %>%
        dplyr::filter(abs(.data$dPSI) >= min_dPSI)
}

#' Find events whose PSI sets one group apart from all the others
#'
#' Compares every group (for example a tissue layer) with all the other groups
#' pooled together, one event at a time. An event is specific to a group when
#' * its mean PSI differs from the mean of the other groups by at least
#'   `min_dPSI`, and
#' * the PSI values of the group and of the others do not overlap: the gap
#'   between the two ranges is at least `min_range`.
#'
#' With pseudobulk data (one PSI per layer, see [pseudobulkPSI()]) each group
#' has a single value, so set `sample_col` to the group column and
#' `min_replicates = 1`. With replicates (several samples per group) give the
#' sample column in `sample_col`.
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
#' @param verbose Print one line per contrast.
#'
#' @return A tibble with one row per specific event and group: the event
#'   identifier (named as `event_col`), `EnrichedGrp`, `Mean.PSI` of the group
#'   and `Mean.PSI_Other`, `dPSI` (group - others; positive means more
#'   inclusion in the group), `RangeGap`, the reads (`TotReads`,
#'   `TotReads_Other`) and the samples (`N.Reps`, `N.Reps_Other`) of each side.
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
                                   event_col = "event", min_groups = 2,
                                   min_replicates = 2,
                                   min_replicates_other = min_replicates,
                                   min_dPSI = 0.25, min_range = 0.15,
                                   verbose = TRUE) {
    needed <- c(group_col, sample_col, event_col, "PSI", "TOTREADS")
    missing <- setdiff(needed, colnames(psiTable))
    if (length(missing)) {
        stop("Column(s) not found in psiTable: ", paste(missing, collapse = ", "))
    }
    grp <- psiTable[[group_col]]
    groups <- if (is.factor(grp)) levels(droplevels(grp)) else sort(unique(as.character(grp)))

    tab <- tibble::tibble(
        .event = psiTable[[event_col]],
        .group = as.character(grp),
        .rep = psiTable[[sample_col]],
        PSI = psiTable$PSI,
        TOTREADS = psiTable$TOTREADS) %>%
        dplyr::filter(!is.na(.data$PSI)) %>%
        dplyr::group_by(.data$.event) %>%
        dplyr::filter(dplyr::n_distinct(.data$.group) >= min_groups) %>%
        dplyr::ungroup()

    start <- Sys.time()
    res <- lapply(seq_along(groups), function(i) {
        g <- groups[i]
        if (verbose) {
            message(sprintf("contrast %d/%d: %s vs other [%.1f s]", i,
                            length(groups), g,
                            as.numeric(difftime(Sys.time(), start, units = "secs"))))
        }
        .contrastOneVsOther(tab, g, min_replicates, min_replicates_other,
                            min_range, min_dPSI)
    })
    res <- dplyr::bind_rows(res)
    if (!nrow(res)) {
        res <- tibble::tibble(
            .event = psiTable[[event_col]][0], EnrichedGrp = character(),
            Mean.PSI = numeric(), Mean.PSI_Other = numeric(), dPSI = numeric(),
            RangeGap = numeric(), TotReads = numeric(), TotReads_Other = numeric(),
            N.Reps = integer(), N.Reps_Other = integer())
    }
    res$EnrichedGrp <- factor(res$EnrichedGrp, levels = groups)
    names(res)[names(res) == ".event"] <- event_col
    res
}
