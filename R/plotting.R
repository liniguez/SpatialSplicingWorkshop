#' Plot the inclusion of one exon per group and on the tissue
#'
#' Left: the PSI of the exon in each group (points and line) and its reads
#' (grey bars, right axis). Right: the tissue, with every spot coloured by
#' the PSI of its group, a "cluster view" of the same values.
#'
#' @param psi_table Output of [calcPSI()] with a `group`.
#' @param sce The splicing object given to [calcPSI()]; its `colData`
#'   needs `array_row` and `array_col`.
#' @param event Row name of the exon (its `ID`).
#' @param group Name of the `colData` column of `sce`, or a vector with one
#'   value per spot, that gave the groups of `psi_table`. `NULL` takes the
#'   first `colData` column that holds all the groups.
#' @param colors Named colours of the groups.
#' @param title Plot title; defaults to `event`.
#'
#' @return A `patchwork` of two `ggplot`s.
#' @export
plotEvent <- function(psi_table, sce, event, group = NULL, colors = NULL,
                      title = event) {
    if (!requireNamespace("patchwork", quietly = TRUE)) {
        stop("plotEvent() needs the 'patchwork' package.")
    }
    ev <- psi_table[psi_table$ID == event, ]
    if (!nrow(ev)) stop("No PSI for '", event, "' in psi_table.")
    scale_reads <- max(ev$TOTREADS)
    p_psi <- ggplot2::ggplot(ev, ggplot2::aes(x = .data$group)) +
        ggplot2::geom_col(ggplot2::aes(y = .data$TOTREADS / scale_reads),
                          fill = "grey85") +
        ggplot2::geom_line(ggplot2::aes(y = .data$PSI, group = 1)) +
        ggplot2::geom_point(ggplot2::aes(y = .data$PSI, color = .data$group),
                            size = 3.5, show.legend = FALSE) +
        ggplot2::scale_y_continuous(
            name = "PSI", limits = c(0, 1),
            sec.axis = ggplot2::sec_axis(~ . * scale_reads, name = "Reads")) +
        ggplot2::labs(x = NULL, y = "PSI", title = title) +
        ggplot2::theme_bw() +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1),
                       plot.margin = ggplot2::margin(5.5, 5.5, 5.5, 40))
    if (!is.null(colors)) p_psi <- p_psi + ggplot2::scale_color_manual(values = colors)

    spots <- as.data.frame(SummarizedExperiment::colData(sce))
    groups <- as.character(unique(psi_table$group))
    if (is.null(group)) {
        has_all <- vapply(spots, function(v) all(groups %in% as.character(v)),
                          logical(1))
        if (!any(has_all)) {
            stop("No colData column holds the groups of psi_table: give 'group'.")
        }
        group <- names(spots)[which(has_all)[1]]
    }
    if (length(group) == 1L && nrow(spots) != 1L) group <- spots[[group]]
    if (length(group) != nrow(spots)) {
        stop("'group' needs one value per spot (column).")
    }
    spots$PSI <- ev$PSI[match(as.character(group), as.character(ev$group))]
    p_map <- .spotGrid(spots, "PSI", title = "PSI of each group") +
        ggplot2::scale_color_viridis_c(limits = c(0, 1), na.value = "grey90")
    patchwork::wrap_plots(p_psi, p_map)
}

## The Visium spot grid (hexagonal: rows are sqrt(3) columns apart).
.spotGrid <- function(data, color, size = 1.5, title = NULL) {
    ggplot2::ggplot(as.data.frame(data),
                    ggplot2::aes(x = .data$array_col, y = -.data$array_row)) +
        ggplot2::geom_point(ggplot2::aes(color = .data[[color]]),
                            shape = 16, size = size) +
        ggplot2::coord_fixed(ratio = sqrt(3)) +
        ggplot2::labs(title = title) +
        ggplot2::theme_void(base_size = 10)
}
