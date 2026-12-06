#' Colours for the layers of the olfactory bulb
#'
#' @param layers Layer names, in the order they should take the colours.
#' @return A named character vector of colours (colour-blind safe, Okabe-Ito).
#' @export
layerColors <- function(layers) {
    pal <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2",
             "#D55E00", "#CC79A7", "#999999")
    layers <- as.character(layers)
    stats::setNames(rep_len(pal, length(layers)), layers)
}

#' Draw a value on the Visium spot grid
#'
#' @param data A data frame with `array_row` and `array_col` (for example
#'   `as.data.frame(colData(spe))`).
#' @param color Column to colour the spots by (a string).
#' @param size Spot size.
#' @param title Plot title.
#'
#' @return A `ggplot`. Add a colour scale to it as usual.
#' @export
plotSpots <- function(data, color, size = 1.5, title = NULL) {
    ggplot2::ggplot(as.data.frame(data),
                    ggplot2::aes(x = .data$array_col, y = -.data$array_row)) +
        ggplot2::geom_point(ggplot2::aes(color = .data[[color]]),
                            shape = 16, size = size) +
        ggplot2::coord_fixed(ratio = sqrt(3)) +
        ggplot2::labs(title = title) +
        ggplot2::theme_void(base_size = 10)
}

#' Plot the inclusion of one exon per group and on the tissue
#'
#' Left: the PSI of the exon in each group (points and line) and its reads
#' (grey bars, right axis). Right: the PSI of every spot with reads on the
#' exon, on the spot grid.
#'
#' @param psi_table Output of [pseudobulkPSI()].
#' @param sce The splicing object given to [pseudobulkPSI()]; its `colData`
#'   needs `array_row` and `array_col`.
#' @param event Row name of the exon.
#' @param colors Named colours of the groups (see [layerColors()]).
#' @param title Plot title; defaults to `event`.
#'
#' @return A `patchwork` of two `ggplot`s.
#' @export
plotEvent <- function(psi_table, sce, event, colors = NULL, title = event) {
    if (!requireNamespace("patchwork", quietly = TRUE)) {
        stop("plotEvent() needs the 'patchwork' package.")
    }
    ev <- psi_table[psi_table$event == event, ]
    if (!nrow(ev)) stop("No PSI for '", event, "' in psi_table.")
    scale_reads <- max(ev$TOTREADS)
    p_psi <- ggplot2::ggplot(ev, ggplot2::aes(x = .data$group, y = .data$PSI)) +
        ggplot2::geom_col(ggplot2::aes(y = .data$TOTREADS / scale_reads),
                          fill = "grey85") +
        ggplot2::geom_line(ggplot2::aes(group = 1)) +
        ggplot2::geom_point(ggplot2::aes(color = .data$group), size = 3.5,
                            show.legend = FALSE) +
        ggplot2::scale_y_continuous(
            limits = c(0, 1),
            sec.axis = ggplot2::sec_axis(~ . * scale_reads, name = "Reads")) +
        ggplot2::labs(x = NULL, title = title) +
        ggplot2::theme_bw() +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
    if (!is.null(colors)) p_psi <- p_psi + ggplot2::scale_color_manual(values = colors)

    spots <- as.data.frame(SummarizedExperiment::colData(sce))
    per_spot <- perSpotPSI(sce, event)
    spots$PSI <- per_spot$PSI[match(rownames(spots), per_spot$spot)]
    p_map <- plotSpots(spots[!is.na(spots$PSI), ], "PSI",
                       title = "PSI in spots with reads") +
        ggplot2::scale_color_viridis_c(limits = c(0, 1))
    patchwork::wrap_plots(p_psi, p_map)
}
