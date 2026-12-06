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
