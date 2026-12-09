#' SpatialSplicingWorkshop: alternative splicing in space with long reads
#'
#' Companion package of the workshop. It reads the output of the LiteraC
#' long-read pipeline (QC, gene counts and per-spot splicing counts) into
#' Bioconductor objects, pools the splicing reads of tissue layers, and finds
#' exons whose inclusion sets one layer apart.
#'
#' @keywords internal
#' @importFrom rlang .data
#' @importFrom dplyr %>%
#' @importFrom SingleCellExperiment SingleCellExperiment
#' @importFrom SpatialExperiment SpatialExperiment
#' @importFrom rhdf5 h5ls
"_PACKAGE"
