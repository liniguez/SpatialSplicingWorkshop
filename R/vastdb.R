## "a+b+c" -> c("a", "b", "c"), one row per value, keeping the id.
.expandPlus <- function(values, ids, name) {
    parts <- strsplit(as.character(values), "+", fixed = TRUE)
    out <- data.frame(id = rep(ids, lengths(parts)), value = unlist(parts))
    names(out) <- c("id", name)
    out
}

#' Match splicepy exons to VastDB exon events
#'
#' Links each exon of the splicepy output to the VastDB cassette exon event
#' (`EX...`) with the same chromosome and coordinates, to bring in the VastDB
#' identifier, the exon length (`LE_o`) and the event type (`COMPLEX`).
#' Exons with alternative ends (`a+b` coordinates) match on any combination.
#'
#' @param exons The `rowData` of [readSplicepy()] (with `CHROM`, `STARTS`,
#'   `ENDS`), as a data frame.
#' @param vastdb_file VastDB `EVENT_INFO`/`REFERENCE-ALL_ANNOT` table of the
#'   same genome assembly (for mouse mm10, `REFERENCE-ALL_ANNOT-Mm2*.tab`).
#'
#' @return `exons` as a tibble with an `event` column (its row names) and the
#'   VastDB columns `EVENT`, `COORD_o`, `LE_o`, `FULL_CO` and `COMPLEX` (`NA`
#'   without a match). An exon can match more than one VastDB event.
#' @export
matchVastDB <- function(exons, vastdb_file) {
    ex <- tibble::as_tibble(as.data.frame(exons), rownames = "event")
    vast <- data.table::fread(vastdb_file, sep = "\t", select = 1:7)
    vast <- as.data.frame(vast[grepl("EX", vast$EVENT), ])
    vast$CHR <- sub(":.*", "", vast$REF_CO)
    ## FULL_CO = upstream_exon,EXON,downstream_exon; keep the middle one.
    mid <- vapply(strsplit(vast$FULL_CO, ",", fixed = TRUE),
                  function(x) if (length(x) >= 2) x[2] else NA_character_,
                  character(1))
    se <- strsplit(mid, "-", fixed = TRUE)
    v_start <- .expandPlus(vapply(se, `[`, character(1), 1), vast$EVENT, "START")
    v_end <- .expandPlus(vapply(se, `[`, character(1), 2), vast$EVENT, "END")
    v_coords <- dplyr::inner_join(v_start, v_end, by = "id",
                                  relationship = "many-to-many")
    v_coords$CHR <- vast$CHR[match(v_coords$id, vast$EVENT)]

    e_start <- .expandPlus(ex$STARTS, ex$event, "START")
    e_end <- .expandPlus(ex$ENDS, ex$event, "END")
    e_coords <- dplyr::inner_join(e_start, e_end, by = "id",
                                  relationship = "many-to-many")
    e_coords$CHR <- ex$CHROM[match(e_coords$id, ex$event)]

    hits <- dplyr::inner_join(e_coords, v_coords,
                              by = c("CHR", "START", "END"),
                              suffix = c("", ".vast"),
                              relationship = "many-to-many")
    hits <- unique(data.frame(event = hits$id, EVENT = hits$id.vast))
    keep <- intersect(c("EVENT", "COORD_o", "LE_o", "FULL_CO", "COMPLEX"),
                      colnames(vast))
    hits <- dplyr::left_join(hits, vast[, keep], by = "EVENT")
    dplyr::left_join(ex, hits, by = "event")
}
