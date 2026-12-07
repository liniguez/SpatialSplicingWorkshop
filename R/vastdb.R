## "a+b+c" -> c("a", "b", "c"), one row per value, keeping the id.
.expandPlus <- function(values, ids, name) {
    if (is.numeric(values)) values <- format(values, scientific = FALSE, trim = TRUE)
    parts <- strsplit(as.character(values), "+", fixed = TRUE)
    out <- data.frame(id = rep(as.character(ids), lengths(parts)),
                      value = unlist(parts))
    names(out) <- c("id", name)
    out
}

## Columns of the VastDB event table that matchVastDB() uses or returns.
.VASTDB_COLS <- c("GENE", "EVENT", "COORD_o", "LE_o", "FULL_CO")

#' Match exons to VastDB exon events by their coordinates
#'
#' Links each exon of the splicing counts (`rowData` of [readSplicepy()]) to
#' the VastDB cassette exon event (`MmuEX...`) with the same chromosome, start
#' and end, to bring in the VastDB identifier and the exon length.
#'
#' * The chromosome of a VastDB event comes from `COORD_o`
#'   (`chrom:start-end`).
#' * Its start and end come from the middle exon of `FULL_CO`
#'   (`upstream,START-END,downstream`).
#' * Exons with alternative splice sites have their ends joined with `+`, in
#'   VastDB (`FULL_CO`) as in LiteraC (`STARTS`, `ENDS`): any combination of a
#'   start and an end can match.
#'
#' @param exons The `rowData` of [readSplicepy()], with `CHROM`, `STARTS` and
#'   `ENDS` (character or factor), and the exon identifiers as row names.
#' @param vastdb The VastDB event table of the same assembly (for mouse,
#'   `EVENT_INFO-mm10.tab.gz` from <https://vastdb.crg.eu/downloads/mm10/>),
#'   with columns `EVENT`, `COORD_o`, `LE_o` and `FULL_CO`: a path or URL, or
#'   the table already read.
#'
#' @return `exons` as a tibble with an `event` column (its row names) and the
#'   VastDB columns `EVENT`, `COORD_o`, `LE_o` and `FULL_CO` (`NA` without a
#'   match). Columns of `exons` with those names are replaced. An exon can
#'   match more than one VastDB event, and then has one row per event.
#' @export
#' @examples
#' vast <- data.frame(
#'     GENE = "Grin1", EVENT = "MmuEX0000001",
#'     COORD_o = "chr2:25294438-25294548", LE_o = 111,
#'     FULL_CO = "chr2:25290100,25294438-25294548,25300000")
#' exons <- data.frame(CHROM = "chr2", STARTS = "25294438", ENDS = "25294548",
#'                     row.names = "Grin1:chr2:25294438-25294548")
#' matchVastDB(exons, vast)
matchVastDB <- function(exons, vastdb) {
    vast <- if (is.character(vastdb)) .readVastDB(vastdb) else as.data.frame(vastdb)
    missing <- setdiff(c("EVENT", "COORD_o", "FULL_CO"), colnames(vast))
    if (length(missing)) {
        stop("Column(s) not found in the VastDB table: ",
             paste(missing, collapse = ", "))
    }
    vast <- vast[grepl("EX", vast$EVENT), ]
    vast$CHR <- sub(":.*", "", vast$COORD_o)

    ex <- as.data.frame(exons)
    ex[] <- lapply(ex, function(x) if (is.factor(x)) as.character(x) else x)
    keep <- intersect(c("EVENT", "COORD_o", "LE_o", "FULL_CO"), colnames(vast))
    ex <- tibble::as_tibble(ex[, setdiff(colnames(ex), keep), drop = FALSE],
                            rownames = "event")

    ## Middle exon of FULL_CO: "upstream,START-END,downstream".
    mid <- vapply(strsplit(vast$FULL_CO, ",", fixed = TRUE),
                  function(x) if (length(x) >= 2) x[2] else NA_character_,
                  character(1))
    se <- strsplit(mid, "-", fixed = TRUE)
    v_coords <- dplyr::inner_join(
        .expandPlus(vapply(se, `[`, character(1), 1), vast$EVENT, "START"),
        .expandPlus(vapply(se, `[`, character(1), 2), vast$EVENT, "END"),
        by = "id", relationship = "many-to-many")
    v_coords$CHR <- vast$CHR[match(v_coords$id, vast$EVENT)]

    e_coords <- dplyr::inner_join(
        .expandPlus(ex$STARTS, ex$event, "START"),
        .expandPlus(ex$ENDS, ex$event, "END"),
        by = "id", relationship = "many-to-many")
    e_coords$CHR <- ex$CHROM[match(e_coords$id, ex$event)]

    hits <- dplyr::inner_join(e_coords, v_coords, by = c("CHR", "START", "END"),
                              suffix = c("", ".vast"),
                              relationship = "many-to-many")
    hits <- unique(data.frame(event = hits$id, EVENT = hits$id.vast))
    hits <- dplyr::left_join(hits, unique(vast[, keep]), by = "EVENT")
    dplyr::left_join(ex, hits, by = "event", relationship = "one-to-many")
}

## The columns of a VastDB event table that matchVastDB() needs.
.readVastDB <- function(path) {
    if (file.exists(path) && grepl("\\.gz$", path)) {
        x <- utils::read.delim(path, quote = "", stringsAsFactors = FALSE)
        x <- x[, intersect(.VASTDB_COLS, colnames(x))]
    } else {
        x <- data.table::fread(path, select = .VASTDB_COLS)
    }
    as.data.frame(x)
}
