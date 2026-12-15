toy_sce <- function() {
    m <- function(v) matrix(v, nrow = 2, dimnames = list(c("e1", "e2"), paste0("s", 1:4)))
    SummarizedExperiment::SummarizedExperiment(assays = list(
        excl          = m(c(5, 0,  6, 1,  0, 9,  0, 0)),
        incl_acceptor = m(c(10, 4, 0, 8, 12, 2, 0, 0)),
        incl_donor    = m(c(9, 5,  1, 7, 11, 1, 0, 0)),
        incl_both     = m(c(8, 4,  0, 6, 10, 1, 0, 0))))
}

test_that("coverageScore follows the thresholds", {
    s <- coverageScore(total_reads = c(150, 40, 30, 20, 25, 12, 3),
                       excl        = c(30, 20, 15, 10, 0, 0, 1),
                       incl_upstream   = c(0, 0, 0, 0, 25, 6, 1),
                       incl_downstream = c(0, 0, 0, 0, 0, 6, 1))
    expect_equal(s, c("SOK", "OK", "LOW", "VLOW", "UNBL", "SUFF", "N"))
})

test_that("calcPSI counts each read once", {
    res <- calcPSI(toy_sce(), group = c("A", "A", "B", NA),
                         keep_uncovered = TRUE)
    a1 <- res[res$ID == "e1" & res$group == "A", ]
    ## inclusion = (10 + 0) + (9 + 1) - (8 + 0) = 12; exclusion = 11
    expect_equal(a1$inclusion, 12)
    expect_equal(a1$excl, 11)
    expect_equal(a1$PSI, 12 / 23)
    expect_equal(a1$BC_excl, 2)
    expect_equal(a1$BC_incl, 2)
    expect_setequal(levels(res$group), c("A", "B"))
    ## Group B, e2: 2 + 1 - 1 = 2 inclusion, 9 exclusion
    b2 <- res[res$ID == "e2" & res$group == "B", ]
    expect_equal(b2$PSI, 2 / 11)
    expect_equal(b2$Class, "AS")
})

test_that("calcPSI drops poorly covered exons by default", {
    res <- calcPSI(toy_sce(), group = c("A", "A", "B", "B"))
    expect_true(all(res$SCORE != "N"))
})

test_that("calcPSI gives one PSI per spot by default", {
    sce <- toy_sce()
    res <- calcPSI(sce, keep_uncovered = TRUE)
    expect_setequal(levels(res$group), colnames(sce))
    ## Spot s4 has no reads: no rows for it.
    expect_false("s4" %in% res$group)
    for (s in c("s1", "s2", "s3")) {
        p <- perSpotPSI(sce, "e1")
        r <- res[res$ID == "e1" & res$group == s, ]
        expect_equal(r$PSI, p$PSI[p$spot == s])
    }
})

test_that("calcPSI works on sparse assays", {
    sce <- toy_sce()
    sp <- sce
    for (a in SummarizedExperiment::assayNames(sp)) {
        SummarizedExperiment::assay(sp, a) <- methods::as(
            SummarizedExperiment::assay(sp, a), "CsparseMatrix")
    }
    g <- c("A", "A", "B", "B")
    expect_equal(calcPSI(sp, g, keep_uncovered = TRUE),
                 calcPSI(sce, g, keep_uncovered = TRUE))
})

test_that("perSpotPSI gives NA without reads", {
    p <- perSpotPSI(toy_sce(), "e1")
    expect_equal(p$PSI[1], (10 + 9 - 8) / (10 + 9 - 8 + 5))
    expect_true(is.na(p$PSI[4]))
})

test_that("getGroupSpecificEvents finds the layer-specific exon only", {
    psi <- data.frame(
        event = rep(c("ex1", "ex2", "ex3"), each = 4),
        layer = factor(rep(c("GCL", "MCL", "EPL", "GL"), 3),
                       levels = c("GCL", "MCL", "EPL", "GL")),
        PSI = c(0.9, 0.2, 0.25, 0.3,     # ex1: up in GCL
                0.5, 0.55, 0.45, 0.5,    # ex2: flat
                0.8, 0.1, 0.7, 0.75),    # ex3: down in MCL
        TOTREADS = 100)
    res <- getGroupSpecificEvents(psi, group_col = "layer", sample_col = "layer",
                                  event_col = "event", min_replicates = 1)
    expect_setequal(paste(res$event, res$EnrichedGrp), c("ex1 GCL", "ex3 MCL"))
    ex1 <- res[res$event == "ex1", ]
    expect_equal(ex1$dPSI, 0.9 - mean(c(0.2, 0.25, 0.3)))
    expect_equal(ex1$RangeGap, 0.9 - 0.3)
    expect_equal(ex1$N.Reps_Other, 3)
    expect_equal(levels(res$EnrichedGrp), levels(psi$layer))
})

test_that("getGroupSpecificEvents returns an empty table when nothing passes", {
    psi <- data.frame(event = rep("ex", 3), g = c("a", "b", "c"),
                      PSI = c(0.5, 0.5, 0.5), TOTREADS = 10)
    res <- getGroupSpecificEvents(psi, "g", event_col = "event",
                                  min_replicates = 1)
    expect_equal(nrow(res), 0)
    expect_true("event" %in% names(res))
})

test_that("getGroupSpecificEvents handles replicates and ties", {
    ## Two samples per group; MCL ties with GL on its minimum.
    psi <- data.frame(
        event = "ex",
        layer = rep(c("GCL", "MCL", "GL"), each = 2),
        sample = c("g1", "g2", "m1", "m2", "l1", "l2"),
        PSI = c(0.9, 0.95, 0.1, 0.2, 0.1, 0.15),
        TOTREADS = 50)
    res <- getGroupSpecificEvents(psi, group_col = "layer", sample_col = "sample",
                                  event_col = "event", min_replicates = 2)
    expect_equal(as.character(res$EnrichedGrp), "GCL")
    expect_equal(res$Mean.PSI, 0.925)
    expect_equal(res$Mean.PSI_Other, mean(c(0.1, 0.2, 0.1, 0.15)))
    expect_equal(res$RangeGap, 0.9 - 0.2)
    expect_equal(res$N.Reps, 2)
    expect_equal(res$N.Reps_Other, 4)
    expect_equal(res$TotReads_Other, 200)
})

test_that("getGroupSpecificEvents(all_events = TRUE) keeps every tested event", {
    psi <- data.frame(
        event = rep(c("ex1", "ex2"), each = 4),
        layer = rep(c("GCL", "MCL", "EPL", "GL"), 2),
        PSI = c(0.9, 0.2, 0.25, 0.3, 0.5, 0.55, 0.45, 0.5),
        TOTREADS = 100)
    spec <- getGroupSpecificEvents(psi, "layer", event_col = "event",
                                   min_replicates = 1)
    all <- getGroupSpecificEvents(psi, "layer", event_col = "event",
                                  min_replicates = 1, all_events = TRUE)
    expect_equal(nrow(all), 8)
    expect_type(all$Specific, "logical")
    expect_equal(all[all$Specific, names(spec)], spec)
})

test_that("getGroupSpecificEvents drops always constitutive or cryptic events", {
    psi <- data.frame(
        event = rep(c("cons", "cryp", "as"), each = 4),
        layer = rep(c("GCL", "MCL", "EPL", "GL"), 3),
        PSI = c(0.95, 0.99, 0.92, 1, 0, 0.05, 0.02, 0.08, 0.9, 0.2, 0.25, 0.3),
        TOTREADS = 100)
    all <- getGroupSpecificEvents(psi, "layer", event_col = "event",
                                  min_replicates = 1, all_events = TRUE)
    expect_equal(unique(all$event), "as")
    kept <- getGroupSpecificEvents(psi, "layer", event_col = "event",
                                   min_replicates = 1, all_events = TRUE,
                                   cons_psi = NULL, cryp_psi = NULL)
    expect_setequal(unique(kept$event), c("cons", "cryp", "as"))
})

test_that("matchVastDB matches exons by coordinates, with alternative ends", {
    ## Columns as in EVENT_INFO-mm10.tab.gz
    vast <- data.frame(
        GENE = c("Grin1", "Gnas", "Foo"),
        EVENT = c("MmuEX0000001", "MmuEX0000002", "MmuINT0000001"),
        COORD_o = c("chr2:25294438-25294548", "chr2:174328023-174328131", "chr1:1-2"),
        LE_o = c(111L, 24L, 1L),
        FULL_CO = c("chr2:25290100,25294438-25294548,25300000",
                    "chr2:174320000,174328023+174328108-174328131,174330000",
                    "chr1:1,1-2,3"))
    ## As rowData(sce_as): factors, an empty EVENT column, "+" ends
    exons <- data.frame(
        CHROM = factor(c("chr2", "chr2", "chr3")),
        STARTS = factor(c("25294438", "174328100+174328108", "100000000")),
        ENDS = factor(c("25294548", "174328131", "100000100")),
        EVENT = factor(NA),
        row.names = c("Grin1:a", "Gnas:b", "X:c"))
    res <- matchVastDB(exons, vast)
    expect_equal(res$ID, c("Grin1:a", "Gnas:b", "X:c"))
    expect_equal(res$EVENT, c("MmuEX0000001", "MmuEX0000002", NA))
    expect_equal(res$LE_o, c(111L, 24L, NA))
    expect_equal(sum(colnames(res) == "EVENT"), 1L)
})
