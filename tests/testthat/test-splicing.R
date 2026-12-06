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

test_that("pseudobulkPSI counts each read once", {
    res <- pseudobulkPSI(toy_sce(), group = c("A", "A", "B", NA),
                         keep_uncovered = TRUE)
    a1 <- res[res$event == "e1" & res$group == "A", ]
    ## inclusion = (10 + 0) + (9 + 1) - (8 + 0) = 12; exclusion = 11
    expect_equal(a1$inclusion, 12)
    expect_equal(a1$excl, 11)
    expect_equal(a1$PSI, 12 / 23)
    expect_equal(a1$BC_excl, 2)
    expect_equal(a1$BC_incl, 2)
    expect_setequal(levels(res$group), c("A", "B"))
    ## Group B, e2: 2 + 1 - 1 = 2 inclusion, 9 exclusion
    b2 <- res[res$event == "e2" & res$group == "B", ]
    expect_equal(b2$PSI, 2 / 11)
    expect_equal(b2$Class, "AS")
})

test_that("pseudobulkPSI drops poorly covered exons by default", {
    res <- pseudobulkPSI(toy_sce(), group = c("A", "A", "B", "B"))
    expect_true(all(res$SCORE != "N"))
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
                                  event_col = "event", min_replicates = 1,
                                  verbose = FALSE)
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
                                  min_replicates = 1, verbose = FALSE)
    expect_equal(nrow(res), 0)
    expect_true("event" %in% names(res))
})
