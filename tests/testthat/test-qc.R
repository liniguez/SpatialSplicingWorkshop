test_that("the LiteraC QC readers parse their tables", {
    d <- withr::local_tempdir()
    f <- file.path(d, "S1.number_summary.txt")
    writeLines(c("RawReads\t1000", "ReadswithBarcodes\t800",
                 "Reads_BC_Singletons\t5", "MappedReads\t700"), f)
    funnel <- readReadFunnel(f)
    expect_equal(as.character(funnel$Step),
                 c("RawReads", "ReadswithBarcodes", "MappedReads"))
    expect_equal(funnel$Percent, c(100, 80, 70))

    f <- file.path(d, "S1.feature_stats.txt")
    writeLines(c("PF_BASES\tPCT_CODING_BASES\tPCT_UTR_BASES\tPCT_INTRONIC_BASES\tPCT_INTERGENIC_BASES",
                 "100\t0.4\t0.35\t0.2\t0.05"), f)
    expect_equal(readFeatureStats(f)$Fraction, c(0.4, 0.35, 0.2, 0.05))

    f <- file.path(d, "S1.cigar_stats.tsv")
    writeLines(c("read_id\tM\tI\tD\tN", "r1\t1\t0\t0\t0", "r2\t1\t0\t0\t2",
                 "r3\t1\t0\t0\t2"), f)
    expect_equal(readIntronsPerRead(f)$Reads, c(1, 2))

    f <- file.path(d, "S1.satperBC.tab")
    writeLines(c("Barcode\tCount_File1\tCount_File2\tSaturation",
                 "AAA\t100\t40\t0.6", "CCC\t0\t0\tN/A"), f)
    sat <- readSaturation(f)
    expect_equal(sat$Saturation, c(0.6, NA))
    expect_equal(sat$Molecules, c(40, 0))
})
