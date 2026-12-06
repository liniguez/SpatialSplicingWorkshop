test_that("readLiteraCQC parses the LiteraC QC tables", {
    d <- file.path(tempdir(), "QC")
    dir.create(file.path(d, "summaries"), recursive = TRUE, showWarnings = FALSE)
    dir.create(file.path(d, "genebody_cov_plot"), showWarnings = FALSE)
    dir.create(file.path(d, "read_distribution"), showWarnings = FALSE)
    writeLines(c("RawReads\t1000", "ReadswithBarcodes\t800", "MappedReads\t700"),
               file.path(d, "summaries", "S1.number_summary.txt"))
    writeLines(c(paste(c("Percentile", 1:3), collapse = "\t"),
                 paste(c("S1", 10, 20, 30), collapse = "\t")),
               file.path(d, "genebody_cov_plot", "S1.geneBodyCoverage.txt"))
    writeLines(c("Total Reads                   100",
                 "Total Tags                    120",
                 "Total Assigned Tags           110",
                 "=====================================================================",
                 "Group               Total_bases         Tag_count           Tags/Kb",
                 "CDS_Exons           1000                50                  50.00",
                 "Introns             5000                10                  2.00",
                 "====================================================================="),
               file.path(d, "read_distribution", "S1.read_distribution.txt"))
    qc <- readLiteraCQC(d, "S1")
    expect_equal(qc$funnel$Reads, c(1000, 800, 700))
    expect_equal(as.character(qc$funnel$Step[1]), "RawReads")
    expect_equal(qc$genebody$Coverage, c(10, 20, 30))
    expect_equal(qc$read_distribution$Group, c("CDS_Exons", "Introns"))
    expect_null(qc$saturation)
})
