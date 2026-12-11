test_that("runALRA fills dropouts and keeps the shape", {
    set.seed(1)
    kind <- rep(1:2, each = 100)
    profile <- matrix(stats::rexp(300 * 2), 300, 2)
    x <- log1p(matrix(stats::rpois(300 * 200, profile[, kind] * 0.5), 300, 200,
                      dimnames = list(paste0("g", 1:300), paste0("s", 1:200))))
    imp <- runALRA(x, k = 2)
    expect_equal(dim(imp), dim(x))
    expect_equal(dimnames(imp), dimnames(x))
    expect_equal(attr(imp, "k"), 2)
    expect_true(all(imp >= 0))
    expect_lt(mean(imp == 0), mean(x == 0))
    ## Observed values are never set to zero.
    expect_true(all(imp[x > 0] > 0))
    ## The random state of the session is left as it was.
    set.seed(5); a <- stats::runif(1)
    set.seed(5); runALRA(x, k = 2); b <- stats::runif(1)
    expect_equal(a, b)
})

test_that("runALRA chooses k from the data", {
    set.seed(2)
    kind <- rep(1:3, each = 70)
    profile <- matrix(stats::rexp(400 * 3, 0.3), 400, 3)
    x <- log1p(matrix(stats::rpois(400 * 210, profile[, kind]), 400, 210))
    imp <- runALRA(x)
    expect_gte(attr(imp, "k"), 2)
    expect_lte(attr(imp, "k"), 10)
})
