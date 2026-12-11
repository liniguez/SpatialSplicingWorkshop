## Randomized SVD (Halko, Martinsson and Tropp, 2011): the k largest singular
## values and vectors of A, with q power iterations.
.rsvd <- function(A, k, q = 2, p = 10) {
    l <- min(k + p, min(dim(A)))
    Q <- qr.Q(qr(A %*% matrix(stats::rnorm(ncol(A) * l), ncol(A), l)))
    for (i in seq_len(q)) {
        Q <- qr.Q(qr(crossprod(A, Q)))
        Q <- qr.Q(qr(A %*% Q))
    }
    s <- svd(crossprod(Q, A), nu = k, nv = k)
    list(d = s$d[seq_len(k)], u = Q %*% s$u, v = s$v)
}

## Evaluate expr with a seed, then restore the random state of the session.
.withSeed <- function(seed, expr) {
    old <- if (exists(".Random.seed", envir = globalenv())) {
        get(".Random.seed", envir = globalenv())
    }
    on.exit(if (is.null(old)) {
        rm(".Random.seed", envir = globalenv())
    } else {
        assign(".Random.seed", old, envir = globalenv())
    })
    set.seed(seed)
    expr
}

#' Impute gene expression with ALRA
#'
#' A Visium spot captures only some of the transcripts of each gene, so a gene
#' that is expressed is often counted as zero (a *dropout*), above all for
#' lowly expressed genes such as splicing regulators. ALRA (Adaptively
#' thresholded Low-Rank Approximation, Linderman *et al.*, 2022) fills in those
#' zeros while keeping the true ones:
#'
#' 1. It computes a low-rank approximation of the normalised expression
#'    (spots x genes), with the rank `k` chosen from the gaps between the
#'    singular values: the last gap that is larger than `thresh` standard
#'    deviations of the gaps among the noise singular values (from
#'    `noise_start` to `K`).
#' 2. The approximation spreads small values, positive and negative, over the
#'    true zeros. For each gene, the most negative values (quantile
#'    `quantile_prob`) tell how large that noise is: every value below its
#'    magnitude is set to zero.
#' 3. The values left are rescaled to the mean and standard deviation of the
#'    non-zero values of the gene before imputation, and the values that were
#'    observed but set to zero are put back.
#'
#' This is a reimplementation of the algorithm of the authors' R code
#' (<https://github.com/KlugerLab/ALRA>), with a randomized SVD written in base
#' R. If you use it, cite the original work.
#'
#' @param x Normalised, log-transformed expression (for example
#'   `logcounts(spe)`): genes in rows, spots in columns. Dense or sparse.
#' @param k Rank of the approximation. `NULL` chooses it from the data.
#' @param K Number of singular values computed to choose `k`.
#' @param thresh Number of standard deviations a gap must exceed to be kept.
#' @param noise_start First singular value taken as noise when choosing `k`.
#' @param q Power iterations of the randomized SVD.
#' @param quantile_prob Quantile of each gene that sets its threshold.
#' @param seed Random seed of the randomized SVD.
#'
#' @return A dense matrix like `x` with the imputed expression, and the rank
#'   used as attribute `"k"`.
#' @references Linderman GC, Zhao J, Roulis M, *et al.* (2022). Zero-preserving
#'   imputation of single-cell RNA-seq data. *Nature Communications* 13: 192.
#'   \doi{10.1038/s41467-021-27729-z}
#' @export
#' @examples
#' set.seed(1)
#' ## 200 spots of two kinds, 300 genes; then drop most of the counts.
#' kind <- rep(1:2, each = 100)
#' profile <- matrix(stats::rexp(300 * 2), 300, 2)
#' true <- profile[, kind]
#' x <- log1p(matrix(stats::rpois(length(true), true * 0.5), 300, 200))
#' imputed <- runALRA(x, k = 2)
#' mean(x == 0)
#' mean(imputed == 0)
runALRA <- function(x, k = NULL, K = 100, thresh = 6, noise_start = 80,
                    q = 10, quantile_prob = 0.001, seed = 1) {
    A <- t(as.matrix(x))                 # spots x genes, as in the original
    if (is.null(k)) {
        K <- min(K, min(dim(A)) - 1)
        if (noise_start > K - 5) stop("'noise_start' must be below K - 5.")
        d <- .withSeed(seed, .rsvd(A, K, q = 2))$d
        diffs <- d[-length(d)] - d[-1]
        noise <- diffs[(noise_start - 1):length(diffs)]
        n_sds <- (diffs - mean(noise)) / stats::sd(noise)
        k <- max(which(n_sds > thresh))
    }

    s <- .withSeed(seed, .rsvd(A, k, q = q))
    A_k <- s$u %*% (s$d * t(s$v))

    ## Set to zero what is below the noise level of each gene.
    mins <- abs(apply(A_k, 2, stats::quantile, probs = quantile_prob))
    A_k[A_k <= rep(mins, each = nrow(A_k))] <- 0

    ## Rescale the non-zero values to those of the original data.
    nz_sd <- function(m) apply(m, 2, function(v) stats::sd(v[v != 0]))
    nz_mean <- function(m) colSums(m) / colSums(m != 0)
    sigma_1 <- nz_sd(A_k)
    sigma_2 <- nz_sd(A)
    mu_1 <- nz_mean(A_k)
    mu_2 <- nz_mean(A)
    toscale <- !is.na(sigma_1) & !is.na(sigma_2) & sigma_1 != 0
    zero <- A_k == 0
    A_k[, toscale] <- sweep(A_k[, toscale, drop = FALSE], 2,
                            sigma_2[toscale] / sigma_1[toscale], "*")
    A_k[, toscale] <- sweep(A_k[, toscale, drop = FALSE], 2,
                            mu_2[toscale] - mu_1[toscale] * sigma_2[toscale] /
                                sigma_1[toscale], "+")
    A_k[zero] <- 0
    A_k[A_k < 0] <- 0

    ## Keep the values that were observed.
    lost <- A > 0 & A_k == 0
    A_k[lost] <- A[lost]

    out <- t(A_k)
    dimnames(out) <- dimnames(x)
    attr(out, "k") <- k
    out
}
