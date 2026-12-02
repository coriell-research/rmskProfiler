test_that(".autonomousDesign() checks its arguments", {
    expect_identical(
        .autonomousDesign(NULL, NULL, 4L),
        matrix(1, 4, 1, dimnames = list(NULL, "(Intercept)"))
    )
    expect_identical(
        ncol(.autonomousDesign(NULL, c("a", "a", "b", "b", "b"), 5L)),
        2L
    )
    expect_error(
        .autonomousDesign(matrix(1, 4, 1), c("a", "b", "a", "b"), 4L),
        "Only one of design and group"
    )
    expect_error(
        .autonomousDesign(NULL, c("a", "b"), 4L),
        "one value for each sample"
    )
    expect_error(
        .autonomousDesign(matrix(1, 3, 1), NULL, 4L),
        "one row for each sample"
    )
    expect_error(
        .autonomousDesign(cbind(1, rep(1, 4)), NULL, 4L),
        "not of full rank"
    )
    expect_error(
        .autonomousDesign(NULL, c("a", "a", "b"), 3L),
        "At least 2 more samples"
    )
})

test_that(".unlistRanges() names ranges by their list element", {
    gr <- GenomicRanges::GRanges(c("chr1:1-10", "chr1:20-30", "chr2:5-8"))
    names(gr) <- c("a", "a", "b")
    grl <- S4Vectors::splitAsList(gr, names(gr))
    expect_identical(names(.unlistRanges(grl)), c("a", "a", "b"))
})

test_that(".fitReadThrough() returns empty results without TEs", {
    y <- matrix(0, 0, 6)
    fit <- .fitReadThrough(y, y, rep(1, 6), matrix(1, 6, 1))
    expect_length(fit$a, 0L)
    expect_length(fit$pvalue_autonomous, 0L)
    expect_identical(dim(fit$beta), c(0L, 1L))
})

test_that(".fitReadThrough() separates read-through from autonomous TEs", {
    set.seed(1)
    n_te <- 200
    n <- 12
    depth <- stats::runif(n, 0.8, 1.2)
    host <- matrix(stats::rlnorm(n_te * n, 0, 0.6), n_te) * 20
    is_rt <- rep(c(TRUE, FALSE), each = n_te / 2)
    mu <- host
    mu[!is_rt, ] <- 20 * matrix(depth, sum(!is_rt), n, byrow = TRUE)
    y <- matrix(stats::rnbinom(length(mu), mu = mu, size = 20), n_te)
    fit <- .fitReadThrough(y, host, depth, matrix(1, n, 1))

    expect_equal(stats::median(fit$a[is_rt]), 1, tolerance = 0.1)
    expect_gt(mean(fit$pvalue_readthrough[is_rt] < 0.05), 0.9)
    expect_gt(mean(fit$pvalue_autonomous[!is_rt] < 0.05), 0.9)
    expect_lt(mean(fit$pvalue_autonomous[is_rt] < 0.05), 0.15)
    expect_length(fit$te_dispersion, n_te)
    expect_true(all(fit$te_dispersion > 0))
})

test_that(".downstreamPairs() pairs either strand only when asked", {
    span <- GenomicRanges::GRanges("chr1:1001-2000:+")
    names(span) <- "g"
    te <- GenomicRanges::GRanges(c("chr1:2101-2200:+", "chr1:2101-2200:-"))
    stranded <- .downstreamPairs(te, span, 1000)
    expect_identical(stranded$locus, 1L)
    expect_identical(stranded$distance, 100L)
    unstranded <- .downstreamPairs(te, span, 1000, ignore.strand = TRUE)
    expect_identical(unstranded$locus, 1:2)
    expect_identical(unstranded$distance, c(100L, 100L))
})

test_that(".downstreamRates() leaves out each pair and handles empty bins", {
    counts <- matrix(c(10, 10, 0, 0, 50, 50), 3, 2, byrow = TRUE)
    exposure <- matrix(1, 3, 2)
    rate <- .downstreamRates(
        counts,
        exposure,
        distance = c(100, 200, 300),
        is_ref = rep(TRUE, 3),
        n_bins = 1,
        sample_rate = c(1, 1)
    )
    # Each pair's level comes from the other pairs, so the pair with the most
    # counts gets the lowest level
    expect_true(all(rate > 0))
    expect_lt(rate[3, 1], rate[2, 1])

    expect_warning(
        rate <- .downstreamRates(
            matrix(0, 2, 2),
            exposure[1:2, ],
            distance = c(100, 200),
            is_ref = c(FALSE, FALSE),
            n_bins = 5,
            sample_rate = c(1, 2),
            fallback_level = 3
        ),
        "No downstream reference"
    )
    expect_equal(rate, matrix(c(3, 3, 6, 6), 2))
})

test_that(".intronRates() falls back without intronic reference counts", {
    expect_warning(
        res <- .intronRates(
            matrix(0, 2, 2),
            matrix(1, 2, 2),
            c("a", "b"),
            c(1, 2),
            fallback_level = 0.5
        ),
        "No intronic reference"
    )
    expect_equal(res$rate, matrix(c(0.5, 0.5, 1, 1), 2))
    expect_identical(res$weight, c(0, 0))
})

test_that(".sampleRates() is robust and falls back with few loci", {
    set.seed(1)
    factors <- c(1, 2, 0.5, 1)
    exposure <- matrix(stats::runif(400, 10, 100), 100)
    counts <- exposure * matrix(factors, 100, 4, byrow = TRUE)
    # A minority of loci with autonomous expression in the last sample
    counts[1:20, 4] <- counts[1:20, 4] * 10
    est <- .sampleRates(counts, exposure)
    expect_equal(est / est[1], factors, tolerance = 0.05)

    expect_identical(.sampleRates(counts[1:5, ], exposure[1:5, ], 1:4), 1:4)
    expect_warning(.sampleRates(counts[1:5, ], exposure[1:5, ]), "pooled")
    expect_error(
        .sampleRates(matrix(0, 5, 4), exposure[1:5, ]),
        "Not enough reference"
    )
})

test_that(".depthFactors() ignores a minority of changed features", {
    set.seed(1)
    counts <- matrix(stats::rpois(400, 100), 100) *
        matrix(c(1, 2, 1, 2), 100, 4, byrow = TRUE)
    counts[1:10, 2] <- counts[1:10, 2] * 50
    f <- .depthFactors(counts)
    expect_equal(f / f[1], c(1, 2, 1, 2), tolerance = 0.05)
    expect_equal(exp(mean(log(f))), 1)
})
