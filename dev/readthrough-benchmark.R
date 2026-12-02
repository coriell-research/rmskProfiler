# Accuracy benchmark for the experimental estimateReadThrough()
#
# Simulates count-level data with known read-through and autonomous components
# for TE loci inside and downstream of host genes, runs estimateReadThrough()
# and reports how well it recovers the truth. This is not part of the package or
# its tests.
#
# Each simulated dataset has n_genes hosts on one chromosome, each with on
# average 8 TE loci inside it (half sense, half antisense) and 2 within 10 kb
# downstream of its 3' end. Host TPMs vary lognormally across samples (sd
# host_bio_sd on the log scale) and 10% of hosts are 3-fold up in "trt".
# Read-through counts of a TE are
#
#   rho * efflen * capture * decay(distance) * synthesis_host * rt_j * depth_j
#
# where capture is a per-TE gamma efficiency (CV 0.5) and rt_j a per-sample
# read-through factor. By default synthesis = host TPM. Misspecification arms
# decouple them:
# - decay_sd: synthesis = TPM x lognormal(0, decay_sd) per host and sample,
#   i.e. mRNA stability varies (exon-intron split analysis)
# - host_scale: host counts are drawn from a negative binomial with mean scaled
#   by host_scale, so low values make host TPM a noisy estimate
# - rt_drives = "fixed": read-through does not follow host expression at all
# - dog_fold: downstream read-through is dog_fold higher in "trt"
# A fraction p_auto of TE loci (anywhere, so including intronic TEs, i.e. mixed
# TEs) also have autonomous expression, constant across samples or only in trt
# (auto_mode). A fraction p_no_rt of TE loci have no read-through but have
# autonomous expression. Antisense TEs get read-through only when the library is
# unstranded.
#
# Metrics (over TEs fitted by estimateReadThrough()):
# - t1_auto: P(pvalue_autonomous < 0.05) for TEs without autonomous expression
# - pow_auto, fdr_auto: power and FDR of padj_autonomous < 0.05
# - t1_rt: P(pvalue_readthrough < 0.05) for TEs without read-through
# - mostly_rt_n, mostly_rt_bad: number of TEs passing the documented filter
#   padj_readthrough < 0.05 & rt_fraction > 0.8, and the fraction of them whose
#   true read-through fraction is below 0.5
# - rtf_mae: mean absolute error of rt_fraction
# - rt_captured: share of all simulated read-through counts on fitted TEs
# - Baselines for the "mostly read-through" call, as the fraction of calls whose
#   true read-through fraction is < 0.5:
#   - cor_bad: Spearman correlation of TE counts with host TPM > 0.8
#   - base_bad: calling every fitted TE read-through. All simulated hosts are
#     expressed, so this is also a TExpress-style "gene-dependent" rule
#
# Run from the package root with:
#   Rscript dev/readthrough-benchmark.R [n_seeds]
#
# Results of runBenchmark(3) (mean over 3 seeds) with the version of
# estimateReadThrough() this script was last updated with:
#
#        scenario    design  n_fit t1_auto pow_auto fdr_auto  t1_rt mostly_rt_n mostly_rt_bad rtf_mae rt_captured cor_bad base_bad
#  exact_host_6v6 intercept 1410.0  0.0649    0.773   0.0645 0.0630       855.0      0.002270   0.113     0.87500 0.00726    0.205
#  exact_host_6v6     group 1290.0  0.0770    0.738   0.0813 0.0549       733.0      0.003180   0.145     0.81100 0.00754    0.207
#     default_3v3 intercept 1170.0  0.1010    0.650   0.1430 0.0555       573.0      0.004170   0.177     0.76100 0.05630    0.211
#     default_3v3     group 1040.0  0.1280    0.571   0.1810 0.0476       373.0      0.007120   0.239     0.70400 0.05610    0.211
#     default_6v6 intercept 1480.0  0.1360    0.807   0.1610 0.0538       774.0      0.002520   0.155     0.91200 0.02330    0.204
#     default_6v6     group 1380.0  0.1590    0.780   0.1900 0.0369       631.0      0.003780   0.195     0.86200 0.02040    0.203
#   default_12v12 intercept 1530.0  0.1700    0.905   0.1830 0.0616       888.0      0.000334   0.115     0.96000 0.00000    0.206
#   default_12v12     group 1520.0  0.1830    0.904   0.2020 0.0762       823.0      0.000790   0.137     0.94700 0.00000    0.207
#    low_host_var intercept  258.0  0.1190    0.921   0.1180 0.0152       143.0      0.000000   0.118     0.23200 0.00000    0.281
#    low_host_var     group   63.7  0.3780    0.936   0.1520 0.0476         0.0           NaN   0.269     0.00853 0.00000    0.694
#  het_dispersion intercept 1440.0  0.1380    0.774   0.1550 0.0690       729.0      0.006260   0.162     0.90900 0.00000    0.208
#  het_dispersion     group 1330.0  0.1620    0.768   0.1890 0.0499       572.0      0.004840   0.208     0.84600 0.00000    0.210
#        trt_auto intercept 1440.0  0.1260    0.431   0.1500 0.1390       762.0      0.050200   0.183     0.88500 0.08130    0.206
#        trt_auto     group 1370.0  0.1720    0.934   0.1870 0.0000       605.0      0.000000   0.180     0.85600 0.06350    0.205
#  trt_auto_25pct intercept 1630.0  0.1240    0.194   0.2080 0.2520       721.0      0.179000   0.268     0.90800 0.03950    0.353
#  trt_auto_25pct     group 1580.0  0.1940    0.923   0.1400 0.0000       497.0      0.000712   0.160     0.88100 0.03160    0.353
#       decay_0.3 intercept 1490.0  0.0998    0.811   0.1070 0.0414       797.0      0.001590   0.140     0.91800 0.00000    0.209
#       decay_0.3     group 1450.0  0.1310    0.793   0.1360 0.0295       692.0      0.001340   0.177     0.89900 0.00000    0.212
#      noisy_host intercept 1510.0  0.5280    0.924   0.6000 0.0359       335.0      0.000903   0.338     0.91300 0.00000    0.204
#      noisy_host     group 1490.0  0.5620    0.913   0.6200 0.0333       243.0      0.001410   0.383     0.88300 0.00000    0.206
#     rt_not_host intercept 1450.0  0.7610    0.948   0.6830 0.0552        51.3      0.000000   0.519     0.91600 0.41700    0.218
#     rt_not_host     group 1350.0  0.7480    0.938   0.6860 0.0444        29.7      0.000000   0.540     0.86800 0.41700    0.214
#     dog_induced intercept 1510.0  0.1290    0.827   0.1350 0.0587       802.0      0.001540   0.145     0.87600 0.01430    0.204
#     dog_induced     group 1390.0  0.1700    0.809   0.1890 0.0536       624.0      0.002100   0.197     0.82200 0.01610    0.202
#        stranded intercept  811.0  0.1520    0.816   0.1600 0.0703       392.0      0.006820   0.163     0.90700 0.00833    0.220
#        stranded     group  767.0  0.1850    0.809   0.2160 0.0693       332.0      0.004980   0.203     0.79300 0.00855    0.223
#
# Summary: the "mostly read-through" filter is reliable (mostly_rt_bad <= 0.007)
# except with an intercept-only design when autonomous expression changes with
# treatment (trt_auto, trt_auto_25pct). pvalue_autonomous is close to nominal
# only when host TPM measures host transcription exactly (exact_host); noise in
# host TPM (default, noisy_host), changes in mRNA stability (decay_0.3), and
# read-through that does not follow the host (rt_not_host) inflate it.

suppressPackageStartupMessages({
    devtools::load_all(".", quiet = TRUE)
    library(GenomicRanges)
    library(SummarizedExperiment)
})


simReadThrough <- function(
    n_genes = 300,
    n_samp = 6,
    seed = 1,
    p_auto = 0.1,
    auto_mode = c("constant", "trt"),
    rt_drives = c("host", "fixed"),
    host_bio_sd = 0.3,
    rt_factor = c(0.5, 1.5),
    disp = 0.05,
    disp_sd = 0,
    decay_sd = 0,
    host_scale = 1,
    dog_fold = 1,
    stranded = FALSE,
    host_disp = 0.02,
    p_no_rt = 0.05,
    rho = 2e-4
) {
    auto_mode <- match.arg(auto_mode)
    rt_drives <- match.arg(rt_drives)
    set.seed(seed)
    trt <- rep(c(FALSE, TRUE), each = n_samp / 2)
    glen <- round(stats::runif(n_genes, 2e4, 1e5))
    gstart <- cumsum(c(1, utils::head(glen, -1) + 4e4))
    gstr <- sample(c("+", "-"), n_genes, TRUE)

    # Host expression (mature mRNA) and synthesis
    base <- stats::rlnorm(n_genes, 3, 1.5)
    de <- sample(n_genes, round(0.1 * n_genes))
    tpm_g <- base *
        matrix(stats::rlnorm(n_genes * n_samp, 0, host_bio_sd), n_genes)
    tpm_g[de, trt] <- tpm_g[de, trt] * 3
    synth <- tpm_g *
        matrix(stats::rlnorm(n_genes * n_samp, 0, decay_sd), n_genes)
    depth <- stats::runif(n_samp, 0.8, 1.2)
    rf <- stats::runif(n_samp, rt_factor[1], rt_factor[2])

    # TE loci
    te <- list()
    k <- 0
    for (g in seq_len(n_genes)) {
        ni <- stats::rpois(1, 8)
        nd <- stats::rpois(1, 2)
        if (ni) {
            w <- round(stats::runif(ni, 400, 3000))
            s <- gstart[g] + round(stats::runif(ni, 0, glen[g] - w - 1))
            st <- ifelse(
                stats::runif(ni) < 0.5,
                gstr[g],
                setdiff(c("+", "-"), gstr[g])
            )
            te[[k <- k + 1]] <- data.frame(
                start = s,
                width = w,
                strand = st,
                host = g,
                pos = ifelse(st == gstr[g], "intron", "antisense"),
                dist = 0
            )
        }
        if (nd) {
            w <- round(stats::runif(nd, 400, 2000))
            d <- round(stats::runif(nd, 0, 1e4 - w))
            s <- if (gstr[g] == "+") gstart[g] + glen[g] + d else
                gstart[g] - d - w
            te[[k <- k + 1]] <- data.frame(
                start = s,
                width = w,
                strand = gstr[g],
                host = g,
                pos = "downstream",
                dist = d
            )
        }
    }
    te <- do.call(rbind, te)
    n_te <- nrow(te)
    efflen <- te$width - 249
    capture <- stats::rgamma(n_te, 4, 4)
    decay <- ifelse(te$pos == "downstream", exp(-te$dist / 4000), 1)
    host_term <- if (rt_drives == "host") {
        synth[te$host, , drop = FALSE]
    } else {
        matrix(base[te$host], n_te, n_samp)
    }
    mu_rt <- rho *
        efflen *
        capture *
        decay *
        host_term *
        matrix(rf * depth, n_te, n_samp, byrow = TRUE)
    mu_rt[te$pos == "downstream", trt] <- mu_rt[te$pos == "downstream", trt] *
        dog_fold
    if (stranded) {
        mu_rt[te$pos == "antisense", ] <- 0
    }

    # TEs without read-through (e.g. not captured by host transcripts), all with
    # autonomous expression so that some are fitted, to measure the type I
    # error of the read-through test
    no_rt <- stats::runif(n_te) < p_no_rt
    mu_rt[no_rt, ] <- 0
    is_auto <- stats::runif(n_te) < p_auto | no_rt
    A <- exp(stats::runif(n_te, log(2), log(200))) * is_auto
    shape <- if (auto_mode == "constant") rep(1, n_samp) else as.numeric(trt) * 2
    mu_auto <- outer(A, shape * depth)
    mu <- mu_rt + mu_auto
    te_disp <- disp * stats::rlnorm(n_te, 0, disp_sd)
    y <- matrix(stats::rnbinom(length(mu), mu = mu, size = 1 / te_disp), n_te)

    # Host counts, from which host TPMs are computed as by Salmon
    g_mu <- tpm_g * glen / 1e4 * host_scale *
        matrix(depth, n_genes, n_samp, byrow = TRUE)
    g_counts <- matrix(
        stats::rnbinom(length(g_mu), mu = g_mu, size = 1 / host_disp),
        n_genes
    ) +
        1
    orig <- rbind(g_counts, y)
    len <- c(rep(2000, n_genes), efflen)
    len_mat <- matrix(len, length(len), n_samp)
    tpm <- sweep(orig / len, 2, colSums(orig / len), "/") * 1e6

    ids <- c(paste0("G", seq_len(n_genes)), sprintf("te%05d", seq_len(n_te)))
    g <- seq_len(n_genes)
    rngs <- c(
        split(
            GRanges("chr1", IRanges(gstart, width = glen), strand = gstr),
            g
        ),
        split(
            GRanges(
                "chr1",
                IRanges(te$start, width = te$width),
                strand = te$strand
            ),
            seq_len(n_te)
        )
    )
    names(rngs) <- ids
    rd <- DataFrame(
        transcript_id = c(ids[g], rep(NA, n_te)),
        gene_id = c(ids[g], rep(NA, n_te)),
        gene_name = c(ids[g], rep(NA, n_te)),
        Hash = c(rep(NA, n_genes), ids[-g]),
        N_Loci = c(rep(NA, n_genes), rep(1L, n_te)),
        hasExonic = c(rep(NA, n_genes), rep(FALSE, n_te)),
        hasUnstrandedExonic = c(rep(NA, n_genes), rep(FALSE, n_te)),
        Subfamily = "x",
        Family = "x",
        Class = "x",
        row.names = ids
    )
    rd$Ranges <- GRangesList(rngs)[ids]
    samples <- paste0(ifelse(trt, "trt", "ctrl"), "_", seq_len(n_samp))
    dimnames(orig) <- dimnames(tpm) <- dimnames(len_mat) <- list(ids, samples)
    se <- SummarizedExperiment(
        list(counts = orig, orig = orig, tpms = tpm, length = len_mat),
        rowData = rd
    )

    list(
        se = se[rowSums(orig) > 0, ],
        trt = trt,
        stranded = stranded,
        rt_factor = rf,
        depth = depth,
        mu_rt = mu_rt,
        truth = data.frame(
            Hash = ids[-g],
            te,
            is_auto = is_auto,
            has_rt = rowSums(mu_rt) > 0,
            rt_total = rowSums(mu_rt),
            rt_frac = rowSums(mu_rt) / rowSums(mu)
        ),
        host_tpm = stats::setNames(
            split(tpm[g, ], row(tpm[g, ])),
            ids[g]
        )
    )
}

evalReadThrough <- function(sim, group = FALSE, ...) {
    fn_args <- list(sim$se, group = if (group) factor(sim$trt) else NULL, ...)
    if ("stranded" %in% names(formals(estimateReadThrough))) {
        fn_args$stranded <- sim$stranded
    }
    rt <- suppressWarnings(suppressMessages(do.call(
        estimateReadThrough,
        fn_args
    )))
    m <- merge(rt, sim$truth, by = "Hash", suffixes = c("", ".true"))
    f <- !is.na(m$pvalue_autonomous)
    aut <- m$is_auto[f]
    sig <- m$padj_autonomous[f] < 0.05
    mostly <- m$padj_readthrough[f] < 0.05 & m$rt_fraction[f] > 0.8
    no_rt <- !m$has_rt[f]

    # Baselines on the same fitted TEs
    obs <- SummarizedExperiment::assay(sim$se, "counts")[m$Hash[f], ]
    host <- t(vapply(
        m$host_id[f],
        function(h) sim$host_tpm[[h]],
        numeric(ncol(obs))
    ))
    r <- .rowCor(obs, host, method = "spearman")
    cor_call <- !is.na(r) & r > 0.8
    bad <- m$rt_frac[f] < 0.5

    frac_bad <- function(call) if (sum(call)) mean(bad[call]) else NA
    c(
        n_fit = sum(f),
        t1_auto = mean(m$pvalue_autonomous[f][!aut] < 0.05),
        pow_auto = mean(sig[aut]),
        fdr_auto = if (sum(sig)) mean(!aut[sig]) else NA,
        t1_rt = if (sum(no_rt)) mean(m$pvalue_readthrough[f][no_rt] < 0.05) else
            NA,
        mostly_rt_n = sum(mostly),
        mostly_rt_bad = frac_bad(mostly),
        rtf_mae = mean(abs(m$rt_fraction[f] - m$rt_frac[f])),
        rt_captured = sum(m$rt_total[f]) / sum(sim$truth$rt_total),
        cor_bad = frac_bad(cor_call),
        base_bad = mean(bad)
    )
}

runBenchmark <- function(n_seeds = 3L) {
    scenarios <- list(
        exact_host_6v6 = list(n_samp = 12, host_disp = 1e-4),
        default_3v3 = list(n_samp = 6),
        default_6v6 = list(n_samp = 12),
        default_12v12 = list(n_samp = 24),
        low_host_var = list(n_samp = 12, host_bio_sd = 0.1, rt_factor = c(1, 1)),
        het_dispersion = list(n_samp = 12, disp = 0.05, disp_sd = 1),
        trt_auto = list(n_samp = 12, auto_mode = "trt"),
        trt_auto_25pct = list(n_samp = 12, auto_mode = "trt", p_auto = 0.25),
        decay_0.3 = list(n_samp = 12, decay_sd = 0.3),
        noisy_host = list(n_samp = 12, host_scale = 0.02),
        rt_not_host = list(n_samp = 12, rt_drives = "fixed"),
        dog_induced = list(n_samp = 12, dog_fold = 3),
        stranded = list(n_samp = 12, stranded = TRUE)
    )

    results <- list()
    for (nm in names(scenarios)) {
        for (grp in c(FALSE, TRUE)) {
            out <- t(vapply(
                seq_len(n_seeds),
                function(s) {
                    sim <- do.call(simReadThrough, c(scenarios[[nm]], seed = s))
                    tryCatch(
                        evalReadThrough(sim, group = grp),
                        error = function(e) {
                            message(nm, " seed ", s, ": ", conditionMessage(e))
                            rep(NA_real_, 11)
                        }
                    )
                },
                numeric(11)
            ))
            colnames(out) <- c(
                "n_fit",
                "t1_auto",
                "pow_auto",
                "fdr_auto",
                "t1_rt",
                "mostly_rt_n",
                "mostly_rt_bad",
                "rtf_mae",
                "rt_captured",
                "cor_bad",
                "base_bad"
            )
            results[[length(results) + 1L]] <- data.frame(
                scenario = nm,
                design = if (grp) "group" else "intercept",
                t(colMeans(out, na.rm = TRUE))
            )
            message("done: ", nm, if (grp) " (group)" else "")
        }
    }
    results <- do.call(rbind, results)
    num <- vapply(results, is.numeric, logical(1))
    results[num] <- lapply(results[num], signif, digits = 3)
    options(width = 200)
    print(results, row.names = FALSE)
    invisible(results)
}

if (sys.nframe() == 0L) {
    args <- commandArgs(trailingOnly = TRUE)
    runBenchmark(if (length(args)) as.integer(args[1]) else 3L)
}
