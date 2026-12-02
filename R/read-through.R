#' Estimate read-through transcription of TE loci (experimental)
#'
#' \strong{Experimental.} This function is not part of the rmskProfiler
#' workflow described in the vignette, has only been evaluated on simulated
#' data, and its interface and results may change.
#'
#' TE loci located within the intron of a transcript, or downstream of its
#' 3' end, may be quantified from reads derived from the unspliced (pre-mRNA)
#' or read-through transcript of the host rather than from autonomous TE
#' expression. This function estimates, for each TE, the number of reads
#' expected from host transcription alone and models the observed counts as a
#' mixture of host-driven and autonomous components.
#'
#' @details
#' \strong{Read this first.} No published method separates read-through from
#' autonomous TE expression from locus-level counts alone, and this function
#' has only been evaluated on simulated data (see
#' \code{dev/readthrough-benchmark.R} in the package sources). In those
#' simulations:
#' \itemize{
#'  \item{\code{padj_readthrough} together with \code{rt_fraction} (e.g.
#'  \code{padj_readthrough < 0.05 & rt_fraction > 0.8}) reliably flags TEs
#'  whose counts are mostly from read-through. This is the primary output.
#'  If autonomous expression may differ between conditions, supply
#'  \code{group} or \code{design}: with an intercept-only design, autonomous
#'  TEs induced by a treatment are often called read-through.}
#'  \item{\code{pvalue_autonomous}, \code{rt_fraction}, and \code{efficiency}
#'  are only reliable when host expression varies substantially across
#'  samples beyond what the design explains (\code{host_cv} of 0.3 or more,
#'  with at least 6 samples per group), and when host mature-mRNA TPM tracks
#'  the host's transcription. Changes in mRNA stability, induced
#'  transcription downstream of genes, or noisy host TPMs (lowly expressed
#'  hosts) make read-through look autonomous.}
#'  \item{A read-through component (\eqn{a > 0}) means the TE's counts follow
#'  the host across samples. TE-initiated transcripts that splice into the
#'  host, and autonomous TEs co-regulated with their host, look the same.}
#' }
#'
#' \strong{Pairing TE loci with hosts.} Hosts are the transcripts in \code{x}
#' or genes (the span of their transcripts in \code{x}), with locations taken
#' from the \code{Ranges} column of the rowData. TE sequences that overlap an
#' exon (\code{hasExonic}, or \code{hasUnstrandedExonic} when
#' \code{stranded = FALSE}) are excluded, since their counts are confounded
#' with mature mRNA. A remaining TE locus is \emph{intronic} to a host if it
#' lies entirely within the host's span, and \emph{downstream} of a host if it
#' lies entirely within \code{downstream} bp of the host's 3' end. With a
#' stranded library (\code{stranded = TRUE}) the TE must be on the host's
#' strand. With an unstranded library reads from the host are counted for TEs
#' on either strand, so TE loci are paired with hosts on either strand.
#' Transcripts removed by \code{importQuants(remove_zeros = TRUE)} had no
#' counts and so cannot contribute read-through.
#'
#' \strong{Read-through rate.} Pre-mRNA reads outside of TE loci are not
#' quantified by the rmskProfiler index, so the read-through rate is estimated
#' from the TE loci themselves. The rate is the read density in a TE (counts
#' per bp of Salmon effective length) relative to the host's TPM, which is
#' proportional to the read density of its mature mRNA. It is estimated from
#' \emph{reference} TE loci: TE sequences with a single locus that is paired
#' with a single host. Only hosts with a TPM of at least \code{min_host_tpm} in
#' a sample contribute to rate estimates in that sample.
#'
#' The rate for a pair in sample j is a sample factor multiplied by a level
#' that is constant across samples. The sample factors are estimated as DESeq2
#' size factors are, as the median over reference loci of each locus's rate
#' in the sample relative to its geometric mean over samples, separately for
#' intronic and downstream loci when there are enough of them. Only the sample
#' factors affect the per-TE tests, since the level of each TE is absorbed by
#' its efficiency. Autonomously expressed reference loci bias the factors, so
#' after each fit reference loci with \code{padj_autonomous < 0.05} are
#' removed and the rates and fits are recomputed, \code{n_clean} times.
#'
#' For intronic TE loci, each host's level is estimated from the other
#' reference loci in the same host (the TE locus being scored is left out) and
#' shrunk towards the genome-wide intronic level using a gamma-Poisson model.
#' The \code{host_weight} column gives the share of the level that comes from
#' the host itself. For downstream TE loci, read-through decays with distance
#' from the 3' end, so the level is pooled over the other downstream reference
#' loci within the same distance bin. Bins are the \code{downstream_bins}
#' quantiles of the reference distances.
#'
#' \strong{Expected counts.} The expected read-through count for a TE locus in
#' sample j is \eqn{rate_j \times effective length \times TPM_{host,j}}.
#' Expected counts are summed over all hosts of a TE locus (e.g. overlapping
#' genes) and over all loci of a TE sequence.
#'
#' \strong{Per-TE model.} The expected counts assume every TE captures
#' read-through at the pooled rate, but TE loci differ in how efficiently they
#' do so, so the level of a TE's counts cannot separate read-through from
#' autonomous expression. The pattern across samples can: read-through counts
#' rise and fall with the host, autonomous counts do not. Each TE is fitted
#' with
#'
#' \deqn{count_j \sim NB(a \times expected_j + depth_j \times exp(X_j \beta))}
#'
#' with \eqn{a \ge 0}, where \eqn{depth_j} are median-of-ratios size factors
#' computed from the transcripts in \code{x}. The negative binomial dispersion of
#' each TE is its moment estimate shrunk towards the median over TEs. The
#' autonomous term is a log-linear model on the design matrix \eqn{X},
#' interpreted as in edgeR or limma. By default \eqn{X} is an intercept, so
#' autonomous expression is constant across samples apart from depth. Supply
#' \code{group} or \code{design} to let it differ, for example between
#' treatments. With an intercept-only design, autonomous changes between
#' conditions that go in the same direction as the host are attributed to
#' read-through; with a group design, read-through is harder to detect for
#' hosts that are differentially expressed between the groups.
#'
#' The model can only separate the two components if host expression varies
#' across samples in a way that the design does not explain, since the design
#' can otherwise absorb the host's variation. TEs are only fitted if the
#' coefficient of variation of \eqn{expected_j / depth_j} after regressing on
#' the design is at least \code{min_host_cv}, and they have a mean count of at
#' least \code{min_mean_count}.
#'
#' Read-through is tested with a likelihood ratio test against the
#' autonomous-only model, using a 50:50 mixture of chi-squared distributions
#' with 0 and 1 degrees of freedom. The autonomous component is tested
#' against the read-through-only model. With an intercept-only design the
#' same mixture is used. With more design coefficients the binomial mixture
#' of chi-squared distributions with 0 to p degrees of freedom is only an
#' approximation, so set \code{n_boot} to calibrate the test with a parametric
#' bootstrap from the read-through-only fits, pooled over TEs.
#'
#' The columns are
#' \itemize{
#'  \item{\code{host_cv}: coefficient of variation of expected read-through
#'  relative to depth across samples that is not explained by the design. Low
#'  values mean read-through and autonomous expression are hard to tell
#'  apart.}
#'  \item{\code{mean_observed}, \code{mean_expected}: the observed counts and
#'  the counts expected at the pooled read-through rate, averaged over
#'  samples.}
#'  \item{\code{efficiency}: \eqn{a}, the read-through efficiency of the TE
#'  relative to the pooled rate.}
#'  \item{\code{mean_readthrough}, \code{mean_autonomous}: the fitted
#'  read-through (\eqn{a \times expected}) and autonomous counts, averaged over
#'  samples.}
#'  \item{\code{rt_fraction}: the fraction of fitted counts from
#'  read-through. This is a point estimate that is often 0 or 1 when the
#'  components are hard to separate.}
#'  \item{\code{cor}: Spearman correlation of observed and expected counts
#'  across samples.}
#'  \item{\code{pvalue_readthrough}, \code{padj_readthrough}: likelihood ratio
#'  test of whether the TE has a read-through component (\eqn{a > 0}), adjusted
#'  using the Benjamini-Hochberg method.}
#'  \item{\code{pvalue_autonomous}, \code{padj_autonomous}: likelihood ratio
#'  test of whether the TE has an autonomous component, comparing the full
#'  model to the model with read-through only.}
#'  \item{\code{zeros_observed}, \code{zeros_expected}: the number of samples
#'  with a count of zero, observed and predicted by the fitted model.}
#'  \item{\code{dispersion}: the negative binomial dispersion used for the
#'  TE.}
#'  \item{\code{mapping_overdispersion}: the overdispersion of the TE's counts
#'  from mapping ambiguity, estimated from Salmon's Gibbs samples by
#'  \code{importQuants()}. The \code{counts} assay is already divided by it.}
#' }
#'
#' This function is experimental and its interface may change.
#'
#' @param x SummarizedExperiment object produced by \code{importQuants()}
#' @param level One of "gene" (default) or "transcript". The host features to
#' pair TE loci with. Gene-level TPMs are the sum of transcript TPMs.
#' @param downstream Maximum distance in bp downstream of the host 3' end for a
#' TE locus to be considered downstream. Default 10000. Set to 0 to only
#' consider intronic TE loci.
#' @param downstream_bins Number of distance bins used to estimate downstream
#' read-through rates. Default 5.
#' @param min_host_tpm Minimum host TPM in a sample for its TE loci to be used
#' to estimate read-through rates in that sample. Default 1.
#' @param min_mean_count Minimum mean observed count across samples for a TE
#' to be fitted. Default 5.
#' @param min_host_cv Minimum coefficient of variation of expected read-through
#' relative to depth across samples for a TE to be fitted. Default 0.3.
#' @param unique_only TRUE/FALSE, only consider TE sequences with a single locus
#' in the genome? Default TRUE. TE sequences with multiple loci are never used
#' as references.
#' @param design Optional design matrix for the autonomous component, with one
#' row per sample, e.g. from \code{model.matrix()}. Default NULL, an intercept
#' only.
#' @param group Optional factor with one value per sample giving the sample
#' groups, used to create the design \code{model.matrix(~group)}. Only one of
#' \code{design} and \code{group} can be given.
#' @param stranded TRUE/FALSE, was the library stranded? Default TRUE. If
#' FALSE, TE loci are paired with hosts on either strand and TE sequences
#' overlapping an exon on either strand are excluded. Salmon reports the
#' library type in \code{lib_format_counts.json} ("expected_format"); "IU" and
#' "U" are unstranded.
#' @param n_clean Number of rounds in which reference loci with significant
#' autonomous expression are removed and the rates and fits recomputed.
#' Default 2. Set to 0 to use all reference loci.
#' @param n_boot Number of parametric bootstrap replicates used to calibrate
#' \code{pvalue_autonomous} when the design has more than one coefficient.
#' Default 0, use the chi-squared mixture. Each replicate refits every TE.
#'
#' @return data.frame with one row per TE with at least one host, containing
#' the TE hash, classification, and location, the primary host (the host
#' contributing the most expected counts) with its position ("intron" or
#' "downstream"), distance from its 3' end (0 for intronic TEs), and
#' host_weight (NA for downstream TEs), the number of hosts and all host IDs,
#' and the columns described in Details. Matrices of the expected counts at the
#' pooled rate and of the fitted read-through counts for each TE and sample are
#' attached as the "expected" and "readthrough" attributes, along with the
#' sample depth factors ("depth"), the median dispersion ("dispersion"), and
#' the reference TEs removed for autonomous expression
#' ("removed_references"). The fitted autonomous counts for each TE and
#' sample, the autonomous coefficients for each TE, and the design are
#' attached as the "autonomous", "coefficients", and "design" attributes.
#' @export
#'
#' @examples
#' bfc <- exampleCache(build = TRUE)
#' se <- importQuants(exampleQuants(), species = "Hs", cache = bfc)
#'
#' # The example library is unstranded
#' rt <- estimateReadThrough(se, stranded = FALSE)
#'
#' # Allow autonomous expression to differ between groups. A design matrix,
#' # e.g. from model.matrix(), can be passed to design instead
#' group <- factor(sub("_.*", "", colnames(se)))
#' rt <- estimateReadThrough(se, group = group, stranded = FALSE)
#'
#' # TEs whose counts are mostly explained by read-through
#' subset(rt, padj_readthrough < 0.05 & rt_fraction > 0.8)
#'
#' # TEs with autonomous expression in addition to any read-through. Less
#' # reliable, see Details
#' subset(rt, padj_autonomous < 0.05)
#'
#' # Fitted read-through counts per sample
#' head(attr(rt, "readthrough"))
#'
#' # The Hash column matches rownames(se) so it can be used to remove TEs whose
#' # counts are mostly explained by read-through before downstream analysis
#' drop <- rt$Hash[which(rt$padj_readthrough < 0.05 & rt$rt_fraction > 0.8)]
#' filtered <- se[!rownames(se) %in% drop, ]
estimateReadThrough <- function(
    x,
    level = c("gene", "transcript"),
    downstream = 10000,
    downstream_bins = 5,
    min_host_tpm = 1,
    min_mean_count = 5,
    min_host_cv = 0.3,
    unique_only = TRUE,
    design = NULL,
    group = NULL,
    stranded = TRUE,
    n_clean = 2L,
    n_boot = 0L
) {
    level <- match.arg(level)
    if (is.null(design) && is.null(group)) {
        message(
            "No design or group given, so autonomous expression is assumed ",
            "to be constant across samples. Supply group or design if it may ",
            "differ between conditions."
        )
    }
    design <- .autonomousDesign(design, group, ncol(x))

    rd <- SummarizedExperiment::rowData(x)
    counts <- SummarizedExperiment::assay(x, "counts")
    tpms <- SummarizedExperiment::assay(x, "tpms")
    is_tx <- !is.na(rd$transcript_id)
    exonic <- if (isTRUE(stranded)) rd$hasExonic else rd$hasUnstrandedExonic
    if (is.null(exonic)) {
        stop("The rowData of x has no hasUnstrandedExonic column.")
    }
    is_te <- !is.na(rd$Hash) & exonic %in% FALSE
    if (isTRUE(unique_only)) {
        is_te <- is_te & rd$N_Loci %in% 1L
    }

    # TE loci ------------------------------------------------------------------
    te_loci <- .unlistRanges(rd$Ranges[is_te])
    te_hash <- names(te_loci)
    names(te_loci) <- NULL
    te_width <- GenomicRanges::width(te_loci)

    # Salmon quantifies a TE from fragments that fit within it, so expected
    # counts scale with its effective length rather than its width
    te_ids <- unique(te_hash)
    eff_length <- if (
        "length" %in% SummarizedExperiment::assayNames(x)
    ) {
        SummarizedExperiment::assay(x, "length")[te_ids, , drop = FALSE]
    } else {
        .effectiveLengths(
            SummarizedExperiment::assay(x, "orig")[te_ids, , drop = FALSE],
            tpms[te_ids, , drop = FALSE],
            te_width[match(te_ids, te_hash)]
        )
    }

    # Host spans and expression ------------------------------------------------
    tx_ids <- rownames(x)[is_tx]
    tx_span <- .unlistRanges(rd$Ranges[is_tx])

    if (level == "transcript") {
        host_span <- tx_span
        host_tpm <- tpms[tx_ids, , drop = FALSE]
        host_name <- stats::setNames(rd$gene_name[is_tx], tx_ids)
    } else {
        gene_ids <- rd$gene_id[is_tx]
        gene_span <- range(S4Vectors::splitAsList(tx_span, gene_ids))

        # Genes whose transcripts span more than one chromosome or strand are
        # dropped
        host_span <- unlist(gene_span[lengths(gene_span) == 1L])
        host_tpm <- rowsum(tpms[tx_ids, , drop = FALSE], gene_ids)
        host_name <- stats::setNames(
            rd$gene_name[is_tx],
            gene_ids
        )[!duplicated(gene_ids)]
    }

    # Pair TE loci with hosts --------------------------------------------------
    # TE loci overlapping an exon were removed above, so any TE locus within a
    # host span lies in one of its introns
    message("Finding intronic and downstream TE loci...")
    hits <- GenomicRanges::findOverlaps(
        te_loci,
        host_span,
        type = "within",
        ignore.strand = !isTRUE(stranded)
    )
    pairs <- data.frame(
        locus = S4Vectors::queryHits(hits),
        host = S4Vectors::subjectHits(hits),
        position = rep("intron", length(hits)),
        distance = rep(0L, length(hits))
    )
    if (downstream > 0) {
        pairs <- rbind(
            pairs,
            .downstreamPairs(
                te_loci,
                host_span,
                downstream,
                ignore.strand = !isTRUE(stranded)
            )
        )
    }
    if (nrow(pairs) == 0L) {
        message("No intronic or downstream TE loci found.")
        return(data.frame())
    }

    pair_hash <- te_hash[pairs$locus]
    pair_host <- names(host_span)[pairs$host]
    host_expr <- host_tpm[pair_host, , drop = FALSE]
    pair_counts <- counts[pair_hash, , drop = FALSE]
    exposure <- eff_length[pair_hash, , drop = FALSE] * host_expr
    is_intron <- pairs$position == "intron"

    # Reference pairs: single-locus TE sequences paired with a single host, used
    # in samples where the host is expressed
    pairs_per_locus <- tabulate(pairs$locus, nbins = length(te_loci))
    is_ref <- rd[pair_hash, "N_Loci"] == 1L & pairs_per_locus[pairs$locus] == 1L

    # Size factors from transcripts, so that TEs changing in bulk (e.g. after
    # derepression) or following read-through do not affect them
    depth <- .depthFactors(counts[is_tx, , drop = FALSE])

    # Rates, expected counts, and per-TE fits ----------------------------------
    # Reference loci with autonomous expression bias the rates, so they are
    # removed and everything is recomputed
    message(
        "Estimating read-through rates for ",
        nrow(pairs),
        " TE-host pairs and fitting read-through and autonomous components..."
    )
    removed <- character()
    for (round in seq_len(max(0L, n_clean) + 1L)) {
        use <- (is_ref & !pair_hash %in% removed) & host_expr >= min_host_tpm
        rates <- .readThroughRates(
            pair_counts * use,
            exposure * use,
            is_intron,
            pair_host,
            pairs$distance,
            is_ref,
            downstream_bins
        )
        model <- .readThroughModel(
            rates$rate * exposure,
            pair_hash,
            counts,
            depth,
            design,
            min_mean_count,
            min_host_cv
        )
        if (round > n_clean) {
            break
        }
        auto <- model$hash_ids[model$fitted][
            stats::p.adjust(model$fit$pvalue_autonomous, method = "BH") < 0.05
        ]
        new <- setdiff(intersect(auto, pair_hash[is_ref]), removed)
        if (length(new) == 0L) {
            break
        }
        removed <- c(removed, new)
    }
    # The bootstrap is only run for the final fit
    if (n_boot > 0L && ncol(design) > 1L) {
        model <- .readThroughModel(
            rates$rate * exposure,
            pair_hash,
            counts,
            depth,
            design,
            min_mean_count,
            min_host_cv,
            n_boot = n_boot
        )
    }
    if (length(removed)) {
        message(
            "Removed ",
            length(removed),
            " reference TE loci with autonomous expression."
        )
    }

    expected_pairs <- rates$rate * exposure
    expected <- model$expected
    hash_ids <- model$hash_ids
    fitted <- model$fitted
    fit <- model$fit
    observed <- counts[hash_ids, , drop = FALSE]

    # Primary host: the pair contributing the most expected counts to each TE
    pair_total <- rowSums(expected_pairs)
    ord <- order(pair_hash, -pair_total, na.last = TRUE)
    primary <- ord[!duplicated(pair_hash[ord])]
    primary <- primary[match(hash_ids, pair_hash[primary])]
    host_list <- tapply(pair_host, pair_hash, function(h) {
        stringi::stri_flatten(unique(h), collapse = ";")
    })

    # Per-TE results -----------------------------------------------------------
    n_te <- length(hash_ids)
    a <- rt_fraction <- p_rt <- p_auto <- zeros_expected <- rep(NA_real_, n_te)
    te_dispersion <- rep(NA_real_, n_te)
    a[fitted] <- fit$a
    readthrough <- expected * a
    autonomous <- matrix(
        NA_real_,
        n_te,
        ncol(x),
        dimnames = list(hash_ids, colnames(x))
    )
    autonomous[fitted, ] <- fit$autonomous
    coefficients <- matrix(
        NA_real_,
        n_te,
        ncol(design),
        dimnames = list(hash_ids, colnames(design))
    )
    coefficients[fitted, ] <- fit$beta
    rt_fraction[fitted] <- rowSums(readthrough[fitted, , drop = FALSE]) /
        rowSums(fit$mu)
    p_rt[fitted] <- fit$pvalue_readthrough
    p_auto[fitted] <- fit$pvalue_autonomous
    zeros_expected[fitted] <- fit$zeros_expected
    te_dispersion[fitted] <- fit$te_dispersion
    zeros_observed <- rowSums(round(observed) == 0)

    r <- rep(NA_real_, n_te)
    if (ncol(x) >= 3L) {
        r[fitted] <- .rowCor(
            observed[fitted, , drop = FALSE],
            expected[fitted, , drop = FALSE],
            method = "spearman"
        )
    }

    # Mapping ambiguity from Salmon's Gibbs samples (see importQuants())
    ann <- S4Vectors::metadata(x)$annotation
    mapping_od <- if (!is.null(ann$Overdispersion)) {
        ann[hash_ids, "Overdispersion"]
    } else {
        rep(NA_real_, n_te)
    }

    primary_locus <- te_loci[pairs$locus[primary]]
    primary_host <- pair_host[primary]
    result <- data.frame(
        Hash = hash_ids,
        Subfamily = rd[hash_ids, "Subfamily"],
        Family = rd[hash_ids, "Family"],
        Class = rd[hash_ids, "Class"],
        N_Loci = rd[hash_ids, "N_Loci"],
        seqnames = as.character(GenomicRanges::seqnames(primary_locus)),
        start = GenomicRanges::start(primary_locus),
        end = GenomicRanges::end(primary_locus),
        strand = as.character(GenomicRanges::strand(primary_locus)),
        host_id = primary_host,
        host_name = unname(host_name[primary_host]),
        position = pairs$position[primary],
        distance = pairs$distance[primary],
        host_weight = rates$host_weight[primary],
        n_hosts = as.integer(lengths(strsplit(host_list[hash_ids], ";"))),
        hosts = unname(host_list[hash_ids]),
        host_cv = model$host_cv,
        mean_observed = rowMeans(observed),
        mean_expected = rowMeans(expected),
        efficiency = a,
        mean_readthrough = rowMeans(readthrough),
        mean_autonomous = rowMeans(autonomous),
        rt_fraction = rt_fraction,
        cor = r,
        pvalue_readthrough = p_rt,
        padj_readthrough = stats::p.adjust(p_rt, method = "BH"),
        pvalue_autonomous = p_auto,
        padj_autonomous = stats::p.adjust(p_auto, method = "BH"),
        zeros_observed = zeros_observed,
        zeros_expected = zeros_expected,
        dispersion = te_dispersion,
        mapping_overdispersion = mapping_od
    )

    ord <- order(result$padj_readthrough, -result$rt_fraction, na.last = TRUE)
    result <- result[ord, ]
    rownames(result) <- NULL
    attr(result, "expected") <- expected[result$Hash, , drop = FALSE]
    attr(result, "readthrough") <- readthrough[result$Hash, , drop = FALSE]
    attr(result, "autonomous") <- autonomous[result$Hash, , drop = FALSE]
    attr(result, "coefficients") <- coefficients[result$Hash, , drop = FALSE]
    attr(result, "design") <- design
    attr(result, "depth") <- depth
    attr(result, "dispersion") <- fit$dispersion
    attr(result, "host_dispersion") <- rates$host_dispersion
    attr(result, "removed_references") <- removed

    return(result)
}


#' Read-through rates for every TE-host pair and sample
#'
#' Sample factors are estimated from all reference pairs, and separately from
#' intronic and downstream reference pairs when there are enough of them.
#' Intronic and downstream levels are then estimated with
#' \code{.intronRates()} and \code{.downstreamRates()}.
#'
#' @param counts,exposure Matrices of reference counts and exposures
#' (effective length x host TPM) for all pairs, zero for pairs or samples not
#' used as references
#' @param is_intron Logical, is each pair intronic (otherwise downstream)
#' @param host Host of each pair
#' @param distance Distance of each pair from the host 3' end
#' @param is_ref Logical, is each pair a reference pair
#' @param n_bins Number of downstream distance bins
#'
#' @return List with rate (matrix), host_weight, and host_dispersion
#' @keywords internal
.readThroughRates <- function(
    counts,
    exposure,
    is_intron,
    host,
    distance,
    is_ref,
    n_bins
) {
    all_rate <- .sampleRates(counts, exposure)
    all_mat <- matrix(all_rate, nrow(counts), ncol(counts), byrow = TRUE)
    overall <- sum(counts) / sum(exposure * all_mat)

    rate <- matrix(NA_real_, nrow(counts), ncol(counts))
    host_weight <- rep(NA_real_, nrow(counts))
    host_dispersion <- NA_real_

    if (any(is_intron)) {
        sample_rate <- .sampleRates(
            counts[is_intron, , drop = FALSE],
            exposure[is_intron, , drop = FALSE],
            fallback = all_rate
        )
        intron <- .intronRates(
            counts[is_intron, , drop = FALSE],
            exposure[is_intron, , drop = FALSE],
            host[is_intron],
            sample_rate,
            fallback_level = .rescaleLevel(overall, all_rate, sample_rate)
        )
        rate[is_intron, ] <- intron$rate
        host_weight[is_intron] <- intron$weight
        host_dispersion <- intron$dispersion
    }

    is_down <- !is_intron
    if (any(is_down)) {
        sample_rate <- .sampleRates(
            counts[is_down, , drop = FALSE],
            exposure[is_down, , drop = FALSE],
            fallback = all_rate
        )
        rate[is_down, ] <- .downstreamRates(
            counts[is_down, , drop = FALSE],
            exposure[is_down, , drop = FALSE],
            distance[is_down],
            is_ref[is_down],
            n_bins,
            sample_rate,
            fallback_level = .rescaleLevel(overall, all_rate, sample_rate)
        )
    }

    list(rate = rate, host_weight = host_weight, host_dispersion = host_dispersion)
}


#' Rescale a level from one set of sample factors to another
#'
#' @param level Level on the scale of \code{from}
#' @param from,to Sample factors
#'
#' @return Level on the scale of \code{to}, so that level x factor is the same
#' on average over samples
#' @keywords internal
.rescaleLevel <- function(level, from, to) {
    level * exp(mean(log(from)) - mean(log(to)))
}


#' Expected read-through counts and per-TE fits
#'
#' @param expected_pairs Matrix of expected read-through counts for every
#' TE-host pair
#' @param pair_hash TE hash of each pair
#' @param counts Matrix of counts for all features
#' @param depth Sample depth factors
#' @param design Design matrix for the autonomous component
#' @param min_mean_count,min_host_cv Filters for TEs to fit
#' @param n_boot Number of bootstrap replicates for the autonomous test
#'
#' @return List with hash_ids, expected (matrix summed by TE), host_cv,
#' fitted (logical), and fit (from \code{.fitReadThrough()})
#' @keywords internal
.readThroughModel <- function(
    expected_pairs,
    pair_hash,
    counts,
    depth,
    design,
    min_mean_count,
    min_host_cv,
    n_boot = 0L
) {
    expected <- rowsum(expected_pairs, pair_hash)
    colnames(expected) <- colnames(counts)
    hash_ids <- rownames(expected)
    observed <- counts[hash_ids, , drop = FALSE]

    # Host variation relative to depth that is not explained by the design,
    # which is needed to separate the two components
    depth_mat <- matrix(depth, nrow(observed), ncol(observed), byrow = TRUE)
    shape <- expected / depth_mat
    hat <- design %*% solve(crossprod(design), t(design))
    resid <- shape - shape %*% hat
    host_cv <- sqrt(rowSums(resid^2) / (ncol(counts) - ncol(design))) /
        rowMeans(shape)

    fitted <- rowMeans(observed) >= min_mean_count &
        rowSums(expected) > 0 &
        is.finite(host_cv) &
        host_cv >= min_host_cv
    fit <- .fitReadThrough(
        observed[fitted, , drop = FALSE],
        expected[fitted, , drop = FALSE],
        depth,
        design,
        n_boot = n_boot
    )

    list(
        hash_ids = hash_ids,
        expected = expected,
        host_cv = host_cv,
        fitted = fitted,
        fit = fit
    )
}


#' Median-of-ratios size factors
#'
#' Computed as DESeq2 size factors are, from features with counts in every
#' sample, and scaled to a geometric mean of 1. Library sizes (scaled the same
#' way) are used if fewer than 10 features have counts in every sample.
#'
#' @param counts Matrix of counts
#'
#' @return Numeric vector of size factors
#' @keywords internal
.depthFactors <- function(counts) {
    keep <- rowSums(counts > 0) == ncol(counts)
    if (sum(keep) < 10L) {
        f <- colSums(counts)
    } else {
        log_counts <- log(counts[keep, , drop = FALSE])
        f <- exp(apply(log_counts - rowMeans(log_counts), 2, stats::median))
    }

    f / exp(mean(log(f)))
}


#' Effective lengths of TEs from counts and TPMs
#'
#' Used only when \code{x} has no "length" assay. Salmon TPMs are counts
#' divided by effective length and rescaled in each sample, so the ratio of
#' counts to TPM is the effective length multiplied by a constant for each
#' sample. The constant cancels when read-through rates are estimated
#' separately for each sample. In samples where a TE has no counts, its
#' effective length is taken from its other samples. TEs with no counts in any
#' sample are given the median ratio of effective length to width of TEs with
#' a similar width.
#'
#' @param orig,tpms Matrices of Salmon counts and TPMs for TEs
#' @param width Width of each TE
#'
#' @return Matrix of effective lengths on the scale of each sample
#' @keywords internal
.effectiveLengths <- function(orig, tpms, width) {
    log_eff <- log(orig / tpms)
    log_eff[!(orig > 0 & tpms > 0)] <- NA_real_

    te_mean <- rowMeans(log_eff, na.rm = TRUE)
    sample_scale <- apply(log_eff - te_mean, 2, stats::median, na.rm = TRUE)

    # TEs without counts in any sample: use TEs of similar width
    no_counts <- !is.finite(te_mean)
    if (any(no_counts)) {
        breaks <- unique(stats::quantile(
            width[!no_counts],
            probs = seq(0, 1, length.out = 21)
        ))
        bin <- findInterval(width, breaks, all.inside = TRUE)
        log_ratio <- tapply(
            te_mean[!no_counts] - log(width[!no_counts]),
            bin[!no_counts],
            stats::median
        )
        te_mean[no_counts] <- log(width[no_counts]) +
            log_ratio[as.character(bin[no_counts])]
    }

    fill <- outer(te_mean, sample_scale, "+")
    missing <- is.na(log_eff)
    log_eff[missing] <- fill[missing]

    exp(log_eff)
}


#' Robust sample factors for read-through rates
#'
#' Estimates the read-through rate in each sample up to a constant, in the
#' same way as DESeq2 size factors: each reference locus's rate in each sample
#' is divided by its geometric mean over samples, and the factor for a sample
#' is the median of these ratios over loci. Loci are used rather than hosts,
#' so that a few autonomously expressed loci cannot dominate a host. Only
#' loci with counts and exposure in every sample and at least 10 counts in
#' total are used. If there are fewer than 20 such loci, \code{fallback} is
#' returned if given, and otherwise the rate pooled over all reference loci in
#' each sample, with a warning.
#'
#' @param counts,exposure Matrices of reference counts and exposures
#' (effective length x host TPM), one row per pair and zero for pairs or
#' samples not used as references
#' @param fallback Optional sample factors to return when there are too few
#' loci
#'
#' @return Numeric vector of sample factors
#' @keywords internal
.sampleRates <- function(counts, exposure, fallback = NULL) {
    keep <- rowSums(counts) >= 10 &
        rowSums(counts > 0 & exposure > 0) == ncol(counts)
    if (sum(keep) < 20L) {
        if (!is.null(fallback)) {
            return(fallback)
        }
        pooled <- colSums(counts) / colSums(exposure)
        if (any(!is.finite(pooled) | pooled <= 0)) {
            stop(
                "Not enough reference TE loci in expressed hosts to estimate ",
                "read-through rates in every sample."
            )
        }
        warning(
            "Fewer than 20 reference TE loci have counts in every sample, so ",
            "read-through rates are pooled over reference loci in each ",
            "sample. These are sensitive to autonomously expressed reference ",
            "loci."
        )
        return(pooled)
    }

    log_rate <- log(
        counts[keep, , drop = FALSE] / exposure[keep, , drop = FALSE]
    )
    exp(apply(log_rate - rowMeans(log_rate), 2, stats::median))
}


#' Read-through rates for intronic TE loci
#'
#' The rate for a pair in sample j is the sample factor for sample j
#' multiplied by an intronic level for its host that is constant across
#' samples. The host level is the genome-wide intronic level multiplied by the
#' host's relative rate, which is pooled over its other reference loci (the TE
#' locus being scored is left out) and all samples, and shrunk towards 1 using
#' a gamma-Poisson model. The prior is a gamma distribution with mean 1 and
#' squared coefficient of variation equal to the variance of host relative
#' rates beyond Poisson noise, estimated by the method of moments. Keeping
#' host rates constant across samples avoids adding sampling noise from a few
#' reference loci to every sample.
#'
#' @param counts,exposure Matrices of reference counts and exposures
#' (effective length x host TPM) for intronic pairs, zero for pairs or samples
#' not used as references
#' @param host Host of each pair
#' @param sample_rate Sample factors from \code{.sampleRates()}
#' @param fallback_level Level used, with a warning, if there are no intronic
#' reference counts
#'
#' @return List with elements rate (matrix), weight (the share of the host
#' relative rate from the host itself for each pair), and dispersion (the
#' squared coefficient of variation of host relative rates)
#' @keywords internal
.intronRates <- function(
    counts,
    exposure,
    host,
    sample_rate,
    fallback_level = NA_real_
) {
    sample_mat <- matrix(sample_rate, nrow(counts), ncol(counts), byrow = TRUE)
    level <- sum(counts) / sum(exposure * sample_mat)
    if (!is.finite(level) || level <= 0) {
        warning(
            "No intronic reference TE loci with counts, so intronic ",
            "read-through rates use the level over all reference loci."
        )
        return(list(
            rate = sample_mat * fallback_level,
            weight = rep(0, nrow(counts)),
            dispersion = NA_real_
        ))
    }
    base_rate <- sample_mat * level

    # Counts and counts expected at the genome-wide rate, summed over samples
    pair_counts <- rowSums(counts)
    pair_expected <- rowSums(exposure * base_rate)
    host_counts <- rowsum(pair_counts, host)[, 1]
    host_expected <- rowsum(pair_expected, host)[, 1]

    # Variance of host relative rates beyond Poisson noise, from hosts with at
    # least 5 expected reads
    keep <- host_expected >= 5
    dispersion <- if (sum(keep) >= 2L) {
        r <- host_counts[keep] / host_expected[keep]
        max(0, mean((r - 1)^2 - 1 / host_expected[keep]))
    } else {
        0
    }

    if (dispersion <= 0) {
        # No detectable variation between hosts, use the genome-wide rate
        return(list(
            rate = base_rate,
            weight = rep(0, nrow(counts)),
            dispersion = 0
        ))
    }

    # Leave out each pair's own counts, then shrink towards 1 with a gamma prior
    # with shape and rate alpha
    loo_counts <- pmax(host_counts[host] - pair_counts, 0)
    loo_expected <- pmax(host_expected[host] - pair_expected, 0)
    alpha <- 1 / dispersion
    relative <- (loo_counts + alpha) / (loo_expected + alpha)

    list(
        rate = base_rate * relative,
        weight = loo_expected / (loo_expected + alpha),
        dispersion = dispersion
    )
}


#' Read-through rates for downstream TE loci
#'
#' The rate for a pair in sample j is the sample factor for sample j
#' multiplied by a level for its distance bin that is constant across samples,
#' pooled over the other downstream reference loci in the bin (the TE locus
#' being scored is left out) with one pseudo-count at the level over all
#' downstream reference loci, so that bins with few or no counts are shrunk
#' towards it.
#'
#' @param counts,exposure Matrices of reference counts and exposures
#' (effective length x host TPM) for downstream pairs, zero for pairs or
#' samples not used as references
#' @param distance Distance of each pair from the host 3' end
#' @param is_ref Logical, is each pair a reference pair
#' @param n_bins Number of distance bins
#' @param sample_rate Sample factors from \code{.sampleRates()}
#' @param fallback_level Level used, with a warning, if there are no
#' downstream reference counts
#'
#' @return Matrix of rates
#' @keywords internal
.downstreamRates <- function(
    counts,
    exposure,
    distance,
    is_ref,
    n_bins,
    sample_rate,
    fallback_level = NA_real_
) {
    sample_mat <- matrix(sample_rate, nrow(counts), ncol(counts), byrow = TRUE)
    pair_counts <- rowSums(counts)
    pair_expected <- rowSums(exposure * sample_mat)
    overall <- sum(pair_counts) / sum(pair_expected)
    if (!is.finite(overall) || overall <= 0) {
        warning(
            "No downstream reference TE loci with counts, so downstream ",
            "read-through rates use the level over all reference loci."
        )
        return(sample_mat * fallback_level)
    }

    breaks <- if (sum(is_ref) > 0L) {
        unique(stats::quantile(
            distance[is_ref],
            probs = seq(0, 1, length.out = n_bins + 1)
        ))
    } else {
        numeric()
    }
    bin <- if (length(breaks) > 1L) {
        findInterval(distance, breaks, all.inside = TRUE)
    } else {
        rep(1L, length(distance))
    }

    bin_counts <- rowsum(pair_counts, bin)[as.character(bin), 1]
    bin_expected <- rowsum(pair_expected, bin)[as.character(bin), 1]
    level <- (bin_counts - pair_counts + 1) /
        (pmax(bin_expected - pair_expected, 0) + 1 / overall)

    sample_mat * unname(level)
}


#' Design matrix for the autonomous component
#'
#' @param design NULL or a design matrix with one row per sample
#' @param group NULL or a factor with one value per sample
#' @param n_samples Number of samples
#'
#' @return Design matrix. An intercept-only design if both design and group
#' are NULL.
#' @keywords internal
.autonomousDesign <- function(design, group, n_samples) {
    if (!is.null(design) && !is.null(group)) {
        stop("Only one of design and group can be given.")
    }
    if (!is.null(group)) {
        group <- as.factor(group)
        if (length(group) != n_samples) {
            stop("group must have one value for each sample.")
        }
        design <- stats::model.matrix(~group)
    }
    if (is.null(design)) {
        design <- matrix(1, n_samples, 1, dimnames = list(NULL, "(Intercept)"))
    }
    design <- as.matrix(design)
    if (nrow(design) != n_samples) {
        stop("design must have one row for each sample.")
    }
    if (qr(design)$rank < ncol(design)) {
        stop("design is not of full rank.")
    }
    if (n_samples - ncol(design) < 2L) {
        stop(
            "At least 2 more samples than design coefficients are needed to ",
            "separate read-through from autonomous expression."
        )
    }

    design
}


#' Fit the per-TE read-through model
#'
#' Fits count_ij ~ NB(a_i * expected_ij + depth_j * exp(X_j beta_i)) with
#' a_i >= 0 for every TE, along with the models with only read-through (no
#' autonomous term) and only autonomous expression (a_i = 0). Each component
#' is tested with a likelihood ratio test against the model without it.
#' Because the null models are on the boundary of the parameter space, the
#' read-through test uses a 50:50 mixture of chi-squared distributions with 0
#' and 1 degrees of freedom and the autonomous test a binomial mixture of
#' chi-squared distributions with 0 to p degrees of freedom, where p is the
#' number of design coefficients, or a parametric bootstrap if \code{n_boot} is
#' positive and p > 1.
#'
#' The dispersion of each TE is its moment estimate from the full model,
#' shrunk towards the median over TEs with \code{prior_df} prior degrees of
#' freedom.
#'
#' @param y Matrix of observed counts
#' @param e Matrix of expected read-through counts
#' @param depth Sample depth factors
#' @param design Design matrix for the autonomous component
#' @param n_rounds Number of rounds alternating between fitting the models and
#' estimating the dispersion
#' @param prior_df Prior degrees of freedom for the dispersion of each TE
#' @param n_boot Number of bootstrap replicates for the autonomous test
#'
#' @return List with a, beta, autonomous (fitted autonomous counts), mu
#' (fitted means), pvalue_readthrough, pvalue_autonomous, zeros_expected,
#' dispersion (the median), and te_dispersion
#' @keywords internal
.fitReadThrough <- function(
    y,
    e,
    depth,
    design,
    n_rounds = 3L,
    prior_df = 10,
    n_boot = 0L
) {
    n_coef <- ncol(design)
    if (nrow(y) == 0L) {
        return(list(
            a = numeric(),
            beta = matrix(0, 0, n_coef),
            autonomous = y,
            mu = y,
            pvalue_readthrough = numeric(),
            pvalue_autonomous = numeric(),
            zeros_expected = numeric(),
            dispersion = NA_real_,
            te_dispersion = numeric()
        ))
    }

    dispersion <- rep(0.1, nrow(y))
    common <- 0.1
    for (round in seq_len(n_rounds + 1L)) {
        rt_only <- .fitReadThroughOnly(y, e, dispersion)
        auto_only <- .fitAutonomousOnly(y, depth, design, dispersion)
        full <- .fitFull(y, e, depth, design, dispersion, rt_only, auto_only)
        if (round <= n_rounds) {
            disp <- .momentDispersion(y, full$mu, n_params = n_coef + 1L)
            common <- disp$common
            df <- max(ncol(y) - n_coef - 1L, 1L)
            dispersion <- pmax(
                (prior_df * common + df * disp$per_te) / (prior_df + df),
                1e-4
            )
        }
    }

    stat_rt <- 2 * (full$loglik - auto_only$loglik)
    stat_auto <- 2 * (full$loglik - rt_only$loglik)
    p_auto <- if (n_boot > 0L && n_coef > 1L) {
        .bootstrapAutonomous(
            stat_auto,
            e,
            depth,
            design,
            dispersion,
            rt_only$mu,
            n_boot
        )
    } else {
        .chiBarSquare(stat_auto, n_coef)
    }

    list(
        a = full$a,
        beta = full$beta,
        autonomous = full$mu - full$a * e,
        mu = full$mu,
        pvalue_readthrough = .chiBarSquare(stat_rt, 1L),
        pvalue_autonomous = p_auto,
        zeros_expected = rowSums((1 + dispersion * full$mu)^(-1 / dispersion)),
        dispersion = common,
        te_dispersion = dispersion
    )
}


#' Parametric bootstrap p-values for the autonomous test
#'
#' Simulates counts from the read-through-only fit of every TE, refits the
#' models, and compares each observed statistic to the null statistics pooled
#' over all TEs and replicates.
#'
#' @param stat Observed likelihood ratio statistics
#' @param e Matrix of expected read-through counts
#' @param depth Sample depth factors
#' @param design Design matrix
#' @param dispersion Dispersion of each TE
#' @param mu Fitted means of the read-through-only model
#' @param n_boot Number of replicates
#'
#' @return Numeric vector of p-values
#' @keywords internal
.bootstrapAutonomous <- function(
    stat,
    e,
    depth,
    design,
    dispersion,
    mu,
    n_boot
) {
    null <- unlist(lapply(seq_len(n_boot), function(b) {
        y <- matrix(
            stats::rnbinom(length(mu), mu = mu, size = 1 / dispersion),
            nrow(mu)
        )
        rt_only <- .fitReadThroughOnly(y, e, dispersion)
        auto_only <- .fitAutonomousOnly(y, depth, design, dispersion)
        full <- .fitFull(y, e, depth, design, dispersion, rt_only, auto_only)
        2 * (full$loglik - rt_only$loglik)
    }))
    null <- sort(null)
    n_ge <- length(null) - findInterval(stat - 1e-8, null)

    (n_ge + 1) / (length(null) + 1)
}


#' Fit the read-through only model
#'
#' Fits count_ij ~ NB(a_i * expected_ij) with a_i >= 0 by iteratively
#' reweighted least squares.
#'
#' @param y,e Matrices of observed and expected counts
#' @param dispersion Negative binomial dispersion, a scalar or one per row
#' @param n_iter Number of iterations
#'
#' @return List with a, mu, and loglik
#' @keywords internal
.fitReadThroughOnly <- function(y, e, dispersion, n_iter = 25L) {
    a <- rowSums(y) / rowSums(e)
    for (iter in seq_len(n_iter)) {
        mu <- pmax(a * e, 1e-8)
        w <- 1 / (mu + dispersion * mu^2)
        a <- rowSums(w * e * y) / rowSums(w * e^2)
    }
    mu <- pmax(a * e, 1e-8)

    list(a = a, mu = mu, loglik = .nbLogLik(y, mu, dispersion))
}


#' Fit the autonomous only model
#'
#' Fits count_ij ~ NB(depth_j * exp(X_j beta_i)), a negative binomial GLM with
#' a log link and log(depth) offset, by iteratively reweighted least squares.
#'
#' @param y Matrix of observed counts
#' @param depth Sample depth factors
#' @param design Design matrix
#' @param dispersion Negative binomial dispersion, a scalar or one per row
#' @param n_iter Number of iterations
#'
#' @return List with beta, mu, and loglik
#' @keywords internal
.fitAutonomousOnly <- function(y, depth, design, dispersion, n_iter = 25L) {
    offset <- matrix(log(depth), nrow(y), ncol(y), byrow = TRUE)
    n_coef <- ncol(design)

    # Start from the least squares fit of log counts
    z <- log(y + 0.5) - offset
    beta <- t(solve(crossprod(design), crossprod(design, t(z))))
    for (iter in seq_len(n_iter)) {
        eta <- pmin(beta %*% t(design) + offset, 50)
        mu <- exp(eta)
        w <- mu / (1 + dispersion * mu)
        z <- eta - offset + (y - mu) / mu
        info <- .crossWeighted(
            lapply(seq_len(n_coef), function(k) {
                matrix(design[, k], nrow(y), ncol(y), byrow = TRUE)
            }),
            w
        )
        score <- vapply(
            seq_len(n_coef),
            function(k) rowSums(w * z * rep(design[, k], each = nrow(y))),
            numeric(nrow(y))
        )
        beta <- pmax(.batchSolve(info, matrix(score, nrow(y))), -30)
    }
    mu <- pmax(exp(pmin(beta %*% t(design) + offset, 50)), 1e-8)

    list(beta = beta, mu = mu, loglik = .nbLogLik(y, mu, dispersion))
}


#' Fit the full read-through and autonomous model
#'
#' Fits count_ij ~ NB(a_i * expected_ij + depth_j * exp(X_j beta_i)) with
#' a_i >= 0 by Fisher scoring with step halving, starting from the read-through
#' only and autonomous only fits. The fit for each TE is never worse than
#' either of these, which are limits of the full model.
#'
#' @param y,e Matrices of observed and expected counts
#' @param depth Sample depth factors
#' @param design Design matrix
#' @param dispersion Negative binomial dispersion, a scalar or one per row
#' @param rt_only,auto_only Fits from \code{.fitReadThroughOnly()} and
#' \code{.fitAutonomousOnly()}
#' @param n_iter Number of iterations
#'
#' @return List with a, beta, mu, and loglik
#' @keywords internal
.fitFull <- function(
    y,
    e,
    depth,
    design,
    dispersion,
    rt_only,
    auto_only,
    n_iter = 50L
) {
    n <- nrow(y)
    n_coef <- ncol(design)
    dispersion <- rep_len(dispersion, n)
    depth_mat <- matrix(depth, n, ncol(y), byrow = TRUE)
    mean_fn <- function(a, beta, rows) {
        auto <- depth_mat[rows, , drop = FALSE] *
            exp(pmin(beta %*% t(design), 50))
        list(mu = pmax(a * e[rows, , drop = FALSE] + auto, 1e-8), auto = auto)
    }

    # Start halfway between the two single-component fits. Halving the
    # autonomous term shifts the linear predictor by log(0.5), which is possible
    # when the design contains a constant
    a <- rt_only$a / 2
    beta <- auto_only$beta
    const <- qr.coef(qr(design), rep(1, nrow(design)))
    if (max(abs(design %*% const - 1)) < 1e-8) {
        beta <- beta + log(0.5) * matrix(const, n, n_coef, byrow = TRUE)
    }
    m <- mean_fn(a, beta, seq_len(n))
    ll <- .nbLogLik(y, m$mu, dispersion)

    # Only TEs that have not converged are updated in each iteration
    active <- seq_len(n)
    for (iter in seq_len(n_iter)) {
        n_active <- length(active)
        y_a <- y[active, , drop = FALSE]
        mu_a <- m$mu[active, , drop = FALSE]
        auto_a <- m$auto[active, , drop = FALSE]
        a_a <- a[active]
        beta_a <- beta[active, , drop = FALSE]
        ll_a <- ll[active]
        disp_a <- dispersion[active]

        w <- 1 / (mu_a + disp_a * mu_a^2)
        jac <- c(
            list(e[active, , drop = FALSE]),
            lapply(seq_len(n_coef), function(k) {
                auto_a * matrix(design[, k], n_active, ncol(y), byrow = TRUE)
            })
        )
        info <- .crossWeighted(jac, w)
        resid <- w * (y_a - mu_a)
        score <- vapply(jac, function(j) rowSums(j * resid), numeric(n_active))
        step <- .batchSolve(info, matrix(score, n_active))

        # Step halving to ensure the log-likelihood does not decrease
        scale <- rep(1, n_active)
        todo <- rep(TRUE, n_active)
        new_a <- a_a
        new_beta <- beta_a
        new_ll <- ll_a
        new_mu <- mu_a
        new_auto <- auto_a
        for (half in seq_len(10L)) {
            cand_a <- pmax(a_a + scale * step[, 1], 0)
            cand_beta <- pmax(beta_a + scale * step[, -1, drop = FALSE], -30)
            cand_m <- mean_fn(cand_a, cand_beta, active)
            cand_ll <- .nbLogLik(y_a, cand_m$mu, disp_a)
            accept <- todo & cand_ll >= ll_a - 1e-10
            new_a[accept] <- cand_a[accept]
            new_beta[accept, ] <- cand_beta[accept, ]
            new_ll[accept] <- cand_ll[accept]
            new_mu[accept, ] <- cand_m$mu[accept, ]
            new_auto[accept, ] <- cand_m$auto[accept, ]
            todo <- todo & !accept
            if (!any(todo)) {
                break
            }
            scale[todo] <- scale[todo] / 2
        }

        a[active] <- new_a
        beta[active, ] <- new_beta
        ll[active] <- new_ll
        m$mu[active, ] <- new_mu
        m$auto[active, ] <- new_auto
        active <- active[abs(new_ll - ll_a) >= 1e-8]
        if (length(active) == 0L) {
            break
        }
    }

    # The single-component fits are limits of the full model
    use_rt <- rt_only$loglik > ll
    a[use_rt] <- rt_only$a[use_rt]
    beta[use_rt, ] <- -30
    m$mu[use_rt, ] <- rt_only$mu[use_rt, ]
    ll[use_rt] <- rt_only$loglik[use_rt]

    use_auto <- auto_only$loglik > ll
    a[use_auto] <- 0
    beta[use_auto, ] <- auto_only$beta[use_auto, ]
    m$mu[use_auto, ] <- auto_only$mu[use_auto, ]
    ll[use_auto] <- auto_only$loglik[use_auto]

    list(a = a, beta = beta, mu = m$mu, loglik = ll)
}


#' Weighted cross products of a list of matrices for every row
#'
#' @param mats List of q matrices with the same dimensions
#' @param w Matrix of weights with the same dimensions
#'
#' @return Array with dimensions nrow x q x q where element \code{[i, u, v]} is
#' \code{sum_j w[i, j] * mats[[u]][i, j] * mats[[v]][i, j]}
#' @keywords internal
.crossWeighted <- function(mats, w) {
    q <- length(mats)
    out <- array(0, c(nrow(w), q, q))
    for (u in seq_len(q)) {
        for (v in seq_len(u)) {
            out[, u, v] <- out[, v, u] <- rowSums(w * mats[[u]] * mats[[v]])
        }
    }

    out
}


#' Solve many small symmetric positive definite systems
#'
#' Solves A_i x_i = b_i for every row i using a Cholesky decomposition,
#' vectorized over rows. A small ridge is added to the diagonal for stability.
#'
#' @param A Array with dimensions n x q x q
#' @param b Matrix with dimensions n x q
#'
#' @return Matrix with dimensions n x q
#' @keywords internal
.batchSolve <- function(A, b) {
    n <- dim(A)[1]
    q <- dim(A)[2]
    ridge <- 1e-10 * pmax(apply(A, 1, function(m) max(diag(m))), 1)
    L <- array(0, c(n, q, q))
    for (j in seq_len(q)) {
        prev <- seq_len(j - 1L)
        d <- A[, j, j] + ridge
        if (j > 1L) {
            d <- d - rowSums(matrix(L[, j, prev], n)^2)
        }
        L[, j, j] <- sqrt(pmax(d, 1e-12))
        for (i in seq_len(q)[-seq_len(j)]) {
            s <- A[, i, j]
            if (j > 1L) {
                s <- s -
                    rowSums(matrix(L[, i, prev], n) * matrix(L[, j, prev], n))
            }
            L[, i, j] <- s / L[, j, j]
        }
    }

    z <- matrix(0, n, q)
    for (i in seq_len(q)) {
        s <- b[, i]
        if (i > 1L) {
            prev <- seq_len(i - 1L)
            s <- s - rowSums(matrix(L[, i, prev], n) * matrix(z[, prev], n))
        }
        z[, i] <- s / L[, i, i]
    }
    x <- matrix(0, n, q)
    for (i in rev(seq_len(q))) {
        s <- z[, i]
        if (i < q) {
            nxt <- seq(i + 1L, q)
            s <- s - rowSums(matrix(L[, nxt, i], n) * matrix(x[, nxt], n))
        }
        x[, i] <- s / L[, i, i]
    }

    x
}



#' P-values for a likelihood ratio test with parameters on the boundary
#'
#' @param stat Likelihood ratio statistics
#' @param df Number of parameters tested
#'
#' @return p-values from a binomial mixture of chi-squared distributions with 0
#' to df degrees of freedom
#' @keywords internal
.chiBarSquare <- function(stat, df) {
    stat <- pmax(stat, 0)
    weights <- stats::dbinom(0:df, df, 0.5)
    p <- vapply(
        seq_len(df),
        function(k) {
            weights[k + 1L] * stats::pchisq(stat, k, lower.tail = FALSE)
        },
        numeric(length(stat))
    )
    p <- matrix(p, length(stat))
    ifelse(stat > 1e-8, rowSums(p), 1)
}


#' Moment estimates of negative binomial dispersions
#'
#' @param y Matrix of observed counts
#' @param mu Matrix of fitted means
#' @param n_params Number of fitted parameters per row
#'
#' @return List with per_te, the moment estimate for each row where
#' Var(y) = mu + dispersion * mu^2 (floored at 0), and common, the median of
#' per_te over rows with a mean fitted count of at least 1. If there are fewer
#' than 10 such rows, common is 0.1, with a warning.
#' @keywords internal
.momentDispersion <- function(y, mu, n_params) {
    n <- ncol(y)
    per_te <- (rowSums((y - mu)^2) * n / max(n - n_params, 1) - rowSums(mu)) /
        rowSums(mu^2)
    per_te <- pmax(per_te, 0)

    keep <- rowMeans(mu) >= 1
    if (sum(keep) < 10L) {
        warning(
            "Fewer than 10 TEs with enough counts to estimate the dispersion. ",
            "Using a dispersion of 0.1."
        )
        return(list(per_te = rep(0.1, nrow(y)), common = 0.1))
    }

    list(per_te = per_te, common = max(stats::median(per_te[keep]), 1e-4))
}


#' Negative binomial log-likelihood summed over the columns of each row
#'
#' Uses the gamma function form so that non-integer counts are allowed.
#'
#' @param y Matrix of observed counts
#' @param mu Matrix of means
#' @param dispersion Negative binomial dispersion, a scalar or one per row
#'
#' @return Numeric vector of log-likelihoods
#' @keywords internal
.nbLogLik <- function(y, mu, dispersion) {
    size <- 1 / dispersion
    ll <- lgamma(y + size) -
        lgamma(size) -
        lgamma(y + 1) +
        size * log(size / (size + mu)) +
        y * log(mu / (size + mu))

    rowSums(ll)
}


#' Find TE loci downstream of the 3' end of hosts
#'
#' @param te GRanges of TE loci
#' @param span GRanges of host spans
#' @param downstream Maximum distance in bp downstream of the host 3' end
#' @param ignore.strand Pair TE loci with hosts on either strand?
#'
#' @return data.frame with columns locus, host, position, and distance
#' @keywords internal
.downstreamPairs <- function(te, span, downstream, ignore.strand = FALSE) {
    # flank() warns about out-of-bound ranges past chromosome ends, which
    # trim() then clips
    region <- suppressWarnings(GenomicRanges::trim(
        GenomicRanges::flank(span, width = downstream, start = FALSE)
    ))
    hits <- GenomicRanges::findOverlaps(
        te,
        region,
        type = "within",
        ignore.strand = ignore.strand
    )
    locus <- S4Vectors::queryHits(hits)
    host <- S4Vectors::subjectHits(hits)

    data.frame(
        locus = locus,
        host = host,
        position = rep("downstream", length(hits)),
        distance = GenomicRanges::distance(
            te[locus],
            span[host],
            ignore.strand = ignore.strand
        )
    )
}


#' Row-wise correlation between two matrices of the same dimensions
#'
#' @param x,y Numeric matrices
#' @param method One of "spearman" or "pearson"
#'
#' @return Numeric vector of correlations, NA where a row has zero variance
#' @keywords internal
.rowCor <- function(x, y, method = c("spearman", "pearson")) {
    method <- match.arg(method)
    if (nrow(x) == 0L) {
        return(numeric())
    }
    if (method == "spearman") {
        x <- matrix(t(apply(x, 1, rank)), nrow = nrow(x))
        y <- matrix(t(apply(y, 1, rank)), nrow = nrow(y))
    }
    x <- x - rowMeans(x)
    y <- y - rowMeans(y)
    r <- rowSums(x * y) / sqrt(rowSums(x^2) * rowSums(y^2))
    r[!is.finite(r)] <- NA_real_

    return(r)
}


#' Unlist a GRangesList naming each range by its list element
#'
#' \code{unlist()} combines outer and inner names (e.g. "hash.hash") when the
#' ranges themselves are named, as they are in rowData created by older
#' versions of \code{createAnnotation()}.
#'
#' @param x GRangesList
#'
#' @return GRanges named by the names of \code{x}
#' @keywords internal
.unlistRanges <- function(x) {
    gr <- unlist(x, use.names = FALSE)
    names(gr) <- rep(names(x), lengths(x))

    gr
}
