#' @title vcf_filter_group_missingness
#'
#' @description
#' Remove loci above a missingness threshold within groups from a VCFArrow
#' object
#'
#' @author Tomas Hrbek December 2026
#'
#' @param vcf_arrow -> VCFArrow object
#' @param threshold -> decimal missingness threshold per group, default 0.1;
#'   a single value for all groups, or a vector named by group, where groups
#'   not named get the default 0.1 (numeric)
#' @param min_groups -> minimum number of groups in which a locus must pass
#'   the threshold, default all groups (integer)
#' @param verbose -> flag to report total % missing data after filtering,
#'   default TRUE (Boolean)
#'
#' @return subsetted VCFArrow object
#'
#' @details
#' This function removes loci with too much missing data within groups from a
#' VCFArrow object, returning a new VCFArrow object. Unlike
#' vcf_filter_missingness(), which measures missingness over all samples
#' together, it measures missingness separately in each group (set with
#' set_vcf_groups()): the proportion of the group's genotypes at the locus
#' that are missing. A locus passes in a group if this proportion is at or
#' below the group's threshold, and it is kept if it passes in at least
#' `min_groups` groups. With the default, every group must pass, so a locus
#' well genotyped overall but missing in one group is removed.
#'
#' `threshold` is either one value for every group or a vector named by
#' group, e.g. `c(GS = 0.2, OG = 0.5)`; groups it does not name get the
#' default threshold, 0.1, and a message lists them.
#' A group without any genotype row at a locus counts as entirely missing.
#'
#' Every sample must have a group. With verbose = TRUE, the number of
#' retained variants and the final % missing data (missing genotypes over the
#' retained variants and samples) are reported.
#'
#' @examples
#' f <- system.file("extdata", "vaillantii_discosnp_sub.vcf.gz",
#'                  package = "VCFArrow")
#' vcf <- read_vcf(f) |> set_vcf_groups(dirname(f))
#' vcf_filter_group_missingness(vcf, threshold = 0.2)
#' vcf_filter_group_missingness(vcf, threshold = 0.2, min_groups = 3)
#' vcf_filter_group_missingness(vcf, threshold = c(GS = 0.2, OG = 0.5))
#'
#' @export
#'

vcf_filter_group_missingness <- function(vcf_arrow, threshold = 0.1,
                                         min_groups = NULL, verbose = TRUE) {

  if (!inherits(vcf_arrow, "VCFArrow"))
    cli::cli_abort("Expecting a VCFArrow object")

  groups <- vcf_arrow@groups
  if (length(groups) != length(vcf_arrow@samples) || anyNA(groups))
    cli::cli_abort("Some samples are not assigned to groups - use set_vcf_groups()")
  grp_names <- unique(groups)
  n_grp <- length(grp_names)

  # threshold: one value for all groups, or values named by group (the
  # groups not named get the default threshold)
  if (!is.numeric(threshold) || anyNA(threshold) || any(threshold < 0 | threshold > 1))
    cli::cli_abort("{.arg threshold} must be between 0 and 1")
  if (length(threshold) == 1L && is.null(names(threshold))) {
    thr <- rep(threshold, n_grp)
  } else {
    if (is.null(names(threshold)))
      cli::cli_abort("{.arg threshold} must be one value or a vector named by group")
    if (anyDuplicated(names(threshold)) || any(names(threshold) == ""))
      cli::cli_abort("Each value of {.arg threshold} must be named by a different group")
    unknown <- setdiff(names(threshold), grp_names)
    if (length(unknown))
      cli::cli_abort("Unknown group{?s} in {.arg threshold}: {.val {unknown}}")
    thr_default <- formals(vcf_filter_group_missingness)$threshold
    absent <- setdiff(grp_names, names(threshold))
    if (length(absent))
      cli::cli_alert_info(
        "{cli::qty(length(absent))}Group{?s} {.val {absent}} not named in \\
         {.arg threshold}: using the default threshold {thr_default}"
      )
    thr <- unname(threshold[grp_names])
    thr[is.na(thr)] <- thr_default
  }

  if (is.null(min_groups)) min_groups <- n_grp
  if (!is.numeric(min_groups) || length(min_groups) != 1L || is.na(min_groups) ||
      min_groups < 1 || min_groups > n_grp || min_groups != round(min_groups))
    cli::cli_abort("{.arg min_groups} must be a whole number from 1 to {n_grp}")

  idx <- .vcf_filter_index(vcf_arrow)
  ffiles <- .get_sorted_feather_files(vcf_arrow@path)

  cli::cli_alert_info("Applying per-group locus missingness filter")

  shared <- c(idx[c("pos", "samples")],
              list(grp = match(groups, grp_names), n_grp = n_grp))
  parts <- .map_chunks(ffiles, .group_missingness_chunk, shared = shared,
                       label = "Scanning chunk")

  # per variant: number of groups passing, and totals for the report
  n_pass <- integer(idx$n_var)
  total_n <- integer(idx$n_var)
  miss_n <- integer(idx$n_var)
  for (g in seq_len(n_grp)) {
    n_g <- .merge_ranges(parts, paste0("n", g), integer(idx$n_var))
    m_g <- .merge_ranges(parts, paste0("m", g), integer(idx$n_var))
    p_g <- ifelse(n_g > 0L, m_g / n_g, 1)
    n_pass <- n_pass + (p_g <= thr[g])
    total_n <- total_n + n_g
    miss_n <- miss_n + m_g
  }

  keep_pos <- which(n_pass >= min_groups)
  keep <- vcf_arrow@variants$.row_id[keep_pos]

  if (length(keep) == 0L)
    cli::cli_abort(
      "All variants removed by vcf_filter_group_missingness() - check \\
       {.arg threshold} and {.arg min_groups}."
    )

  # apply filter using unified API
  vcf_arrow <- .vcf_filter_rows(vcf_arrow, keep)

  if (verbose) {
    # final % missing data, from the counts of the kept variants
    pct <- 100 * sum(as.numeric(miss_n[keep_pos])) / sum(as.numeric(total_n[keep_pos]))
    thr_txt <- if (length(unique(thr)) == 1L) thr[1L] else "per-group threshold"
    cli::cli_alert_info(
      "Retained {length(keep)} / {idx$n_var} variant{?s} \\
       (missingness <= {thr_txt} in >= {min_groups} of {n_grp} groups) | \\
       Missing data: {sprintf('%.2f', pct)}%"
    )
  }

  return(vcf_arrow)
}

# Per-chunk counts, for each group g, of genotypes ("n<g>") and of missing
# (a1 NA) genotypes ("m<g>") per variant
.group_missingness_chunk <- function(fpath, shared) {
  ch <- .read_live_chunk(fpath, "a1", shared)
  g <- shared$grp[ch$s]
  miss <- is.na(ch$a1)
  out <- list()
  for (k in seq_len(shared$n_grp)) {
    in_g <- g == k
    out[[paste0("n", k)]] <- .range_count(ch$pos[in_g])
    out[[paste0("m", k)]] <- .range_count(ch$pos[in_g & miss])
  }
  out
}
