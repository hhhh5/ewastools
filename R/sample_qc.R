#' Per-sample quality control summary
#'
#' Computes a one-row-per-sample \code{\link[tibble]{tibble}} summarizing Illumina
#' BeadArray control metrics, sex-chromosome intensities, signal and background levels,
#' probe missingness / detection failure rates, and SNP outlier log2 odds.
#'
#' For best results, call \code{sample_qc()} after \code{\link{detectionP}} and
#' \code{\link{correct_dye_bias}} but \strong{before} \code{\link{mask}}, so that
#' \code{n_undetected} is populated while Y-chromosome intensities (\code{X}, \code{Y})
#' remain unmasked.
#'
#' @param raw Output of \code{\link{read_idats}} (optionally after \code{\link{detectionP}}
#'   and/or \code{\link{correct_dye_bias}}).
#' @param FFPE Logical. Passed to \code{\link{control_metrics}}; set to \code{TRUE} if the
#'   FFPE DNA restoration kit was used.
#' @param detP_threshold Numeric threshold used to compute \code{n_undetected} when
#'   \code{raw$detP} is present. Must be on the same scale as \code{raw$detP} (default
#'   \code{0.01} for \code{\link{detectionP}}; use e.g. \code{-2} for \code{\link{detectionP.neg}}).
#'
#' @return A \code{\link[tibble]{tibble}} with one row per sample containing:
#' \item{sample_id, date, time, barcode, position}{Sample metadata from \code{raw$meta}.}
#' \item{ctrl_fail}{Logical; \code{TRUE} if any Illumina control metric falls below its
#'   recommended threshold (see \code{\link{sample_failure}}).}
#' \item{ctrl_metrics}{List-column of \code{\link[tibble]{tibble}}s (one per sample) with
#'   columns \code{metric}, \code{value}, \code{threshold}, and \code{fail} for all Illumina
#'   control metrics evaluated by \code{\link{control_metrics}}.}
#' \item{X, Y}{Normalized average total intensities of X and Y chromosome probes
#'   (see \code{\link{check_sex}}).}
#' \item{median_M, median_U}{Median methylated and unmethylated probe intensities per sample.}
#' \item{bkg_G, bkg_R}{Median out-of-band background intensities (\code{oobG}, \code{oobR})
#'   per sample.}
#' \item{na_rate}{Fraction of probes with missing (\code{NA}) intensity in \code{M} or \code{U}.}
#' \item{n_undetected}{Number of evaluated probes with \code{detP > detP_threshold}, or
#'   \code{NA} if \code{raw$detP} is not present.}
#' \item{snp_outlier}{Average log2 odds of SNP probes being outliers, computed with
#'   predefined parameters via \code{\link{call_genotypes}} (\code{learn = FALSE}) and
#'   \code{\link{snp_outliers}}. Values above \code{-4} suggest sample contamination or
#'   assay failure. \code{NA_real_} if the platform has no SNP probes.}
#'
#' @seealso \code{\link{control_metrics}}, \code{\link{check_sex}}, \code{\link{predict_sex}},
#'   \code{\link{detectionP}}, \code{\link{call_genotypes}}, \code{\link{snp_outliers}}
#' @examples
#' \dontrun{
#' raw = read_idats(c("sample1", "sample2")) |>
#'   detectionP() |>
#'   correct_dye_bias()
#' qc = sample_qc(raw)
#' }
#' @export
#'
sample_qc = function(raw, FFPE = FALSE, detP_threshold = 0.01)
{
   checkmate::assert_list(raw)
   checkmate::assert_names(
      names(raw),
      must.include = c("platform", "manifest", "M", "U", "controls", "ctrlG", "ctrlR", "oobG", "oobR", "meta")
   )
   checkmate::assert_flag(FFPE)
   checkmate::assert_number(detP_threshold, finite = TRUE)

   J = ncol(raw$M)

   # 1. Illumina BeadArray control metrics
   metrics = control_metrics(raw, FFPE = FFPE)
   ctrl_fail = sample_failure(metrics)
   metric_names = names(metrics)
   thresholds = unname(vapply(metrics, function(m) attr(m, "threshold"), numeric(1)))
   val_mat = vapply(metrics, as.numeric, numeric(J))
   if (!is.matrix(val_mat)) {
      val_mat = matrix(val_mat, nrow = 1L, dimnames = list(NULL, metric_names))
   }
   ctrl_metrics = lapply(seq_len(J), function(j) {
      vals = unname(val_mat[j, ])
      tibble::tibble(
         metric    = metric_names,
         value     = vals,
         threshold = thresholds,
         fail      = !is.na(vals) & vals < thresholds
      )
   })

   # 2. Sex chromosome normalized intensities
   sex = check_sex(raw)

   # 3. Per-sample intensity, background, missingness, detection failure, and SNP beta summaries.
   # Read one column at a time so on_disk = TRUE (ff) objects stay memory-efficient.
   median_M = numeric(J)
   median_U = numeric(J)
   bkg_G    = numeric(J)
   bkg_R    = numeric(J)
   na_rate  = numeric(J)

   has_detP = !is.null(raw$detP)
   n_undetected = rep(NA_integer_, J)
   warned_log10 = FALSE

   i_snp = raw$manifest$index[which(raw$manifest$probe_type == "rs")]
   snps = if (length(i_snp) > 0L) matrix(NA_real_, nrow = length(i_snp), ncol = J) else NULL

   for (j in seq_len(J)) {
      m_col = raw$M[, j]
      u_col = raw$U[, j]

      median_M[j] = stats::median(m_col, na.rm = TRUE)
      median_U[j] = stats::median(u_col, na.rm = TRUE)
      na_rate[j]  = mean(is.na(m_col) | is.na(u_col))

      bkg_G[j] = stats::median(c(raw$oobG$M[, j], raw$oobG$U[, j]), na.rm = TRUE)
      bkg_R[j] = stats::median(c(raw$oobR$M[, j], raw$oobR$U[, j]), na.rm = TRUE)

      if (!is.null(snps)) {
         m_s = pmax(m_col[i_snp], 1)
         u_s = pmax(u_col[i_snp], 1)
         snps[, j] = m_s / (m_s + u_s)
      }

      if (has_detP) {
         dp = raw$detP[, j]
         if (!all(is.na(dp))) {
            if (!warned_log10 && detP_threshold > 0 && max(dp, na.rm = TRUE) <= 0) {
               warning(
                  "raw$detP appears to be on the log10 scale (all values <= 0), but detP_threshold > 0. ",
                  "Pass a log10 threshold such as detP_threshold = -2.",
                  call. = FALSE
               )
               warned_log10 = TRUE
            }
            n_undetected[j] = sum(dp > detP_threshold, na.rm = TRUE)
         }
      }
   }

   # 4. SNP outlier score (average log2 odds of being an outlier)
   snp_outlier = rep(NA_real_, J)
   if (!is.null(snps) && any(!is.na(snps))) {
      snp_outlier = unname(snp_outliers(call_genotypes(snps, learn = FALSE)))
      snp_outlier[is.nan(snp_outlier)] = NA_real_
   }

   dplyr::bind_cols(
      tibble::as_tibble(raw$meta),
      tibble::tibble(
         ctrl_fail      = ctrl_fail,
         ctrl_metrics   = ctrl_metrics,
         X              = sex$X,
         Y              = sex$Y,
         median_M       = median_M,
         median_U       = median_U,
         bkg_G          = bkg_G,
         bkg_R          = bkg_R,
         na_rate        = na_rate,
         n_undetected   = n_undetected,
         snp_outlier    = snp_outlier
      )
   )
}
