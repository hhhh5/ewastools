#' Dye-bias correction and beta-values
#'
#' @description \code{correct_dye_bias()} corrects the dye bias between the red and green color
#' channels. Two methods are supported:
#' \itemize{
#'   \item \code{"affine"} (default): common-reference two-point affine rescaling (\code{anchor},
#'     default \code{c(0.50, 0.85)}). For each sample and color channel, estimates a lower (offset)
#'     anchor from the out-of-band intensities (\code{oobG}/\code{oobR} at quantile \code{anchor[1]})
#'     and an upper (gain) anchor from the pooled Type I in-band intensities (at quantile
#'     \code{anchor[2]}), then affinely maps both channels onto common target anchors \code{ref}
#'     (by default the across-sample median Green anchors). This corrects within-sample dye bias
#'     and cross-sample offset/gain drift simultaneously without explicit background subtraction.
#'   \item \code{"RELIC"}: an improved version of RELIC using a robust Theil-Sen estimator to
#'     regress the log-intensities of the red on those of the green normalization control probes
#'     (\code{NORM_A}/\code{NORM_T} vs. \code{NORM_G}/\code{NORM_C}).
#' }
#'
#' \code{beta_values()} converts the methylated (M) and unmethylated (U) intensities into
#' beta-values (M / (M + U)). Intensities below 1 are set to 1 before the conversion.
#'
#' @author Jonathan Heiss
#' @name Preprocessing
#' @rdname Preprocessing
#' @param raw Output of \code{\link{read_idats}}.
#' @param method Character string selecting the dye-bias correction method: \code{"affine"}
#'   (default) or \code{"RELIC"}.
#' @param ref Optional numeric vector of length 2 (\code{c(lo, hi)} with \code{0 <= lo < hi})
#'   specifying fixed target reference anchors for \code{method = "affine"}. If \code{NULL}
#'   (default), the across-sample median Green anchors are used. Useful for chunked processing
#'   of large cohorts or projecting new samples onto a training cohort's reference
#'   (\code{train$dye_bias_ref}). Ignored with a warning when \code{method = "RELIC"}.
#' @param ... Additional arguments passed to the selected method (e.g., \code{anchor} for
#'   \code{method = "affine"}).
#'
#' @return \code{correct_dye_bias} returns a modified \code{raw} list object with dye-bias corrected
#'   intensities in \code{M}, \code{U}, and the out-of-band signals. When \code{method = "affine"},
#'   the target reference anchors used are recorded in \code{raw$dye_bias_ref} (a named numeric
#'   vector \code{c(lo = ..., hi = ...)}).
#' @return \code{beta_values} returns a matrix of beta-values with probe IDs as row names and
#'   sample IDs as column names. If the data was imported with \code{on_disk = TRUE}, an \code{ff}
#'   object is returned instead. In this case, it is recommended to transpose the returned ff object
#'   for fast row-based access.
#'
#' @note On the \code{MOUSE} BeadChip, the \code{NORM_A}/\code{NORM_G}/\code{NORM_C}/\code{NORM_T}
#'   control probes target human (\code{HSA}) sequences and produce background-level signal on mouse
#'   DNA. \code{correct_dye_bias(..., method = "RELIC")} emits a warning for \code{MOUSE} data;
#'   \code{method = "affine"} uses Type I probes directly and does not depend on human normalization
#'   control probes.
#'
#'   On \code{EPICv2}, \code{MSA}, and \code{MOUSE} arrays, \code{beta_values()} intentionally
#'   retains full probe-design identifiers (\code{ilmn_id}) rather than collapsing replicate probes
#'   targeting the same CpG locus. Probes of different designs interrogating the same locus are
#'   valuable in downstream EWAS for distinguishing genuine associations from probe-specific
#'   artifacts such as off-target hybridization.
#'
#' @references{Xu Z, Langie SA, De Boever P, Taylor JA, Niu L. RELIC: a novel dye-bias correction method for Illumina Methylation BeadChip. BMC Genomics. 2017 Jan 3;18(1):4.}
#'
#' @examples
#' \dontrun{
#' beta = read_idats("9976861004_R01C01") |>
#'   correct_dye_bias() |>
#'   beta_values()
#' }
#'
NULL

#' @rdname Preprocessing
#' @export
#' 
correct_dye_bias <- function(raw, method = c("affine", "RELIC"), ref = NULL, ...)
{
   method = match.arg(method)

   if (method == "RELIC" && !is.null(ref)) {
      warning("Argument 'ref' is ignored when method = 'RELIC'.", call. = FALSE)
   }

   switch(
      method,
      affine = correct_dye_bias_affine(raw, ref = ref, ...),
      RELIC  = correct_dye_bias_relic(raw, ...)
   )
}

#' RELIC dye-bias correction using Theil-Sen regression on normalization control probes
#' @noRd
correct_dye_bias_relic <- function(raw)
{
   checkmate::assert_list(raw)
   checkmate::assert_names(names(raw), must.include = c("manifest", "M", "U", "controls", "ctrlG", "ctrlR"))

   if (identical(raw$platform, "MOUSE")) {
      warning("Normalization control probes on the MOUSE BeadChip target human (HSA) sequences and produce background-level signal on mouse DNA; RELIC dye-bias correction may be unreliable. Consider using method = 'affine'.",
              call. = FALSE)
   }

   i1g = raw$manifest[channel == "Grn" ,]
   i2  = raw$manifest[channel == "Both",]

   ## Normalization control probes.
   # These normalization controls are paired: G is paired with A, C is paired with T.
   # TODO: Check that the indices of the paired probes match.
   # Green channel intensities of NORM_G/NORM_C are corrected
   #  using the Red channel intensities of NORM_A/NORM_T as reference.
   Ai = raw$controls[group == "NORM_A"][order(name)]$index
   Ti = raw$controls[group == "NORM_T"][order(name)]$index
   Ci = raw$controls[group == "NORM_C"][order(name)]$index
   Gi = raw$controls[group == "NORM_G"][order(name)]$index

   J = ncol(raw$M)

   for(j in seq_len(J)){
      # Regress intensities in the red color channel on those in the green color channel.
      # In the next step, the green intensities are plugged into the learned function
      #  and adjusted towards the red intensities.
      # The relation is assumed to be linear on the log scale.
      x = log(raw$ctrlG[c(Gi, Ci), j])
      y = log(raw$ctrlR[c(Ai, Ti), j])

      # Filter out missing or infinite values
      keep = !is.na(y) & !is.na(x) & is.finite(x) & is.finite(y)
      x = x[keep]; y = y[keep]

      # Theil-Sen robust linear regression on log-transformed intensities
      m = mblm::mblm(y~x, repeated = FALSE)

      rescale = function(intensities) exp(stats::coef(m)[1] + log(intensities) * stats::coef(m)[2])

      # Adjust only green-channel intensities toward the red channel
      i = i2$index
      raw$M[i,j] = rescale(raw$M[i,j])

      i = i1g$index
      raw$M[i,j] = rescale(raw$M[i,j])
      raw$U[i,j] = rescale(raw$U[i,j])

      # Also adjust the out-of-band green signals (from Type I Red probes)
      raw$oobG$U[,j] = rescale(raw$oobG$U[,j])
      raw$oobG$M[,j] = rescale(raw$oobG$M[,j])
   }

   return(raw)
}

#' Dye-bias correction via common-reference 2-point affine rescaling
#'
#' Maps each sample's Green and Red intensity anchors affinely onto the across-sample
#' median Green anchors, aligning Red and Green within each sample while removing
#' cross-sample intensity and background drift without explicit background subtraction.
#' The lower anchor is estimated from out-of-band intensities (\code{oobG}/\code{oobR},
#' invariant to global methylation shifts such as cell-line mixtures), and the upper
#' anchor from pooled Type I in-band intensities. Unlike RELIC, this method relies
#' solely on Type I probes and works across all BeadChip platforms, including \code{MOUSE}.
#'
#' @param raw Output of \code{read_idats()}.
#' @param anchor Numeric vector of length 2 giving the quantile of out-of-band
#'   intensities for the lower anchor (\code{anchor[1]}) and the quantile of pooled
#'   Type I in-band intensities for the upper anchor (\code{anchor[2]}). Defaults to
#'   \code{c(0.50, 0.85)}.
#' @param ref Optional numeric vector of length 2 (\code{c(lo, hi)} with \code{0 <= lo < hi})
#'   giving fixed target reference anchors. If \code{NULL}, defaults to the across-sample
#'   median Green anchors.
#' @noRd
correct_dye_bias_affine = function(raw, anchor = c(0.50, 0.85), ref = NULL)
{
   checkmate::assert_list(raw)
   checkmate::assert_names(names(raw), must.include = c("manifest", "M", "U", "oobG", "oobR"))
   checkmate::assert_numeric(anchor, len = 2L, lower = 0, upper = 1, any.missing = FALSE)
   if (!is.null(ref)) {
      checkmate::assert_numeric(ref, len = 2L, lower = 0, finite = TRUE, any.missing = FALSE)
      if (ref[2] <= ref[1])
         stop("`ref[2]` must be strictly greater than `ref[1]`.", call. = FALSE)
   }

   # Partition probes by chemistry / color channel:
   # - Type I Red (i1r): both M and U beads are measured in the Red channel
   # - Type I Grn (i1g): both M and U beads are measured in the Green channel
   # - Type II   (i2):   M is measured in Green and U is measured in Red
   i1r = raw$manifest[channel == "Red",  index]
   i1g = raw$manifest[channel == "Grn",  index]
   i2  = raw$manifest[channel == "Both", index]

   J = ncol(raw$M)
   loG = hiG = loR = hiR = numeric(J)

   # Pass 1: estimate per-sample lower and upper intensity anchors for each color channel.
   # - Lower anchor (loG, loR): quantile anchor[1] (default 0.50, median) of out-of-band
   #   intensities (Type I Red beads read in Green; Type I Green beads read in Red). Because
   #   out-of-band probes do not fluoresce in the opposite channel, this anchor tracks true
   #   channel background/offset even in globally hypo-/hypermethylated samples or mixtures.
   # - Upper anchor (hiG, hiR): quantile anchor[2] (default 0.85) of pooled Type I in-band
   #   intensities c(M, U). Because M and U share the same channel for Type I probes, this
   #   upper anchor tracks channel signal gain while avoiding middle quantiles (affected by
   #   intermediate methylation shifts) and extreme tails (sensitive to outliers/saturation).
   for (j in seq_len(J)) {
      loG[j] = as.numeric(stats::quantile(c(raw$oobG$M[, j], raw$oobG$U[, j]), probs = anchor[1], na.rm = TRUE, names = FALSE))
      loR[j] = as.numeric(stats::quantile(c(raw$oobR$M[, j], raw$oobR$U[, j]), probs = anchor[1], na.rm = TRUE, names = FALSE))
      hiG[j] = as.numeric(stats::quantile(c(raw$M[i1g, j],   raw$U[i1g, j]),   probs = anchor[2], na.rm = TRUE, names = FALSE))
      hiR[j] = as.numeric(stats::quantile(c(raw$M[i1r, j],   raw$U[i1r, j]),   probs = anchor[2], na.rm = TRUE, names = FALSE))
   }

   # Common reference anchors across samples default to the median Green anchors (Green
   # typically has lower background than Red), or use the user-supplied `ref = c(lo, hi)`.
   # Mapping both channels of every sample to (ref_lo, ref_hi) corrects within-sample
   # Red/Green dye bias and cross-sample offset/scale drift simultaneously.
   # For J == 1 and ref == NULL, ref_lo == loG[1] and ref_hi == hiG[1], so Green is unchanged
   # and the transform reduces to a within-sample affine Red -> Green rescaling.
   if (is.null(ref)) {
      ref_lo = stats::median(loG, na.rm = TRUE)
      ref_hi = stats::median(hiG, na.rm = TRUE)
   } else {
      ref_lo = as.numeric(ref[1])
      ref_hi = as.numeric(ref[2])
   }

   # Pass 2: apply the sample- and channel-specific affine map [lo, hi] -> [ref_lo, ref_hi].
   for (j in seq_len(J)) {
      # Guard against degenerate/zero dynamic range with max(..., 1)
      sG = (ref_hi - ref_lo) / max(hiG[j] - loG[j], 1)
      sR = (ref_hi - ref_lo) / max(hiR[j] - loR[j], 1)

      # Floor transformed intensities at 1 (consistent with beta_values(); preserves NAs)
      fG = function(v) pmax(ref_lo + sG * (v - loG[j]), 1)
      fR = function(v) pmax(ref_lo + sR * (v - loR[j]), 1)

      # Type II probes (absent on 27K BeadChip, hence the length guard): M is Green, U is Red
      if (length(i2) > 0L) {
         raw$M[i2, j] = fG(raw$M[i2, j])
         raw$U[i2, j] = fR(raw$U[i2, j])
      }

      # Type I Green probes: both M and U are measured in Green
      raw$M[i1g, j] = fG(raw$M[i1g, j])
      raw$U[i1g, j] = fG(raw$U[i1g, j])

      # Type I Red probes: both M and U are measured in Red
      raw$M[i1r, j] = fR(raw$M[i1r, j])
      raw$U[i1r, j] = fR(raw$U[i1r, j])

      # Out-of-band signals follow their respective physical color channels
      raw$oobG$M[, j] = fG(raw$oobG$M[, j])
      raw$oobG$U[, j] = fG(raw$oobG$U[, j])
      raw$oobR$M[, j] = fR(raw$oobR$M[, j])
      raw$oobR$U[, j] = fR(raw$oobR$U[, j])
   }

   raw$dye_bias_ref = c(lo = ref_lo, hi = ref_hi)
   return(raw)
}

#' @rdname Preprocessing
#' @export
#'
beta_values = function(raw)
{
   checkmate::assert_list(raw)
   checkmate::assert_names(names(raw), must.include = c("manifest", "M", "U", "meta"))

   I = nrow(raw$M)
   J = ncol(raw$M)

   if (inherits(raw$M, "ff")) {
      meth = ff::ff(NA_real_, dim = c(I, J))
   } else {
      meth = matrix(NA_real_, nrow = I, ncol = J)
   }

   # Calculate beta = M / (M + U).
   # Floor intensity values at 1 to prevent division by zero
   for (j in seq_len(J)) {
      Uj = raw$U[, j]; Uj[Uj < 1] = 1
      Mj = raw$M[, j]; Mj[Mj < 1] = 1
      meth[, j] = Mj / (Uj + Mj)
   }
     
   rownames(meth) = as.character(raw$manifest$ilmn_id)
   colnames(meth) = raw$meta$sample_id

   return(meth)
}

#' Match probe IDs between a query list and matrix row names
#' 
#' @description This function parses legacy and EPICv2-style probe ID formats to find matching
#' indices in the dataset. It supports mapping legacy probe IDs to EPICv2/MSA/MOUSE data.
#' 
#' @param query Character vector of probe IDs to look up.
#' @param rownames Character vector of row names (probe IDs) of the target matrix.
#' 
#' @return An integer vector of the matching indices of \code{query} in \code{rownames}.
#' @noRd
find_matching_rows = function(query, rownames)
{
   # Regex for legacy Illumina probe formats (cg/rs/ch followed by numbers)
   legacy_regex = stringr::regex("^cg\\d{8,8}$|^rs\\d+$|^ch\\.\\w+\\.\\d+[FR]$")
   # Regex for EPICv2/MSA/MOUSE probe formats (containing strand and replicate tags like _BC11)
   epicv2_regex = stringr::regex("^(?:cg|ch|rs|nv|mu|rp).*_[TB][CO]\\d+$")

   if (all(stringr::str_detect(query, pattern = legacy_regex))) {
      query_type = "legacy"
   } else if (all(stringr::str_detect(query, pattern = epicv2_regex))) {
      query_type = "epicv2"
   } else {
      stop("Query is (partly) invalid!")
   }

   if (all(stringr::str_detect(rownames, pattern = legacy_regex))) {
      row_type = "legacy"
   } else if (all(stringr::str_detect(rownames, pattern = epicv2_regex))) {
      row_type = "epicv2"
   } else {
      stop("(Some) row names are invalid!")
   }

   if (query_type == row_type) {
      # Directly match if formats are identical
      return(match(query, rownames))
   } else if (query_type == "legacy" & row_type == "epicv2") {
      # Strip strand/design/replicate suffix (e.g. `_BC11`) from row names to match legacy `probe_id`
      # (`match()` returns the first matching replicate in manifest order)
      base_rownames = sub("_[TB][CO]\\d+$", "", rownames)
      return(match(query, base_rownames))
   } else if (query_type == "epicv2" & row_type == "legacy") {
      stop("Query contains EPICv2 probe IDs but dataset is of legacy type")
   } else {
      stop("This should be a dead branch")
   }
}
