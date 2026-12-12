#' Infer the sex of sample donors
#'
#' \code{check_sex()} computes the normalized average total intensities of probes targeting the
#' X and Y chromosomes. \code{predict_sex()} uses these values and the recorded sex of the samples
#' to predict the sex of each sample, which allows to identify mislabeled samples.
#'
#' \code{check_sex()} should be applied to dye-bias corrected intensities (see \code{\link{correct_dye_bias}})
#' but \strong{before} masking undetected probes with \code{\link{mask}},
#' as masking would remove many of the Y chromosome probes.
#'
#' \code{predict_sex()} determines cutoffs for the X and Y chromosome intensities as the
#' Hodges-Lehmann estimators of the midpoint between recorded male and female samples.
#' Samples with low X and high Y intensities are predicted as male,
#' samples with high X and low Y intensities are predicted as female.
#'
#' @rdname check_sex
#' @param raw Output of \code{\link{read_idats}}.
#' @return \code{check_sex} returns a list containing two numeric vectors:
#' \item{X}{Normalized average total intensities of probes targeting the X chromosome.}
#' \item{Y}{Normalized average total intensities of probes targeting the Y chromosome.}
#' @examples
#' # Predict sex from normalized X and Y chromosome intensities
#' X = c(0.55, 0.57, 0.56, 1.02, 1.05, 1.03)
#' Y = c(1.10, 1.08, 1.12, 0.15, 0.12, 0.14)
#' predict_sex(X, Y, male = 1:3, female = 4:6)
#'
#' \dontrun{
#' raw = read_idats("9976861004_R01C01") |> correct_dye_bias()
#' xy  = check_sex(raw)
#' }
#' @export
check_sex = function(raw) {
   
   checkmate::assert_list(raw)
   checkmate::assert_names(names(raw), must.include = c("M", "U", "manifest"))

   with(raw, {

      # Select allosomal (X and Y chromosome) and autosomal probes from manifest
      i_chrX = manifest[ forcats::fct_match(chr,   "chrX"),         index]
      i_chrY = manifest[ forcats::fct_match(chr,   "chrY"),         index]
      i_auto = manifest[!forcats::fct_match(chr, c("chrX","chrY")), index]

      J = ncol(M)
      chrX = numeric(J)
      chrY = numeric(J)
      auto = numeric(J)

      # Calculate mean total intensity (M + U) for X, Y, and autosomes per sample
      for (j in seq_len(J)) {
         chrX[j] = mean(M[i_chrX, j] + U[i_chrX, j], na.rm = TRUE)
         chrY[j] = mean(M[i_chrY, j] + U[i_chrY, j], na.rm = TRUE)
         auto[j] = mean(M[i_auto, j] + U[i_auto, j], na.rm = TRUE)
      }

      # Normalize allosomal intensities
      chrX = chrX / auto
      chrY = chrY / auto

      return(list(X = chrX, Y = chrY))
   })
}

#' @rdname check_sex
#' @param X,Y Normalized X and Y chromosome intensities as returned by \code{check_sex()}.
#' @param male,female Indices of male and female samples.
#' @return \code{predict_sex} returns a factor with levels "m" (male) and "f" (female).
#'   Samples that cannot be determined conclusively are assigned \code{NA}.
#' @export
predict_sex = function(X, Y, male, female){

   checkmate::assert_numeric(X, min.len = 1)
   checkmate::assert_numeric(Y, len = length(X))

   # Compute the robust Hodges-Lehmann estimator to determine the midpoint of X chromosome intensities
   # between known male and female samples.
   cutX = outer(X[male], X[female], "+")
   cutX = median(cutX) / 2

   # Likewise, compute the robust Hodges-Lehmann estimator for Y chromosome intensities
   cutY = outer(Y[male], Y[female], "+")
   cutY = median(cutY) / 2

   # Prediction is based on the quadrant (cutX/cutY) in which a sample falls.
   # Samples in the upper right (high X, high Y) and lower left (low X, low Y) quadrants 
   # are assigned NA (e.g. could represent Klinefelter syndrome, Turner syndrome, or failed assays).
   prediction = rep(NA, times = length(X))
   prediction[X >= cutX & Y <= cutY] =  "f"
   prediction[X <= cutX & Y >= cutY] =  "m"
   factor(prediction, levels=c("m", "f"), labels=c("m", "f"))
}