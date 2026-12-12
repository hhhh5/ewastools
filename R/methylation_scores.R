#' Epigenetic scores and clocks
#'
#' @description Compute published DNA methylation scores and epigenetic clocks from a
#' matrix of beta-values.
#'
#' @rdname episcore
#' @param beta Matrix (or \code{ff} matrix) of beta-values with probe IDs as row names and
#'   samples as columns.
#' @param model Character string naming the model to compute. Supported models are:
#' \itemize{
#'   \item \code{"horvath2013"}: Multi-tissue epigenetic age (years; 353 CpGs) [1].
#'   \item \code{"hannum2013"}: Adult blood chronological age (years; 71 CpGs) [2].
#'   \item \code{"knight2016"}: Cord-blood gestational age (weeks; 148 CpGs) [3].
#'   \item \code{"bohlin2016"}: Cord-blood gestational age (days; 96 CpGs) [4].
#'   \item \code{"reese2017"}: Cord-blood maternal smoking score (26 CpGs) [5].
#'   \item \code{"horvath2018"}: Skin & blood epigenetic age (years; 391 CpGs) [6].
#'   \item \code{"phenoage2018"}: Phenotypic biological age (years; 513 CpGs) [7].
#'   \item \code{"zhang2019"}: Blood chronological age, Elastic Net (years; 514 CpGs;
#'     per-sample z-standardized betas) [8].
#'   \item \code{"lee2019"}: Placental gestational age, RPC (weeks; 1,125 CpGs) [9].
#'   \item \code{"dnamtl2019"}: Estimated leukocyte telomere length (kb; 140 CpGs) [10].
#'   \item \code{"pedbe2020"}: Pediatric buccal epigenetic age (years; 94 CpGs) [11].
#'   \item \code{"haftorn2021"}: Cord-blood EPIC gestational age (days; 176 CpGs) [12].
#' }
#'
#' @return A named numeric vector of calculated scores, one per sample (column of \code{beta}).
#'
#' @note While \code{ewastools} itself is dedicated to the public domain (CC0), bundled model
#'   coefficients are reproduced from their original open-access publications and remain subject
#'   to their respective citations and any underlying institutional patent terms for commercial
#'   diagnostic use.
#'
#' @references
#' [1] Horvath S. DNA methylation age of human tissues and cell types. Genome Biology. 2013;14:R115. DOI:10.1186/gb-2013-14-10-r115
#'
#' [2] Hannum G, et al. Genome-wide methylation profiles reveal quantitative views of human aging rates. Molecular Cell. 2013;49(2):359-67. DOI:10.1016/j.molcel.2012.10.016
#'
#' [3] Knight AK, et al. An epigenetic clock for gestational age at birth based on blood methylation data. Genome Biology. 2016;17:206. DOI:10.1186/s13059-016-1068-z
#'
#' [4] Bohlin J, et al. Prediction of gestational age based on genome-wide differentially methylated regions. Genome Biology. 2016;17:207. DOI:10.1186/s13059-016-1063-4
#'
#' [5] Reese SE, et al. DNA methylation score as a biomarker in newborns for sustained maternal smoking during pregnancy. Environmental Health Perspectives. 2017;125(4):760-6. DOI:10.1289/EHP333
#'
#' [6] Horvath S, et al. Epigenetic clock for skin and blood cells applied to Hutchinson Gilford Progeria Syndrome and ex vivo studies. Aging. 2018;10(7):1758-75. DOI:10.18632/aging.101508
#'
#' [7] Levine ME, et al. An epigenetic biomarker of aging for lifespan and healthspan. Aging. 2018;10(4):573-91. DOI:10.18632/aging.101414
#'
#' [8] Zhang Q, et al. Improved precision of epigenetic clock estimates across tissues and its implication for biological ageing. Genome Medicine. 2019;11:54. DOI:10.1186/s13073-019-0667-1
#'
#' [9] Lee Y, et al. Placental epigenetic clocks: estimating gestational age using placental DNA methylation levels. Aging. 2019;11(12):4238-53. DOI:10.18632/aging.102049
#'
#' [10] Lu AT, et al. DNA methylation-based estimator of telomere length. Aging. 2019;11(16):5895-923. DOI:10.18632/aging.102173
#'
#' [11] McEwen LM, et al. The PedBE clock accurately estimates DNA methylation age in pediatric buccal cells. PNAS. 2020;117(38):23329-35. DOI:10.1073/pnas.1820843116
#'
#' [12] Haftorn KL, et al. An EPIC predictor of gestational age and its application to newborns conceived by assisted reproductive technologies. Clinical Epigenetics. 2021;13:82. DOI:10.1186/s13148-021-01055-z
#'
#' @examples
#' # Compute a score on a small synthetic beta matrix using the reese2017 probes
#' csv = system.file("extdata", "reese2017.csv", package = "ewastools")
#' probes = data.table::fread(csv, skip = "probe_id")$probe_id[-1]
#' set.seed(1)
#' beta = matrix(runif(length(probes) * 2), nrow = length(probes), ncol = 2,
#'               dimnames = list(probes, c("sample1", "sample2")))
#' episcore(beta, "reese2017")
#'
#' @export
#'
episcore = function(beta, model) {

   checkmate::assert_string(model)

   spec = load_score_model(model)
   if (is.null(spec)) {
      stop(sprintf(
         "Unknown model '%s'. Supported models are: %s.",
         model, paste(EPISCORE_SPECS$model, collapse = ", ")
      ), call. = FALSE)
   }

   markers   = spec$markers
   intercept = spec$intercept
   n_total   = nrow(markers)

   i = find_matching_rows(markers$probe_id, rownames(beta))
   n_absent = sum(is.na(i))
   if (n_absent > 0L) {
      # Drop absent probes before indexing `beta` (`ff` matrices do not allow `NA` subscripts)
      markers = markers[!is.na(i)]
      i = i[!is.na(i)]
   }

   # If none of the model probes are present in `beta`, warn and return `NA` for every sample:
   # `ff` matrices cannot be indexed with `integer(0)`, and `colSums(..., na.rm = TRUE)`
   # on a 0-row matrix would otherwise evaluate to `0` and return the bare `intercept`.
   if (length(i) == 0L) {
      warning(sprintf(
         "On average, %.1f of %d probes (%.1f%%) for '%s' are missing per sample.",
         as.numeric(n_total), n_total, 100, model
      ), call. = FALSE)
      y = rep(NA_real_, ncol(beta))
      names(y) = colnames(beta)
      return(y)
   }

   sub_beta = beta[i, , drop = FALSE]
   na_per_sample = colSums(is.na(sub_beta))
   avg_missing = n_absent + mean(na_per_sample)
   if (avg_missing > 0) {
      warning(sprintf(
         "On average, %.1f of %d probes (%.1f%%) for '%s' are missing per sample.",
         avg_missing, n_total, 100 * avg_missing / n_total, model
      ), call. = FALSE)
   }

   all_missing = na_per_sample == nrow(sub_beta)

   if (isTRUE(spec$scale_sample)) {
      # Zhang (2019) standardizes each sample's beta-values across all probes before scoring.
      # Compute per-sample mean and SD one column at a time so on_disk = TRUE (ff) stays lean.
      J = ncol(beta)
      for (j in seq_len(J)) {
         col_vals = beta[, j]
         mu_j = mean(col_vals, na.rm = TRUE)
         sd_j = stats::sd(col_vals, na.rm = TRUE)
         if (is.na(sd_j) || sd_j == 0) {
            sub_beta[, j] = NA_real_
            all_missing[j] = TRUE
         } else {
            sub_beta[, j] = (sub_beta[, j] - mu_j) / sd_j
         }
      }
   }

   y = sub_beta * markers$coef
   y = colSums(y, na.rm = TRUE) + intercept

   # Samples with only `NA` values across matched probes should receive `NA`, not `intercept`
   y[all_missing] = NA_real_

   y = spec$transform(y)
   return(y)
}

# Declarative registry of supported episcore models.
# Each model's coefficients live in `inst/extdata/<model>.csv` with columns `probe_id,coef`,
# optional leading `#` provenance comments, and row 1 equal to `"(Intercept)"`.
EPISCORE_SPECS = tibble::tribble(
   ~model,         ~scale_sample, ~anti_trafo,
   "horvath2013",  FALSE,         TRUE,
   "hannum2013",   FALSE,         FALSE,
   "knight2016",   FALSE,         FALSE,
   "bohlin2016",   FALSE,         FALSE,
   "reese2017",    FALSE,         FALSE,
   "horvath2018",  FALSE,         TRUE,
   "phenoage2018", FALSE,         FALSE,
   "zhang2019",    TRUE,          FALSE,
   "lee2019",      FALSE,         FALSE,
   "dnamtl2019",   FALSE,         FALSE,
   "pedbe2020",    FALSE,         TRUE,
   "haftorn2021",  FALSE,         FALSE
)

# Inverse of Horvath's piecewise log/linear age transformation (used by horvath2013, horvath2018, pedbe2020)
horvath_anti_trafo = function(x, adult.age = 20) {
   ifelse(x < 0, (1 + adult.age) * exp(x) - 1, (1 + adult.age) * x + adult.age)
}

#' Load probe weights, intercept, scaling flag, and post-transformation for an episcore model
#' @noRd
load_score_model = function(model) {
   idx = match(model, EPISCORE_SPECS$model)
   if (is.na(idx)) return(NULL)

   csv_path = system.file("extdata", paste0(model, ".csv"), package = "ewastools")
   if (!nzchar(csv_path) || !file.exists(csv_path)) {
      stop(sprintf("Coefficient file for model '%s' not found.", model), call. = FALSE)
   }

   markers = fread(csv_path, skip = "probe_id", select = 1:2, col.names = c("probe_id", "coef"))
   stopifnot(markers$probe_id[1] == "(Intercept)")

   list(
      markers      = markers[-1],
      intercept    = markers$coef[1],
      scale_sample = EPISCORE_SPECS$scale_sample[idx],
      transform    = if (EPISCORE_SPECS$anti_trafo[idx]) horvath_anti_trafo else identity
   )
}
