test_that("detectionP, detectionP.neg, mask, eval_detP_cutoffs, correct_dye_bias, and beta_values work", {
  skip_if_not(dir.exists(testthat::test_path("testdata")), "Local demo IDAT files not present.")
  k450 = testthat::test_path("testdata/5640269011_R01C01")
  stopifnot(file.exists(paste0(k450, "_Grn.idat")))

  raw = read_idats(c(k450, k450), quiet = TRUE)

  # detectionP (linear scale)
  raw_p = detectionP(raw)
  expect_true("detP" %in% names(raw_p))
  expect_equal(dim(raw_p$detP), dim(raw$M))
  det_vals = raw_p$detP[!is.na(raw_p$detP)]
  expect_true(all(det_vals >= 0 & det_vals <= 1))

  # eval_detP_cutoffs with single male and single female (tests drop = FALSE)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_silent(eval_detP_cutoffs(raw_p, males = 1L, females = 2L))

  # detectionP.neg (log10 scale)
  raw_neg = detectionP.neg(raw)
  expect_equal(dim(raw_neg$detP), dim(raw$M))
  neg_vals = raw_neg$detP[!is.na(raw_neg$detP)]
  expect_true(all(neg_vals <= 0))

  # mask()
  raw_masked = mask(raw_p, 0.01)
  high_p = which(raw_p$detP[, 1] > 0.01)
  if (length(high_p) > 0) {
    expect_true(all(is.na(raw_masked$M[high_p, 1])))
    expect_true(all(is.na(raw_masked$U[high_p, 1])))
  }

  # correct_dye_bias() (default "affine") and beta_values()
  raw_corr = correct_dye_bias(raw)
  expect_named(raw_corr$dye_bias_ref, c("lo", "hi"))
  expect_true(raw_corr$dye_bias_ref["hi"] > raw_corr$dye_bias_ref["lo"])
  beta = beta_values(raw_corr)
  expect_true(is.matrix(beta))
  expect_equal(dim(beta), dim(raw$M))
  expect_equal(rownames(beta), as.character(raw$manifest$ilmn_id))
  expect_equal(colnames(beta), raw$meta$sample_id)
  b_vals = beta[!is.na(beta)]
  expect_true(all(b_vals > 0 & b_vals < 1))

  # Passing ref = train$dye_bias_ref reproduces full-cohort normalization on a single sample
  raw_one = drop_samples(raw, 2L)
  raw_one_proj = correct_dye_bias(raw_one, ref = raw_corr$dye_bias_ref)
  expect_equal(raw_one_proj$dye_bias_ref, raw_corr$dye_bias_ref)
  expect_equal(raw_one_proj$M[, 1], raw_corr$M[, 1])
  expect_equal(raw_one_proj$U[, 1], raw_corr$U[, 1])

  # Explicit custom ref maps both channels onto the specified target anchors
  raw_fixed = correct_dye_bias(raw_one, ref = c(400, 10000))
  expect_equal(raw_fixed$dye_bias_ref, c(lo = 400, hi = 10000))
  expect_equal(
    stats::median(c(raw_fixed$oobG$M[, 1], raw_fixed$oobG$U[, 1]), na.rm = TRUE),
    400, tolerance = 1e-6
  )
  expect_equal(
    stats::median(c(raw_fixed$oobR$M[, 1], raw_fixed$oobR$U[, 1]), na.rm = TRUE),
    400, tolerance = 1e-6
  )

  # Both dye-bias methods preserve masked NAs and produce valid betas
  for (m in c("affine", "RELIC")) {
    b_m = beta_values(correct_dye_bias(raw_masked, method = m))
    expect_equal(dim(b_m), dim(raw$M))
    expect_equal(unname(is.na(b_m)), is.na(raw_masked$M) | is.na(raw_masked$U))
    vals = b_m[!is.na(b_m)]
    expect_true(all(vals > 0 & vals < 1))
  }

  b_aff = beta_values(correct_dye_bias(raw_masked, method = "affine"))
  b_aff_custom = beta_values(correct_dye_bias(raw_masked, method = "affine", anchor = c(0.25, 0.90)))
  expect_equal(dim(b_aff_custom), dim(raw$M))
  expect_false(isTRUE(all.equal(b_aff, b_aff_custom)))

  expect_warning(correct_dye_bias(raw_one, method = "RELIC", ref = c(400, 10000)), "ignored")
  expect_error(correct_dye_bias(raw, method = "unknown"))
  expect_error(correct_dye_bias(raw, method = "affine", anchor = c(-0.1, 0.85)))
  expect_error(correct_dye_bias(raw_one, ref = c(500, 500)))
  expect_error(correct_dye_bias(raw_one, ref = c(1000, 500)))
  expect_error(correct_dye_bias(raw_one, ref = c(-10, 500)))
  expect_error(correct_dye_bias(raw_one, ref = c(400, NA)))
  expect_error(correct_dye_bias(raw_one, ref = 400))
})

test_that("check_sex computes normalized X and Y intensities", {
  skip_if_not(dir.exists(testthat::test_path("testdata")), "Local demo IDAT files not present.")
  k450 = testthat::test_path("testdata/5640269011_R01C01")
  stopifnot(file.exists(paste0(k450, "_Grn.idat")))

  raw = read_idats(k450, quiet = TRUE)
  xy = check_sex(raw)
  expect_named(xy, c("X", "Y"))
  expect_length(xy$X, 1)
  expect_length(xy$Y, 1)
})

test_that("predict_sex infers sex and flags outliers", {
  X = c(0.55, 0.57, 1.02, 1.05, 0.56, 1.03, 0.98)
  Y = c(1.10, 1.08, 0.15, 0.12, 1.12, 0.14, 0.95)
  pred = predict_sex(X, Y, male = 1:2, female = 3:4)

  expect_s3_class(pred, "factor")
  expect_equal(levels(pred), c("m", "f"))
  expect_equal(as.character(pred[1:6]), c("m", "m", "f", "f", "m", "f"))
  expect_true(is.na(pred[7]))
})

test_that("call_genotypes (learn = FALSE/TRUE), snp_outliers, and SNP donor agreement work", {
  set.seed(123)
  n_snps = 65

  draw_donor = function(n) {
    gt = sample(1:3, n, replace = TRUE)
    means = c(0.05, 0.50, 0.95)[gt]
    vals = stats::rnorm(n, mean = means, sd = 0.02)
    pmin(pmax(vals, 0.005), 0.995)
  }

  d1 = draw_donor(n_snps)
  d2 = draw_donor(n_snps)
  d3 = draw_donor(n_snps)
  contaminated = stats::runif(n_snps, min = 0.15, max = 0.85)

  snps = cbind(
    S1 = pmin(pmax(d1 + stats::rnorm(n_snps, 0, 0.005), 0.005), 0.995),
    S2 = pmin(pmax(d1 + stats::rnorm(n_snps, 0, 0.005), 0.005), 0.995),
    S3 = pmin(pmax(d2 + stats::rnorm(n_snps, 0, 0.005), 0.005), 0.995),
    S4 = pmin(pmax(d2 + stats::rnorm(n_snps, 0, 0.005), 0.005), 0.995),
    S5 = d3,
    S6 = contaminated
  )
  snps[1, 2] = NA_real_

  # Predefined parameters (learn = FALSE) and EM algorithm (learn = TRUE)
  gt_fixed = call_genotypes(snps, learn = FALSE)
  gt_em    = call_genotypes(snps, learn = TRUE, maxiter = 20)

  expect_null(gt_fixed$loglik)
  expect_true(length(gt_em$loglik) >= 2)
  expect_true(is.na(gt_em$outliers[1, 2]))
  expect_true(is.na(gt_em$gamma[[1]][1, 2]))

  gamma_sum = gt_fixed$gamma[[1]] + gt_fixed$gamma[[2]] + gt_fixed$gamma[[3]]
  expect_equal(gamma_sum[!is.na(gamma_sum)], rep(1, sum(!is.na(gamma_sum))), tolerance = 1e-8)

  # snp_outliers() flags contaminated sample S6
  out = snp_outliers(gt_fixed)
  expect_length(out, 6)
  expect_true(all(out[1:5] < -4))
  expect_true(out[[6]] > -4)

  # enumerate_sample_donors() and check_snp_agreement() on clean samples 1:5
  gt_clean = call_genotypes(snps[, 1:5], learn = FALSE)
  donors = enumerate_sample_donors(gt_clean)
  expect_equal(donors[1], donors[2])
  expect_equal(donors[3], donors[4])
  expect_false(donors[1] == donors[3])
  expect_false(donors[5] %in% donors[1:4])

  # No conflicts when donor labels match genotypes
  expect_null(check_snp_agreement(
    gt_clean,
    donor_ids = c("D1", "D1", "D2", "D2", "D3"),
    sample_ids = paste0("S", 1:5)
  ))

  # Conflicts detected with both character and integer sample_ids
  conflicts_chr = check_snp_agreement(
    gt_clean,
    donor_ids = c("D1", "D2", "D2", "D1", "D3"),
    sample_ids = paste0("S", 1:5)
  )
  conflicts_int = check_snp_agreement(
    gt_clean,
    donor_ids = c("D1", "D2", "D2", "D1", "D3"),
    sample_ids = 101:105
  )
  expect_type(conflicts_chr, "list")
  expect_length(conflicts_chr, 1)
  expect_equal(nrow(conflicts_chr[[1]]), nrow(conflicts_int[[1]]))
  expect_false(any(is.na(conflicts_int[[1]]$sample1)))
})

test_that("find_matching_rows and episcore edge cases work without IDAT files", {
  # Probe ID matching for legacy, EPICv2, MSA, and MOUSE styles
  expect_equal(
    ewastools:::find_matching_rows(
      c("cg00000029", "cg00000108"),
      c("cg00000108_TC21", "cg00000029_BC11", "mu00000001_BC11", "rp00000002_TC11")
    ),
    c(2L, 1L)
  )

  # Edge cases: unknown model errors; missing probes warn with combined absent+NA average
  tiny_beta = matrix(c(0.5, NA_real_, 0.3, NA_real_), nrow = 2, ncol = 2, byrow = TRUE,
                     dimnames = list(c("cg00000029", "cg02256631"), c("ok", "all_na")))
  expect_error(episcore(tiny_beta, "nonexistent_model"), "Unknown model")

  # 1 of 26 probes present in rownames (25 absent) + 1 NA in sample 2 => 25.5 of 26 missing on average
  expect_warning(
    sc_partial <- episcore(tiny_beta, "reese2017"),
    "On average, 25\\.5 of 26 probes"
  )
  expect_false(is.na(sc_partial[["ok"]]))
  expect_true(is.na(sc_partial[["all_na"]]))

  no_match_beta = tiny_beta[1, , drop = FALSE]
  expect_warning(
    sc_none <- episcore(no_match_beta, "horvath2013"),
    "On average, 353\\.0 of 353 probes"
  )
  expect_equal(unname(sc_none), c(NA_real_, NA_real_))
})

test_that("estimateLC and episcore work on real 450K beta values", {
  skip_if_not(dir.exists(testthat::test_path("testdata")), "Local demo IDAT files not present.")
  k450 = testthat::test_path("testdata/5640269011_R01C01")
  stopifnot(file.exists(paste0(k450, "_Grn.idat")))

  beta = read_idats(k450, quiet = TRUE) |> correct_dye_bias() |> beta_values()

  # Leukocyte deconvolution (unconstrained and constrained)
  lc_uncon = estimateLC(beta, ref = "Reinius", constrained = FALSE)
  lc_con   = estimateLC(beta, ref = "Reinius", constrained = TRUE)
  expect_s3_class(lc_uncon, "data.table")
  expect_equal(nrow(lc_uncon), 1)
  expect_true(all(unlist(lc_uncon[1]) >= -1e-10))
  expect_equal(sum(unlist(lc_con[1])), 1, tolerance = 1e-6)

  # All 12 episcore models return finite numeric scores
  all_models = c(
    "horvath2013", "hannum2013", "knight2016", "bohlin2016", "reese2017",
    "horvath2018", "phenoage2018", "zhang2019", "lee2019", "dnamtl2019",
    "pedbe2020", "haftorn2021"
  )
  for (mdl in all_models) {
    sc = suppressWarnings(episcore(beta, mdl))
    expect_type(sc, "double")
    expect_length(sc, 1)
    expect_true(is.finite(sc[[1]]))
  }
})

test_that("full pipeline with on_disk = TRUE (ff) matches in-memory results", {
  skip_if_not(dir.exists(testthat::test_path("testdata")), "Local demo IDAT files not present.")
  skip_if_not_installed("ff")
  k450 = testthat::test_path("testdata/5640269011_R01C01")
  stopifnot(file.exists(paste0(k450, "_Grn.idat")))

  raw_mem = read_idats(c(k450, k450), quiet = TRUE, on_disk = FALSE)
  raw_ff  = read_idats(c(k450, k450), quiet = TRUE, on_disk = TRUE)

  # QC helpers
  expect_identical(control_metrics(raw_mem), control_metrics(raw_ff))
  expect_equal(check_sex(raw_mem), check_sex(raw_ff))

  # detectionP and detectionP.neg preserve ff storage and match in-memory values
  dp_mem = detectionP(raw_mem)
  dp_ff  = detectionP(raw_ff)
  expect_s3_class(dp_ff$detP, "ff")
  expect_equal(dp_ff$detP[, ], dp_mem$detP)

  # sample_qc() on ff matches in-memory (run before mask/correct_dye_bias mutate ff in-place)
  expect_equal(sample_qc(dp_ff), sample_qc(dp_mem))

  dn_mem = detectionP.neg(raw_mem)
  dn_ff  = detectionP.neg(raw_ff)
  expect_s3_class(dn_ff$detP, "ff")
  expect_equal(dn_ff$detP[, ], dn_mem$detP)

  # eval_detP_cutoffs and drop_samples with detP on ff
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_silent(eval_detP_cutoffs(dp_ff, males = 1L, females = 2L))

  dr_ff = drop_samples(dp_ff, 2L)
  expect_s3_class(dr_ff$detP, "ff")
  expect_equal(ncol(dr_ff$detP), 1L)

  # mask() (including zero-masked threshold = 1.0)
  expect_no_error(mask(dp_ff, 1.0))
  mk_mem = mask(dp_mem, 0.01)
  mk_ff  = mask(dp_ff, 0.01)
  expect_equal(mk_ff$M[, ], mk_mem$M)
  expect_equal(mk_ff$U[, ], mk_mem$U)

  # correct_dye_bias (affine + RELIC) and beta_values
  af_mem = correct_dye_bias(mk_mem, method = "affine")
  af_ff  = correct_dye_bias(mk_ff, method = "affine")
  expect_equal(af_ff$dye_bias_ref, af_mem$dye_bias_ref)
  expect_equal(af_ff$M[, ], af_mem$M)
  expect_equal(af_ff$U[, ], af_mem$U)

  b_mem = beta_values(af_mem)
  b_ff  = beta_values(af_ff)
  expect_s3_class(b_ff, "ff")
  expect_identical(rownames(b_ff), rownames(b_mem))
  expect_identical(colnames(b_ff), colnames(b_mem))
  expect_equal(b_ff[, ], b_mem)

  raw_ff_relic = read_idats(c(k450, k450), quiet = TRUE, on_disk = TRUE)
  rl_mem = correct_dye_bias(raw_mem, method = "RELIC")
  rl_ff  = correct_dye_bias(raw_ff_relic, method = "RELIC")
  expect_equal(rl_ff$M[, ], rl_mem$M)
  expect_equal(rl_ff$U[, ], rl_mem$U)

  # Downstream estimateLC and episcore on ff beta matrix
  expect_equal(estimateLC(b_ff, ref = "Reinius"), estimateLC(b_mem, ref = "Reinius"))
  sc_mem = suppressWarnings(episcore(b_mem, "horvath2013"))
  sc_ff  = suppressWarnings(episcore(b_ff, "horvath2013"))
  expect_false(any(is.na(sc_ff)))
  expect_equal(sc_ff, sc_mem)

  zh_mem = suppressWarnings(episcore(b_mem, "zhang2019"))
  zh_ff  = suppressWarnings(episcore(b_ff, "zhang2019"))
  expect_false(any(is.na(zh_ff)))
  expect_equal(zh_ff, zh_mem)
})

test_that("sample_qc returns per-sample summary tibble and handles edge cases", {
  skip_if_not(dir.exists(testthat::test_path("testdata")), "Local demo IDAT files not present.")
  k450 = testthat::test_path("testdata/5640269011_R01C01")
  stopifnot(file.exists(paste0(k450, "_Grn.idat")))

  # Single sample without detP
  raw1 = read_idats(k450, quiet = TRUE)
  qc1 = sample_qc(raw1)
  expect_s3_class(qc1, "tbl_df")
  expect_equal(nrow(qc1), 1L)
  expect_true(all(c(
    "sample_id", "date", "time", "barcode", "position",
    "ctrl_fail", "ctrl_metrics", "X", "Y",
    "median_M", "median_U", "bkg_G", "bkg_R",
    "na_rate", "n_undetected", "snp_outlier"
  ) %in% names(qc1)))
  expect_false(qc1$ctrl_fail)
  expect_type(qc1$ctrl_metrics, "list")
  expect_s3_class(qc1$ctrl_metrics[[1]], "tbl_df")
  expect_named(qc1$ctrl_metrics[[1]], c("metric", "value", "threshold", "fail"))
  expect_equal(nrow(qc1$ctrl_metrics[[1]]), 21L)
  expect_false(any(qc1$ctrl_metrics[[1]]$fail))
  expect_true(is.na(qc1$n_undetected))
  expect_true(is.finite(qc1$snp_outlier))
  expect_equal(qc1$X, check_sex(raw1)$X)
  expect_equal(qc1$Y, check_sex(raw1)$Y)

  # Multi-sample with detectionP() (linear) and detectionP.neg() (log10)
  raw2 = read_idats(c(k450, k450), quiet = TRUE)
  raw2_p = detectionP(raw2)
  qc2 = sample_qc(raw2_p, detP_threshold = 0.01)
  expect_equal(nrow(qc2), 2L)
  expect_type(qc2$n_undetected, "integer")
  expect_true(all(!is.na(qc2$n_undetected) & qc2$n_undetected >= 0L & qc2$n_undetected < 0.05 * nrow(raw2$M)))
  expect_equal(qc2$n_undetected[1], qc2$n_undetected[2])

  raw2_neg = detectionP.neg(raw2)
  expect_warning(sample_qc(raw2_neg, detP_threshold = 0.01), "log10 scale")
  qc2_neg = sample_qc(raw2_neg, detP_threshold = -2)
  expect_true(all(!is.na(qc2_neg$n_undetected) & qc2_neg$n_undetected >= 0L))

  # Simulated control metric failure in sample 2
  raw2_bad = raw2
  biotin_high = raw2_bad$controls$index[raw2_bad$controls$group == "STAINING" & raw2_bad$controls$name == "Biotin (High)"]
  raw2_bad$ctrlG[biotin_high, 2] = 1
  qc_bad = sample_qc(raw2_bad)
  expect_equal(qc_bad$ctrl_fail, c(FALSE, TRUE))
  expect_false(any(qc_bad$ctrl_metrics[[1]]$fail))
  failed_s2 = qc_bad$ctrl_metrics[[2]]$metric[qc_bad$ctrl_metrics[[2]]$fail]
  expect_true("Staining Green" %in% failed_s2)
})


