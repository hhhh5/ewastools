testthat::test_that("control probe metrics return correct results", {
  testthat::skip_if_not(dir.exists(testthat::test_path("testdata")), "Local demo IDAT files not present.")
  k450 = testthat::test_path("testdata/5640269011_R01C01")
  epic = testthat::test_path("testdata/200144450018_R04C01")
  ref  = testthat::test_path("metrics.rds")

  stopifnot(
    k450 = file.exists(paste0(k450, "_Grn.idat")),
    epic = file.exists(paste0(epic, "_Grn.idat")),
    ref  = file.exists(ref))

  k450 = read_idats(k450, quiet = TRUE)
  k450_metrics = control_metrics(k450)
  testthat::expect_s3_class(k450_metrics, "tbl_df")
  testthat::expect_equal(dim(k450_metrics), c(1L, 21L))

  epic = read_idats(epic, quiet = TRUE)
  epic_metrics = control_metrics(epic)
  testthat::expect_s3_class(epic_metrics, "tbl_df")
  testthat::expect_equal(dim(epic_metrics), c(1L, 21L))

  metrics = cbind(k450 = as.list(k450_metrics), epic = as.list(epic_metrics))

  ref = readRDS(testthat::test_path("metrics.rds"))
  testthat::expect_equal(metrics, ref)
  testthat::expect_false(sample_failure(k450_metrics))
  testthat::expect_false(sample_failure(epic_metrics))
})

testthat::test_that("sample_failure flags samples below threshold and ignores NAs", {
  testthat::skip_if_not(dir.exists(testthat::test_path("testdata")), "Local demo IDAT files not present.")
  k450 = testthat::test_path("testdata/5640269011_R01C01")
  stopifnot(file.exists(paste0(k450, "_Grn.idat")))

  raw2 = read_idats(c(k450, k450), quiet = TRUE)
  ctrls = control_metrics(raw2)

  failed = sample_failure(ctrls)
  testthat::expect_type(failed, "logical")
  testthat::expect_length(failed, 2)
  testthat::expect_false(any(is.na(failed)))

  # Force sample 1 below threshold on one metric and sample 2 to NA
  ctrls_mod = ctrls
  thresh = attr(ctrls_mod$`Staining Green`, "threshold")
  ctrls_mod$`Staining Green`[1] = thresh - 0.1
  ctrls_mod$`Staining Green`[2] = NA_real_

  failed_mod = sample_failure(ctrls_mod)
  testthat::expect_true(failed_mod[1])
  testthat::expect_equal(failed_mod[2], failed[2])
})

testthat::test_that("control_metrics uses MUS probes and omits Specificity I/II on MOUSE", {
  idat_prefix = testthat::test_path("../../../ewastools-data/MOUSE/204617710004_R01C01")
  testthat::skip_if_not(file.exists(paste0(idat_prefix, "_Grn.idat")), "Local MOUSE IDAT not present.")

  mouse = read_idats(idat_prefix, quiet = TRUE)
  cm = control_metrics(mouse)

  testthat::expect_length(cm, 17)
  testthat::expect_false(any(grepl("^Specificity", names(cm))))
  testthat::expect_false(sample_failure(cm))
})