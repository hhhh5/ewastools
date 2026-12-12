data_dir <- testthat::test_path("../../../ewastools-data")

test_that("read_idats imports 27K platform", {
  skip_if_not(dir.exists(data_dir), "Local test data directory 'ewastools-data' not found.")
  idat_prefix <- file.path(data_dir, "GSE17769_HM27/GSM443811_HCC38_4308918033_G")
  
  if (!file.exists(paste0(idat_prefix, "_Grn.idat.gz")))
    skip("Test data for 27K not found")

  capture.output(res <- read_idats(idat_prefix, quiet = TRUE))
  
  expect_equal(res$platform, "27K")
  expect_true(is.matrix(res$M))
  expect_equal(nrow(res$M), 27594)
  expect_equal(ncol(res$M), 1)
  expect_s3_class(res$meta, "data.frame")
  expect_equal(nrow(res$meta), 1)
})

test_that("read_idats imports 450K platform", {
  skip_if_not(dir.exists(data_dir), "Local test data directory 'ewastools-data' not found.")
  idat_prefix <- file.path(data_dir, "reinius/5684819001_R01C01")
  
  if (!file.exists(paste0(idat_prefix, "_Grn.idat")))
    skip("Test data for 450K not found")

  capture.output(res <- read_idats(idat_prefix, quiet = TRUE))
  
  expect_equal(res$platform, "450K")
  expect_true(is.matrix(res$M))
  expect_equal(nrow(res$M), 485577)
  expect_equal(ncol(res$M), 1)
  expect_s3_class(res$meta, "data.frame")
  expect_equal(nrow(res$meta), 1)
})

test_that("read_idats imports EPICv1 platform", {
  skip_if_not(dir.exists(data_dir), "Local test data directory 'ewastools-data' not found.")
  idat_prefix <- file.path(data_dir, "GSE110554/GSM2998021")
  
  if (!file.exists(paste0(idat_prefix, "_Grn.idat.gz")))
    skip("Test data for EPICv1 not found")
  
  capture.output(res <- read_idats(idat_prefix, quiet = TRUE))
  
  expect_equal(res$platform, "EPICv1")
  expect_true(is.matrix(res$M))
  expect_equal(nrow(res$M), 865918)
  expect_equal(ncol(res$M), 1)
  expect_s3_class(res$meta, "data.frame")
  expect_equal(nrow(res$meta), 1)
})

test_that("read_idats imports EPICv2 platform", {
  skip_if_not(dir.exists(data_dir), "Local test data directory 'ewastools-data' not found.")
  idat_prefix <- file.path(data_dir, "DemoDataEPICv2_NextSeq550/221004_NB551015_0621_206891110004/206891110004/206891110004_R01C01")
  
  if (!file.exists(paste0(idat_prefix, "_Grn.idat")))
    skip("Test data for EPICv2 not found")
  
  capture.output(res <- read_idats(idat_prefix, quiet = TRUE))
  
  expect_equal(res$platform, "EPICv2")
  expect_true(is.matrix(res$M))
  expect_equal(nrow(res$M), 937055)
  expect_equal(ncol(res$M), 1)
  expect_s3_class(res$meta, "data.frame")
  expect_equal(nrow(res$meta), 1)
})

test_that("read_idats imports MSA platform", {
  skip_if_not(dir.exists(data_dir), "Local test data directory 'ewastools-data' not found.")
  idat_prefix <- file.path(data_dir, "MSA-demo/207760740041/207760740041_R03C01")
  
  if (!file.exists(paste0(idat_prefix, "_Grn.idat")))
    skip("Test data for MSA not found")
  
  capture.output(res <- read_idats(idat_prefix, quiet = TRUE))
  
  expect_equal(res$platform, "MSA")
  expect_true(is.matrix(res$M))
  expect_equal(nrow(res$M), 281798)
  expect_equal(ncol(res$M), 1)
  expect_s3_class(res$meta, "data.frame")
  expect_equal(nrow(res$meta), 1)
})

test_that("read_idats imports MOUSE platform", {
  skip_if_not(dir.exists(data_dir), "Local test data directory 'ewastools-data' not found.")
  idat_prefix <- file.path(data_dir, "MOUSE/204617710004_R01C01")
  
  if (!file.exists(paste0(idat_prefix, "_Grn.idat")))
    skip("Test data for MOUSE not found")
  
  capture.output(res <- read_idats(idat_prefix, quiet = TRUE))
  
  expect_equal(res$platform, "MOUSE")
  expect_true(is.matrix(res$M))
  expect_equal(nrow(res$M), 287050)
  expect_equal(ncol(res$M), 1)
  expect_s3_class(res$meta, "data.frame")
  expect_equal(nrow(res$meta), 1)
})

test_that("read_idats and drop_samples work on bundled 450K and EPICv1 files", {
  skip_if_not(dir.exists(testthat::test_path("testdata")), "Local demo IDAT files not present.")
  k450 = testthat::test_path("testdata/5640269011_R01C01")
  epic = testthat::test_path("testdata/200144450018_R04C01")
  stopifnot(
    file.exists(paste0(k450, "_Grn.idat")),
    file.exists(paste0(epic, "_Grn.idat"))
  )

  res_epic = read_idats(epic, quiet = TRUE)
  expect_equal(res_epic$platform, "EPICv1")
  expect_equal(dim(res_epic$M), c(865918, 1))
  expect_equal(res_epic$meta$sample_id, "200144450018_R04C01")

  res2 = read_idats(c(k450, k450), quiet = TRUE)
  expect_equal(res2$platform, "450K")
  expect_equal(dim(res2$M), c(485577, 2))
  expect_equal(res2$M[, 1], res2$M[, 2])

  # Empty `j` and `NULL` keep all samples
  expect_equal(ncol(drop_samples(res2, NULL)$M), 2)
  expect_equal(ncol(drop_samples(res2, integer(0))$M), 2)
  expect_equal(ncol(drop_samples(res2, c(FALSE, FALSE))$M), 2)

  # Integer and logical `j` drop the specified sample
  d_int = drop_samples(res2, 1L)
  d_log = drop_samples(res2, c(TRUE, FALSE))
  expect_equal(ncol(d_int$M), 1)
  expect_equal(nrow(d_int$meta), 1)
  expect_equal(d_int$M, d_log$M)
  expect_false(any(c("S", "T", "N", "V") %in% names(d_int)))
})

test_that("read_idats(..., extended = TRUE) matches default intensities and masks bead stats", {
  skip_if_not(dir.exists(testthat::test_path("testdata")), "Local demo IDAT files not present.")
  k450 = testthat::test_path("testdata/5640269011_R01C01")
  stopifnot(file.exists(paste0(k450, "_Grn.idat")))

  res_lean = read_idats(c(k450, k450), quiet = TRUE)
  res_ext  = read_idats(c(k450, k450), quiet = TRUE, extended = TRUE)

  expect_true(all(c("S", "T", "N", "V") %in% names(res_ext)))
  expect_equal(dim(res_ext$S), dim(res_ext$M))
  expect_equal(dim(res_ext$T), dim(res_ext$U))
  expect_equal(dim(res_ext$N), dim(res_ext$M))
  expect_equal(dim(res_ext$V), dim(res_ext$U))

  # Shared fields must be identical between extended = FALSE and extended = TRUE
  for (field in c("M", "U", "oobG", "oobR", "ctrlG", "ctrlR", "ctrlN", "meta")) {
    expect_identical(res_lean[[field]], res_ext[[field]])
  }

  # Zero-bead observations are NA in intensities; <2-bead observations are NA in SDs
  iR = res_ext$manifest[channel == "Red"]
  iG = res_ext$manifest[channel == "Grn"]
  expect_true(all(is.na(res_ext$U[res_ext$V == 0L])))
  expect_true(all(is.na(res_ext$M[res_ext$N == 0L])))
  expect_true(all(is.na(res_ext$T[res_ext$V < 2L])))
  expect_true(all(is.na(res_ext$S[res_ext$N < 2L])))
  expect_true(all(is.na(res_ext$oobG$U[res_ext$V[iR$index, , drop = FALSE] == 0L])))
  expect_true(all(is.na(res_ext$oobG$M[res_ext$N[iR$index, , drop = FALSE] == 0L])))
  expect_true(all(is.na(res_ext$oobR$U[res_ext$V[iG$index, , drop = FALSE] == 0L])))
  expect_true(all(is.na(res_ext$oobR$M[res_ext$N[iG$index, , drop = FALSE] == 0L])))
  expect_true(all(is.na(res_ext$ctrlG[res_ext$ctrlN == 0L])))
  expect_true(all(is.na(res_ext$ctrlR[res_ext$ctrlN == 0L])))

  dropped_ext = drop_samples(res_ext, 1L)
  expect_equal(ncol(dropped_ext$S), 1)
  expect_equal(ncol(dropped_ext$T), 1)
  expect_equal(ncol(dropped_ext$N), 1)
  expect_equal(ncol(dropped_ext$V), 1)
})

test_that("read_idats and drop_samples work with on_disk = TRUE", {
  skip_if_not(dir.exists(testthat::test_path("testdata")), "Local demo IDAT files not present.")
  skip_if_not_installed("ff")
  k450 = testthat::test_path("testdata/5640269011_R01C01")
  stopifnot(file.exists(paste0(k450, "_Grn.idat")))

  res_ff = read_idats(c(k450, k450), quiet = TRUE, on_disk = TRUE)
  expect_s3_class(res_ff$M, "ff")
  expect_true(is.matrix(res_ff$ctrlG))
  expect_false(any(c("S", "T", "N", "V") %in% names(res_ff)))

  dropped_ff = drop_samples(res_ff, 2L)
  expect_s3_class(dropped_ff$M, "ff")
  expect_equal(ncol(dropped_ff$M), 1)
  expect_true(is.matrix(dropped_ff$ctrlG))
  expect_equal(ncol(dropped_ff$ctrlG), 1)

  res_ff_ext = read_idats(c(k450, k450), quiet = TRUE, on_disk = TRUE, extended = TRUE)
  expect_s3_class(res_ff_ext$S, "ff")
  expect_s3_class(res_ff_ext$V, "ff")
  expect_identical(res_ff$M[, ], res_ff_ext$M[, ])
  expect_identical(res_ff$U[, ], res_ff_ext$U[, ])

  dropped_ff_ext = drop_samples(res_ff_ext, 2L)
  expect_s3_class(dropped_ff_ext$S, "ff")
  expect_equal(ncol(dropped_ff_ext$S), 1)
  expect_equal(ncol(dropped_ff_ext$V), 1)
})

test_that("detect_platform maps known feature counts and rejects unknown ones", {
  expect_equal(detect_platform(55300L), "27K")
  expect_equal(detect_platform(622399L), "450K")
  expect_equal(detect_platform(1032639L), "EPICv1")
  expect_equal(detect_platform(1051539L), "EPICv1")
  expect_equal(detect_platform(1051815L), "EPICv1")
  expect_equal(detect_platform(1051943L), "EPICv1")
  expect_equal(detect_platform(1052641L), "EPICv1")
  expect_equal(detect_platform(1105209L), "EPICv2")
  expect_equal(detect_platform(384497L), "MSA")
  expect_equal(detect_platform(315639L), "MOUSE")
  expect_equal(detect_platform(361821L), "MOUSE")

  # Allergy array (54700-54800) and EPIC+ (1055583) should not match
  expect_error(detect_platform(54750L), "Unknown platform")
  expect_error(detect_platform(1055583L), "Unknown platform")
  expect_error(detect_platform(0L), "Unknown platform")
})

test_that("read_manifest prepares harmonized columns and indices for all platforms", {
  skip_on_cran()
  for (p in unique(PLATFORMS$platform)) {
    m = read_manifest(p)
    expect_s3_class(m$manifest, "data.table")
    expect_s3_class(m$controls, "data.table")
    expect_true(all(c("chr", "mapinfo", "index", "OOBi") %in% names(m$manifest)))
    expect_true("index" %in% names(m$controls))
    expect_equal(m$manifest$index, seq_len(nrow(m$manifest)))
    expect_equal(m$controls$index, seq_len(nrow(m$controls)))
    expect_true(all(c("chrX", "chrY") %in% levels(m$manifest$chr)))
    expect_true(sum(m$manifest$chr == "chrX", na.rm = TRUE) > 0L)
    expect_true(sum(m$manifest$chr == "chrY", na.rm = TRUE) > 0L)
    expect_type(m$manifest$mapinfo, "integer")
  }
})

test_that("fetch_manifest downloads, verifies MD5, caches, and respects overrides", {
  # Use a synthetic mock .rds served via file:// and a temporary cache dir so no network
  # or user home filespace is touched (safe to run offline and on CRAN).
  src_dir = tempfile("manifest_src_")
  cache_dir = tempfile("manifest_cache_")
  dir.create(src_dir)
  on.exit(unlink(c(src_dir, cache_dir), recursive = TRUE), add = TRUE)

  mock_rds = file.path(src_dir, "27K.rds")
  saveRDS(list(manifest = data.frame(x = 1L), controls = data.frame(y = 1L)), mock_rds)
  mock_md5 = unname(tools::md5sum(mock_rds))

  testthat::local_mocked_bindings(
    manifest_checksum = function(platform) mock_md5,
    .package = "ewastools"
  )

  old_opts = options(
    ewastools.cache_dir = cache_dir,
    ewastools.manifest_url = paste0("file://", normalizePath(src_dir, winslash = "/")),
    ewastools.manifest_dir = NULL
  )
  on.exit(options(old_opts), add = TRUE)

  # First call downloads and verifies MD5
  p1 = fetch_manifest("27K", quiet = TRUE)
  expect_named(p1, "27K")
  expect_true(file.exists(p1[["27K"]]))
  expect_equal(unname(tools::md5sum(p1[["27K"]])), mock_md5)

  # Second call reuses cached file without re-downloading (even if source is removed)
  unlink(mock_rds)
  p2 = fetch_manifest("27K", quiet = TRUE)
  expect_identical(p1, p2)

  # Corrupted file fails MD5 check and is discarded without clobbering cache
  writeBin(raw(16), mock_rds)
  expect_error(fetch_manifest("27K", overwrite = TRUE, quiet = TRUE), "MD5 checksum mismatch")
  expect_equal(unname(tools::md5sum(p1[["27K"]])), mock_md5)

  # Offline manifest_dir override takes precedence
  override_dir = tempfile("manifest_override_")
  dir.create(override_dir)
  on.exit(unlink(override_dir, recursive = TRUE), add = TRUE)
  file.copy(p1[["27K"]], file.path(override_dir, "27K.rds"))
  options(ewastools.manifest_dir = override_dir)
  expect_equal(
    normalizePath(ewastools:::locate_manifest("27K", quiet = TRUE)),
    normalizePath(file.path(override_dir, "27K.rds"))
  )

  expect_error(fetch_manifest("NOT_A_PLATFORM", quiet = TRUE))
})

