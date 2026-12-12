# Changelog

## ewastools 1.9.1

- Add
  [`fetch_manifest()`](https://hhhh5.github.io/ewastools/reference/fetch_manifest.md)
  and on-demand downloading + MD5-verified caching
  (`tools::R_user_dir("ewastools", "cache")`) for platform manifest
  `.rds` files, with offline override support via
  `options(ewastools.manifest_dir = ...)` / `EWASTOOLS_MANIFEST_DIR`.
- Replace `methylation_score()` with
  [`episcore()`](https://hhhh5.github.io/ewastools/reference/episcore.md)
  using standardized year-tagged model names (`horvath2013`,
  `hannum2013`, `knight2016`, `bohlin2016`, `reese2017`, `horvath2018`,
  `phenoage2018`, `zhang2019`, `lee2019`, `dnamtl2019`, `pedbe2020`,
  `haftorn2021`), adding 8 open-access epigenetic clocks, raising an
  error on unknown model names, and warning with the combined average
  number of missing (absent + `NA`) probes per sample.
- Change
  [`control_metrics()`](https://hhhh5.github.io/ewastools/reference/control_metrics.md)
  to return a `tibble` (one row per sample, one column per control
  metric, preserving per-column `"threshold"` attributes).
- Add
  [`sample_qc()`](https://hhhh5.github.io/ewastools/reference/sample_qc.md)
  to return a per-sample quality control summary tibble combining
  Illumina control metrics, sex-chromosome intensities, median
  signal/background levels, missingness/detection failure rates, and SNP
  outlier log2 odds.
- Fix shifted `col_types` in `data-raw/manifest.R` and rebuild
  `inst/extdata/MSA.rds` so `chrX`, `chrY`, and `chrM` are preserved in
  `chr38` (fixing
  [`check_sex()`](https://hhhh5.github.io/ewastools/reference/check_sex.md)
  and
  [`eval_detP_cutoffs()`](https://hhhh5.github.io/ewastools/reference/detectionP.md)
  on `MSA`) and `mapinfo38` / `probe_rep` are stored as integers.
- Add optional `ref = NULL` argument to
  `correct_dye_bias(..., method = "affine")` to specify fixed target
  reference anchors `c(lo, hi)` (for chunked processing or projecting
  new samples onto a cohort’s scale), and store the anchors used in
  `raw$dye_bias_ref`.
- Add `extended = FALSE` parameter to
  [`read_idats()`](https://hhhh5.github.io/ewastools/reference/read_idats.md)
  to omit importing the four bead-level matrices (`S`, `T`, `N`, `V`) by
  default, cutting peak memory usage roughly in half while still masking
  zero-bead observations as `NA`.
- Make `method = "affine"` the default in
  [`correct_dye_bias()`](https://hhhh5.github.io/ewastools/reference/Preprocessing.md)
  and update vignettes accordingly.
- Remove `ENmix` from `Suggests` (its dependency `RPMM` was archived on
  CRAN).

## ewastools 1.9

### New

- Add `method = c("RELIC", "affine")` to
  [`correct_dye_bias()`](https://hhhh5.github.io/ewastools/reference/Preprocessing.md).
  The new `"affine"` method performs common-reference two-point affine
  rescaling using out-of-band (`oobG`/`oobR`) and pooled Type I
  intensity anchors, aligning Red/Green channels and cross-sample
  offset/gain drift without explicit background subtraction (works
  across all platforms, including `MOUSE`).
- Add
  [`fetch_gse_meta()`](https://hhhh5.github.io/ewastools/reference/fetch_gse_meta.md)
  to download and parse sample-level metadata from GEO Series
  accessions.
- Add support for Infinium Methylation Screening Array (MSA) BeadChip.
- Add two benchmark vignettes: `benchmark_gse250556` (sample donor
  tracking and leukocyte deconvolution reproducibility on `GSE250556`)
  and `benchmark_dye_bias` (dye-bias correction evaluation on
  `GSE174422` and `GSE174390`).

### Fixes

- Fix
  [`control_metrics()`](https://hhhh5.github.io/ewastools/reference/control_metrics.md)
  `Non-polymorphic Green`/`Red` on `EPICv1`, `EPICv2`, and `MOUSE` by
  excluding the five `channel = -99` probes (`NP (G) 1..5`), which
  produced background-level signal and caused false QC failures.
- Fix
  [`control_metrics()`](https://hhhh5.github.io/ewastools/reference/control_metrics.md)
  on `MOUSE` BeadChips: restrict sample-dependent controls
  (`Bisulfite Conversion I/II`, `Non-polymorphic`) to mouse-specific
  (`species == "MUS"`) probes and omit the `HSA`-only
  `Specificity I`/`II` metrics (17 metrics total).
- Replace [`ff::is.ff()`](https://rdrr.io/pkg/ff/man/is.ff.html) calls
  with `inherits(..., "ff")` so in-memory workflows no longer fail if
  the optional package `ff` is not installed.
- Fix `call_genotypes(..., learn = TRUE)`, which previously failed in
  `eBeta()` due to checking an undefined `weights` variable.
- Anonymized IDATs with missing/empty `RunInfo` previously errored on
  `nrow(red$RunInfo) > 1`.
- Zero-bead out-of-band intensities (`oobG`/`oobR`) are assigned `NA`
  instead of being left as `0`.
- Extracting `sample_id` via `strsplit(..., "/")` failed on Windows
  backslash paths. It now uses
  [`basename()`](https://rdrr.io/r/base/basename.html).
- Fix order of calling pre-processing functions in `exemplary_ewas`:
  [`check_sex()`](https://hhhh5.github.io/ewastools/reference/check_sex.md)
  should be called before
  [`mask()`](https://hhhh5.github.io/ewastools/reference/detectionP.md).
- Use `log10(0.01)` threshold instead of `0.01` in
  [`detectionP.neg()`](https://hhhh5.github.io/ewastools/reference/detectionP.md).
- Fix `methylation_score()` in case of missing probes: previously, `NA`s
  caused errors for on-disk (`ff`) matrices, and samples with no
  observed model probes silently returned the bare model intercept
  instead of `NA`.
- Fix single-sample / single-sex dimension dropping (`drop = FALSE`) in
  [`eval_detP_cutoffs()`](https://hhhh5.github.io/ewastools/reference/detectionP.md)
  and
  [`detectionP.minfi()`](https://hhhh5.github.io/ewastools/reference/detectionP.md).
- Fix
  [`drop_samples()`](https://hhhh5.github.io/ewastools/reference/drop_samples.md)
  when passing an empty index (`integer(0)`, e.g. when no samples fail
  QC). This previously dropped all samples instead of keeping them.
- Fix
  [`control_metrics()`](https://hhhh5.github.io/ewastools/reference/control_metrics.md)
  bisulfite conversion I probe selection across platforms: include
  `C3`/`U3` on `27K`/`450K`, and adjust `EPICv1`/`EPICv2` red-channel
  probes to `C3`–`C5`/`U3`–`U5` following Illumina’s shifted numbering.
- Detect BeadChip platforms in
  [`read_idats()`](https://hhhh5.github.io/ewastools/reference/read_idats.md)
  using `nSNPsRead` feature-count ranges rather than exact counts,
  supporting early/variant `EPICv1` and `MOUSE` IDATs.
- Warn in `correct_dye_bias(..., method = "RELIC")` on `MOUSE`
  BeadChips, whose normalization control probes target human (`HSA`)
  sequences and sit at background noise on mouse DNA.

### Improvements

- Remove experimental `correct_dye_bias2()`.
- Reduce memory usage by loading platform manifests lazily from
  `inst/extdata/` and caching prepared tables in memory.
- Move reference tables and methylation score weights from `data/` to
  `inst/extdata/` and read gestational-age model intercepts directly
  from the score CSVs.
- Refactor
  [`control_metrics()`](https://hhhh5.github.io/ewastools/reference/control_metrics.md)
  into a declarative per-platform specification table.
- Pre-knit vignettes so that package/website builds do not re-download
  large GEO datasets.
- Improve
  [`read_idats()`](https://hhhh5.github.io/ewastools/reference/read_idats.md)
  performance by caching bead address matching and manifest channel
  subsets across samples with identical `MidBlock` ordering.
- Standardize argument validation across exported functions using
  `checkmate`.
- Expand unit tests (testthat edition 3) covering QC, preprocessing,
  genotyping, deconvolution, and methylation score pipeline, and add
  GitHub Actions `R CMD check` workflow.
- Update package license to CC0 1.0 Universal.

## ewastools 1.8.1

- Added experimental support for Mouse Methylation BeadChip (feedback
  welcome)
- Added `on_disk` option to
  [`read_idats()`](https://hhhh5.github.io/ewastools/reference/read_idats.md).
  Uses `ff` package to store methylation data on disk instead memory.
  While slower, should enable analyses of large datasets on small
  machines.
- Update vignette

## ewastools 1.8.0

- Removed deconvolution models based on combinations of two datasets
- Improved support for EPICv2 chip, adding a function to handle new
  probe IDs
- Refactored parsing of manifests files

## ewastools 1.7.2

- Added support for EPICv2 chip

## ewastools 1.7.1

- Added HRS cell composition model

## ewastools 1.7

- Saliva cell composition prediction
- Test
  [`detectionP.minfi()`](https://hhhh5.github.io/ewastools/reference/detectionP.md)
  for compatibility
- Drop `normalize()`

## ewastools 1.6

- [`read_idats()`](https://hhhh5.github.io/ewastools/reference/read_idats.md):
  extract Sentrix barcode and position from .idat files, stored in
  `meta` data.table (92eb8df289a473fa0c06471be197db1953e39efd0)
- [`call_genotypes()`](https://hhhh5.github.io/ewastools/reference/call_genotypes.md):
  use pre-specified parameters for SNP mixture model by default, i.e.,
  `learn=FALSE` (507abceeb8db572d72089e423678f3cd5a7f6769)
- Update recommedation of pre-processing workflow: call
  [`mask()`](https://hhhh5.github.io/ewastools/reference/detectionP.md)
  after
  [`check_sex()`](https://hhhh5.github.io/ewastools/reference/check_sex.md)
  (eb54d1b0d74d2b0231db6e03a8c60710abd42e09)
- Add some unit tests
- Fix: some bisulfite conversion control probes were ignored due to
  inconsistent naming (24233ffcbea4337b9a7d4d3060b03b484d5ba01c)
