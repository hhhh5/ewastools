# Per-sample quality control summary

Computes a one-row-per-sample
[`tibble`](https://tibble.tidyverse.org/reference/tibble.html)
summarizing Illumina BeadArray control metrics, sex-chromosome
intensities, signal and background levels, probe missingness / detection
failure rates, and SNP outlier log2 odds.

## Usage

``` r
sample_qc(raw, FFPE = FALSE, detP_threshold = 0.01)
```

## Arguments

- raw:

  Output of
  [`read_idats`](https://hhhh5.github.io/ewastools/reference/read_idats.md)
  (optionally after
  [`detectionP`](https://hhhh5.github.io/ewastools/reference/detectionP.md)
  and/or
  [`correct_dye_bias`](https://hhhh5.github.io/ewastools/reference/Preprocessing.md)).

- FFPE:

  Logical. Passed to
  [`control_metrics`](https://hhhh5.github.io/ewastools/reference/control_metrics.md);
  set to `TRUE` if the FFPE DNA restoration kit was used.

- detP_threshold:

  Numeric threshold used to compute `n_undetected` when `raw$detP` is
  present. Must be on the same scale as `raw$detP` (default `0.01` for
  [`detectionP`](https://hhhh5.github.io/ewastools/reference/detectionP.md);
  use e.g. `-2` for
  [`detectionP.neg`](https://hhhh5.github.io/ewastools/reference/detectionP.md)).

## Value

A [`tibble`](https://tibble.tidyverse.org/reference/tibble.html) with
one row per sample containing:

- sample_id, date, time, barcode, position:

  Sample metadata from `raw$meta`.

- ctrl_fail:

  Logical; `TRUE` if any Illumina control metric falls below its
  recommended threshold (see
  [`sample_failure`](https://hhhh5.github.io/ewastools/reference/control_metrics.md)).

- ctrl_metrics:

  List-column of
  [`tibble`](https://tibble.tidyverse.org/reference/tibble.html)s (one
  per sample) with columns `metric`, `value`, `threshold`, and `fail`
  for all Illumina control metrics evaluated by
  [`control_metrics`](https://hhhh5.github.io/ewastools/reference/control_metrics.md).

- X, Y:

  Normalized average total intensities of X and Y chromosome probes (see
  [`check_sex`](https://hhhh5.github.io/ewastools/reference/check_sex.md)).

- median_M, median_U:

  Median methylated and unmethylated probe intensities per sample.

- bkg_G, bkg_R:

  Median out-of-band background intensities (`oobG`, `oobR`) per sample.

- na_rate:

  Fraction of probes with missing (`NA`) intensity in `M` or `U`.

- n_undetected:

  Number of evaluated probes with `detP > detP_threshold`, or `NA` if
  `raw$detP` is not present.

- snp_outlier:

  Average log2 odds of SNP probes being outliers, computed with
  predefined parameters via
  [`call_genotypes`](https://hhhh5.github.io/ewastools/reference/call_genotypes.md)
  (`learn = FALSE`) and
  [`snp_outliers`](https://hhhh5.github.io/ewastools/reference/call_genotypes.md).
  Values above `-4` suggest sample contamination or assay failure.
  `NA_real_` if the platform has no SNP probes.

## Details

For best results, call `sample_qc()` after
[`detectionP`](https://hhhh5.github.io/ewastools/reference/detectionP.md)
and
[`correct_dye_bias`](https://hhhh5.github.io/ewastools/reference/Preprocessing.md)
but **before**
[`mask`](https://hhhh5.github.io/ewastools/reference/detectionP.md), so
that `n_undetected` is populated while Y-chromosome intensities (`X`,
`Y`) remain unmasked.

## See also

[`control_metrics`](https://hhhh5.github.io/ewastools/reference/control_metrics.md),
[`check_sex`](https://hhhh5.github.io/ewastools/reference/check_sex.md),
[`predict_sex`](https://hhhh5.github.io/ewastools/reference/check_sex.md),
[`detectionP`](https://hhhh5.github.io/ewastools/reference/detectionP.md),
[`call_genotypes`](https://hhhh5.github.io/ewastools/reference/call_genotypes.md),
[`snp_outliers`](https://hhhh5.github.io/ewastools/reference/call_genotypes.md)

## Examples

``` r
if (FALSE) { # \dontrun{
raw = read_idats(c("sample1", "sample2")) |>
  detectionP() |>
  correct_dye_bias()
qc = sample_qc(raw)
} # }
```
