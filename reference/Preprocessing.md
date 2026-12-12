# Dye-bias correction and beta-values

`correct_dye_bias()` corrects the dye bias between the red and green
color channels. Two methods are supported:

- `"affine"` (default): common-reference two-point affine rescaling
  (`anchor`, default `c(0.50, 0.85)`). For each sample and color
  channel, estimates a lower (offset) anchor from the out-of-band
  intensities (`oobG`/`oobR` at quantile `anchor[1]`) and an upper
  (gain) anchor from the pooled Type I in-band intensities (at quantile
  `anchor[2]`), then affinely maps both channels onto common target
  anchors `ref` (by default the across-sample median Green anchors).
  This corrects within-sample dye bias and cross-sample offset/gain
  drift simultaneously without explicit background subtraction.

- `"RELIC"`: an improved version of RELIC using a robust Theil-Sen
  estimator to regress the log-intensities of the red on those of the
  green normalization control probes (`NORM_A`/`NORM_T` vs.
  `NORM_G`/`NORM_C`).

`beta_values()` converts the methylated (M) and unmethylated (U)
intensities into beta-values (M / (M + U)). Intensities below 1 are set
to 1 before the conversion.

## Usage

``` r
correct_dye_bias(raw, method = c("affine", "RELIC"), ref = NULL, ...)

beta_values(raw)
```

## Arguments

- raw:

  Output of
  [`read_idats`](https://hhhh5.github.io/ewastools/reference/read_idats.md).

- method:

  Character string selecting the dye-bias correction method: `"affine"`
  (default) or `"RELIC"`.

- ref:

  Optional numeric vector of length 2 (`c(lo, hi)` with `0 <= lo < hi`)
  specifying fixed target reference anchors for `method = "affine"`. If
  `NULL` (default), the across-sample median Green anchors are used.
  Useful for chunked processing of large cohorts or projecting new
  samples onto a training cohort's reference (`train$dye_bias_ref`).
  Ignored with a warning when `method = "RELIC"`.

- ...:

  Additional arguments passed to the selected method (e.g., `anchor` for
  `method = "affine"`).

## Value

`correct_dye_bias` returns a modified `raw` list object with dye-bias
corrected intensities in `M`, `U`, and the out-of-band signals. When
`method = "affine"`, the target reference anchors used are recorded in
`raw$dye_bias_ref` (a named numeric vector `c(lo = ..., hi = ...)`).

`beta_values` returns a matrix of beta-values with probe IDs as row
names and sample IDs as column names. If the data was imported with
`on_disk = TRUE`, an `ff` object is returned instead. In this case, it
is recommended to transpose the returned ff object for fast row-based
access.

## Note

On the `MOUSE` BeadChip, the `NORM_A`/`NORM_G`/`NORM_C`/`NORM_T` control
probes target human (`HSA`) sequences and produce background-level
signal on mouse DNA. `correct_dye_bias(..., method = "RELIC")` emits a
warning for `MOUSE` data; `method = "affine"` uses Type I probes
directly and does not depend on human normalization control probes.

On `EPICv2`, `MSA`, and `MOUSE` arrays, `beta_values()` intentionally
retains full probe-design identifiers (`ilmn_id`) rather than collapsing
replicate probes targeting the same CpG locus. Probes of different
designs interrogating the same locus are valuable in downstream EWAS for
distinguishing genuine associations from probe-specific artifacts such
as off-target hybridization.

## References

Xu Z, Langie SA, De Boever P, Taylor JA, Niu L. RELIC: a novel dye-bias
correction method for Illumina Methylation BeadChip. BMC Genomics. 2017
Jan 3;18(1):4.

## Author

Jonathan Heiss

## Examples

``` r
if (FALSE) { # \dontrun{
beta = read_idats("9976861004_R01C01") |>
  correct_dye_bias() |>
  beta_values()
} # }
```
