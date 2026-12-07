# Benchmark: Dye bias correction

This vignette benchmarks the dye-bias correction methods in `ewastools`
using two public datasets used by [Xu et
al. (2021)](https://doi.org/10.1186/s13148-021-01207-1).

- **GSE174422 (Sister Study Technical Duplicates):** 128 whole-blood DNA
  samples run in duplicates (n = 256). The benchmark compares
  mean-centered sample correlation, mean absolute beta-value difference,
  and probe-wise correlations across Infinium I and II probes.
- **GSE174390 (Standardized Methylation Mixtures):** 39 samples of
  HCT116 double knockout (DKO) unmethylated DNA mixed with enzymatically
  methylated DNA at 0, 5, 10, 20, 40, 50, 60, 80, and 100% methylation.
  This tests whether dye-bias correction preserves global methylation
  levels and maintains accuracy across the spectrum.

The above cited publication compares

- Raw
- ChAMP
- Illumina
- SWAN
- Funnorm
- Noob
- wateRmelon
- RnBeads
- ENmix

Here we add the following methods

- `ewastools::correct_dye_bias(method = "affine")`: common-reference
  two-point affine rescaling using out-of-band and pooled Type I anchors
- `ewastools::correct_dye_bias(method = "RELIC")`: Theil-Sen log-linear
  regression on normalization control probes
- Repeated evaluation of no pre-processing for comparison with Xu et al.

``` r

library(ggplot2)
```

## Helper for downloading raw IDATs

Download/parse sample metadata from GEO and download the .idats from GEO
if not already present.

``` r

# Reuse local ewastools-data directory when pre-compiling inside vignettes/
data_root = if (dir.exists("../../ewastools-data/GSE174390")) "../../ewastools-data" else "."

download_geo_idats = function(acc, root = data_root) {
  out_dir = file.path(root, acc)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  if (length(list.files(out_dir, pattern = "\\.idat(\\.gz)?$")) == 0L) {
    tar_file = file.path(out_dir, paste0(acc, "_RAW.tar"))
    options(timeout = max(3600, getOption("timeout")))
    download.file(
      sprintf("https://www.ncbi.nlm.nih.gov/geo/download/?acc=%s&format=file", acc),
      method = "libcurl", destfile = tar_file, mode = "wb")
    untar(tar_file, exdir = out_dir)
    file.remove(tar_file)
  }

  list.files(out_dir, pattern = "_Grn\\.idat(\\.gz)?$", full.names = TRUE) |>
  tibble::tibble(path = _) |>
  dplyr::mutate(
    path = stringr::str_remove(path, "_Grn\\.idat(\\.gz)?$"),
    gsm    = stringr::str_extract(basename(path), "^GSM\\d+"))
}
```

------------------------------------------------------------------------

## Sister Study Technical Duplicates (GSE174422)

### Data Preparation and Quality Filtering

``` r

idats_422 = download_geo_idats("GSE174422")

meta_422 = "GSE174422" |>
  ewastools::fetch_gse_meta() |>
  dplyr::mutate(
    gsm,
    sentrix = source_name, dup_sentrix = duplicate_id,
    sex = Sex, age = as.numeric(age),
    .keep = "none") |>
  dplyr::inner_join(idats_422, unmatched = "error") |>
  dplyr::mutate(
    pair_id = pmin(sentrix, dup_sentrix),
    pair_id = dplyr::dense_rank(pair_id)) |>
  dplyr::arrange(pair_id, sentrix) |>
  dplyr::mutate(idx = dplyr::row_number()) |>
  dplyr::mutate(rep = dplyr::row_number(), .by = pair_id)

# Verify every duplicate pair has exactly 2 samples
stopifnot(nrow(meta_422) == 256L, all(table(meta_422$pair_id) == 2L))
```

We read all 256 samples, compute detection p-values
([`detectionP()`](https://hhhh5.github.io/ewastools/reference/detectionP.md))
and mask undetected observations. To keep memory usage low, we drop the
bead-level SD/count matrices (`S`, `T`, `N`, `V`) and `detP` once
masking is complete, and evaluate each dye-bias method sequentially.

``` r

raw_422 = meta_422$path |>
  ewastools::read_idats(quiet = TRUE) |>
  ewastools::detectionP() |>
  ewastools::mask(0.01)

# Drop unused bead-level SD/count and detP matrices to keep memory usage low
raw_422$S = NULL
raw_422$T = NULL
raw_422$N = NULL
raw_422$V = NULL
raw_422$detP = NULL
invisible(gc())
```

### Evaluating Duplicate Concordance

For each preprocessing method (`raw`, `RELIC`, and `affine`), we compute
the three concordance metrics used by [Xu et
al. (2021)](https://doi.org/10.1186/s13148-021-01207-1):

- **Mean-centered sample-pair correlation:** Subtract each CpG’s cohort
  mean across all samples, then compute Pearson’s $`r`$ across CpGs for
  each duplicate pair.
- **Mean absolute difference ($`|\Delta\beta|`$):** Average
  $`|\beta_{i,A} - \beta_{i,B}|`$ across CpGs for each duplicate pair.
- **Probe-wise replicate correlation:** Exact symmetric (double-entry)
  Pearson $`r`$ across the duplicate pairs at every CpG, stratified by
  probe chemistry (`Type II`, `Type I Grn`, `Type I Red`).

``` r

pairs = meta_422 |>
  tidyr::pivot_wider(id_cols = pair_id, names_from = rep, values_from = idx, names_prefix = "rep")

probe_sets = split(raw_422$manifest, ~channel)

eval_duplicates = function(B) {
  n_p = nrow(B)
  n_pairs = nrow(pairs)
  probe_means = rowMeans(B, na.rm = TRUE)

  pair_mad = numeric(n_pairs)
  pair_cor = numeric(n_pairs)

  # Streaming accumulators for exact probe-wise symmetric (double-entry) Pearson r and SD
  n = integer(n_p)
  sx = sy = sxx = syy = sxy = numeric(n_p)

  for (pid in pairs$pair_id) {
    a = B[, pairs$rep1[pid]]
    b = B[, pairs$rep2[pid]]
    pair_mad[pid] = mean(abs(a - b), na.rm = TRUE)
    pair_cor[pid] = cor(a - probe_means, b - probe_means, use = "complete.obs")

    ok = !is.na(a) & !is.na(b)
    xc = a[ok] - 0.5
    yc = b[ok] - 0.5
    n[ok]   = n[ok] + 1L
    sx[ok]  = sx[ok] + xc
    sy[ok]  = sy[ok] + yc
    sxx[ok] = sxx[ok] + xc * xc
    syy[ok] = syy[ok] + yc * yc
    sxy[ok] = sxy[ok] + xc * yc
  }

  # Double-entry of each pair to make results independent of which duplicate is counted first/second
  mu    = (sx + sy) / (2 * n)
  var_p = (sxx + syy) / (2 * n) - mu^2
  cov_p = sxy / n - mu^2
  
  # Remove heavily masked probes
  r_probe = ifelse(n >= 80L, cov_p / var_p, NA_real_)

  dens = probe_sets |>
    purrr::imap(\(probes, set) {
      rv = r_probe[probes$index]; rv = rv[is.finite(rv)]
      d = density(rv, from = -0.25, to = 1.0, n = 256, bw = 0.035)
      tibble::tibble(x = d$x, y = d$y)
    }) |>
    dplyr::bind_rows(.id = "set") 

  list(
    pairs = tibble::tibble(
      pair_id = pairs$pair_id,
      centered_cor = pair_cor,
      mean_abs_diff = pair_mad),
    dens = dens
  )
}

res = list()

res$raw = raw_422 |>
  ewastools::beta_values() |>
  eval_duplicates()

res$RELIC = raw_422 |>
  ewastools::correct_dye_bias(method = "RELIC") |>
  ewastools::beta_values() |>
  eval_duplicates()

res$affine = raw_422 |>
  ewastools::correct_dye_bias(method = "affine") |>
  ewastools::beta_values() |>
  eval_duplicates()

rm(raw_422); invisible(gc())

m_levels = c("raw", "RELIC", "affine")

df_cor = res |>
  purrr::map("pairs") |>
  dplyr::bind_rows(.id = "method") |>
  dplyr::mutate(method = factor(method, levels = m_levels))
```

### Sample-Level Concordance Across Duplicate Pairs

For comparison with [Xu et
al. (2021)](https://doi.org/10.1186/s13148-021-01207-1), sample-level
correlations are provided below. These metrics can be misleading. Many
probes are invariant and should therefore show correlations of zero.
Non-zero values can be a sign of batch effects.

``` r

df_cor |>
  tidyr::pivot_longer(!c(method, pair_id), names_to = "metric") |>
  dplyr::mutate(
    metric = dplyr::if_else(metric == "centered_cor",
                "Mean-centered correlation (higher is better)",
                "Mean absolute beta difference (lower is better)")) |>
  ggplot(aes(x = method, y = value, fill = method)) +
  geom_boxplot(alpha = 0.7, outlier.size = 1.2) +
  facet_wrap(vars(metric), scales = "free_y") +
  scale_fill_manual(values = c(raw = "#bdbdbd", RELIC = "#fc8d62", affine = "#66c2a5")) +
  labs(
    title = "GSE174422: Sample-Level concordance across 128 duplicate pairs",
    x = NULL, y = NULL) +
  theme_bw(base_size = 11) +
  theme(legend.position = "none")
```

![](benchmark_dye_bias-gse174422_pairs-1.png)

``` r


df_xuetal = tibble::tribble(
  ~method,           ~`Mean centered r`, ~`Mean |delta β|`,
  "raw (Xu et al.)", 0.649,              0.028,
  "ChAMP",           0.709,              0.023,
  "Illumina",        0.743,              0.020,
  "SWAN",            0.731,              0.022,
  "Funnorm",         0.765,              0.019,
  "Noob",            0.769,              0.018,
  "WateRmelon",      0.726,              0.019,
  "RnBeads",         0.726,              0.019,
  "ENmix",           0.807,              0.015)

df_cor |>
  dplyr::summarize(
    `Mean centered r`   = mean(centered_cor),
    `Mean |delta β|` = mean(mean_abs_diff),
    .by = method) |>
  dplyr::arrange(dplyr::desc(method)) |>
  dplyr::bind_rows(df_xuetal) |>
  knitr::kable(digits = 4)
```

| method          | Mean centered r | Mean \|delta β\| |
|:----------------|----------------:|-----------------:|
| affine          |          0.7482 |           0.0179 |
| RELIC           |          0.7327 |           0.0201 |
| raw             |          0.6347 |           0.0285 |
| raw (Xu et al.) |          0.6490 |           0.0280 |
| ChAMP           |          0.7090 |           0.0230 |
| Illumina        |          0.7430 |           0.0200 |
| SWAN            |          0.7310 |           0.0220 |
| Funnorm         |          0.7650 |           0.0190 |
| Noob            |          0.7690 |           0.0180 |
| WateRmelon      |          0.7260 |           0.0190 |
| RnBeads         |          0.7260 |           0.0190 |
| ENmix           |          0.8070 |           0.0150 |

### Probe-Wise Replicate Correlation by Infinium Chemistry

``` r

res |>
  purrr::map("dens") |>
  dplyr::bind_rows(.id = "method") |>
  dplyr::mutate(method = factor(method, levels = m_levels)) |>
  ggplot(aes(x = x, y = y, color = method)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.4) +
  geom_line(linewidth = 0.9) +
  facet_wrap(vars(set), scales = "free_y", ncol = 2) +
  coord_cartesian(xlim = c(-0.25, 1)) +
  scale_color_manual(values = c(raw = "#999999", RELIC = "#d95f02", affine = "#1b9e77")) +
  labs(
    title = "GSE174422: Probe-wise correlation across 128 duplicate pairs",
    subtitle = "Sharper bimodal separation (null mode near 0, deeper 0.2-0.6 valley, higher right peak) indicates lower technical noise",
    x = "Probe-wise correlation (r)", y = "Density") +
  theme_bw(base_size = 11) +
  theme(legend.position = "inside", legend.position.inside = c(0.75, 0.25))
```

![](benchmark_dye_bias-gse174422_bimodal-1.png)

Across all 128 Sister Study duplicate pairs,
`correct_dye_bias(method = "affine")` improves both sample-level
concordance (higher centered correlation and lower mean
$`|\Delta\beta|`$) and probe-level reliability across all three probe
sets (`Type II`, `Type I Grn`, and `Type I Red`), producing a sharper
bimodal correlation distribution with a deeper 0.2–0.6 valley.

------------------------------------------------------------------------

## Standardized Methylation Mixtures (GSE174390)

### Data Preparation

``` r

idats_390 = download_geo_idats("GSE174390")

meta_390 = "GSE174390" |>
  ewastools::fetch_gse_meta() |>
  dplyr::mutate(
    methylation_level = as.numeric(`methylation level (%)`),
    .keep = "unused") |>
  dplyr::inner_join(idats_390, unmatched = "error") |>
  dplyr::arrange(methylation_level)

table(meta_390$methylation_level)
#> 
#>   0   5  10  20  40  50  60  80 100 
#>  10   3   2   3   3   2   3   3  10
```

For these synthetic cell-line mixtures, genome-wide methylation is
unimodal rather than bimodal. We compute detection p-values from
negative control probes
([`detectionP.neg()`](https://hhhh5.github.io/ewastools/reference/detectionP.md),
log10 scale) and mask observations with p \> 0.01 (`mask(-2)`).

``` r

raw_390 = meta_390$path |>
  ewastools::read_idats(quiet = TRUE) |>
  ewastools::detectionP.neg() |>
  ewastools::mask(-2)

betas_390 = list()

betas_390$raw = raw_390 |>
  ewastools::beta_values()

betas_390$RELIC = raw_390 |>
  ewastools::correct_dye_bias(method = "RELIC") |>
  ewastools::beta_values()

betas_390$affine = raw_390 |>
  ewastools::correct_dye_bias(method = "affine") |>
  ewastools::beta_values()
```

### Mixture Distributions and Mode Accuracy

``` r

betas_390 |>
  purrr::map(\(B) {
    purrr::map(seq_len(ncol(B)), \(j) {
      d = density(B[, j], na.rm = TRUE, from = 0, to = 1, n = 256)
      tibble::tibble(
        gsm      = meta_390$gsm[j],
        expected = meta_390$methylation_level[j],
        x = d$x, y = d$y)
    }) |>
    dplyr::bind_rows()
  }) |>
  dplyr::bind_rows(.id = "method") |>
  dplyr::mutate(
    method = factor(method, levels = m_levels),
    expected = factor(expected)) |>
  ggplot(aes(x = x, y = y, group = gsm, color = expected)) +
  geom_line(alpha = 0.75, linewidth = 0.45) +
  facet_wrap(vars(method), ncol = 3) +
  labs(
    title = "GSE174390: Beta-value distributions across 39 standardized methylation mixtures",
    subtitle = "Each curve is one sample colored by expected methylation level (0% to 100%)",
    x = "Beta value", y = "Density", color = "Expected (%)") +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")
```

![](benchmark_dye_bias-gse174390_densities-1.png)

``` r

beta_mode = function(x) {
  x = x[is.finite(x)]
  d = density(x, from = 0, to = 1, n = 1024, bw = 0.02)
  d$x[which.max(d$y)]
}

betas_390 |>
  purrr::map(\(B) {
    tibble::tibble(
      gsm      = meta_390$gsm,
      expected = meta_390$methylation_level / 100,
      mode_all = apply(B, 2, beta_mode))
  }) |>
  dplyr::bind_rows(.id = "method") |>
  dplyr::mutate(method = factor(method, levels = m_levels)) |>
  ggplot(aes(x = expected, y = mode_all, color = method)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  geom_jitter(width = 0.012, height = 0, alpha = 0.75, size = 2) +
  stat_summary(fun = mean, geom = "line", linewidth = 0.8) +
  scale_color_manual(values = c(raw = "#999999", RELIC = "#d95f02", affine = "#1b9e77")) +
  coord_equal(xlim = c(-0.02, 1.02), ylim = c(-0.02, 1.02)) +
  labs(
    title = "GSE174390: Observed mode vs. expected methylation",
    x = "Expected methylation proportion", y = "Observed beta-value mode", color = "Method") +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")
```

![](benchmark_dye_bias-gse174390_modes-1.png)

Because `method = "affine"` estimates its lower anchor from out-of-band
intensities (`oobG`/`oobR`), which remain invariant across 0%–100%
global methylation, it preserves strictly monotone ordering across all
nine mixture levels and achieves the tightest within-level replicate
consistency without explicit background subtraction.
