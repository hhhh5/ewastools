# Benchmark: Sample tracking and Cell Type Deconvolution

This vignette demonstrates two quality control benchmarks using the
public dataset **GSE250556**, which contains repeated technical
replicates across multiple subjects:

- **Sample Tracking and Mix-up Detection:** Inferring donor identity
  from SNP probes to verify concordance between records and genetic
  fingerprints
  ([`call_genotypes()`](https://hhhh5.github.io/ewastools/reference/call_genotypes.md),
  [`enumerate_sample_donors()`](https://hhhh5.github.io/ewastools/reference/check_snp_agreement.md)).
- **Cell Type Deconvolution Reproducibility:** Assessing the consistency
  of leukocyte composition estimation
  ([`estimateLC()`](https://hhhh5.github.io/ewastools/reference/cell_composition.md))
  across technical replicates.

``` r

library(ggplot2)
```

## Helper for downloading raw IDATs

Download/parse sample metadata from GEO and download the .idats from GEO
if not already present.

``` r

# Reuse local ewastools-data directory when pre-compiling inside vignettes/
data_root = if (dir.exists("../../ewastools-data/GSE250556_RAW")) "../../ewastools-data" else "."

download_geo_idats = function(acc, root = data_root) {
  out_dir = file.path(root, paste0(acc, "_RAW"))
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
      gsm  = stringr::str_extract(basename(path), "^GSM\\d+"))
}
```

------------------------------------------------------------------------

## Data Preparation

``` r

idats_556 = download_geo_idats("GSE250556")

meta_556 = "GSE250556" |>
  ewastools::fetch_gse_meta() |>
  dplyr::mutate(
    gsm,
    subject_id = stringr::str_extract(title, "subject[A-Z]"),
    .keep = "none") |>
  dplyr::inner_join(idats_556, unmatched = "error")
```

``` r

raw_556 = meta_556$path |>
  ewastools::read_idats(quiet = TRUE)
```

------------------------------------------------------------------------

## Benchmark 1: Sample Tracking and Mix-up Detection

Illumina DNA methylation microarrays contain a panel of SNP (single
nucleotide polymorphism) probes (prefixed with `rs`). These probes can
be used to call genotypes and verify that samples collected from the
same individual share the same genetic profile.

``` r

# Identify SNP probes in manifest
snps = raw_556$manifest$index[raw_556$manifest$probe_type == "rs"]

# Calculate beta values for SNPs
M_snps = raw_556$M[snps, , drop = FALSE]
U_snps = raw_556$U[snps, , drop = FALSE]
beta_snps = M_snps / (M_snps + U_snps + 100)

# Call genotypes and cluster samples by shared donor profile
genotypes = ewastools::call_genotypes(beta_snps, learn = FALSE)
meta_556$donor_id = ewastools::enumerate_sample_donors(genotypes)

# Verify mapping between metadata subjects and methylation-inferred donors
meta_556 |>
  dplyr::count(subject_id, donor_id) |>
  knitr::kable()
```

| subject_id | donor_id |   n |
|:-----------|---------:|----:|
| subjectA   |        1 |  16 |
| subjectB   |        2 |  16 |
| subjectC   |        3 |  16 |
| subjectD   |        4 |  16 |

As shown in the table above, all replicates for each subject group
together into a unique inferred donor ID, confirming that there were no
sample mislabelings or mix-ups.

------------------------------------------------------------------------

## Benchmark 2: Reproducibility of Cell Type Deconvolution

Whole blood consists of heterogeneous cell populations. Cell type
deconvolution estimates the proportion of major leukocyte cell types
from DNA methylation profiles. Across technical replicates of the same
biological sample, cell type estimates should show high consistency and
minimal variance.

### Pre-processing and Leukocyte Composition

Before estimating cell proportions (`ref = "HRS"`), we apply detection
p-value masking and dye-bias correction:

``` r

LC = raw_556 |>
  ewastools::detectionP() |>
  ewastools::mask(0.01) |>
  ewastools::correct_dye_bias() |>
  ewastools::beta_values() |>
  ewastools::estimateLC(ref = "HRS")

cell_types = colnames(LC)
meta_556 = dplyr::bind_cols(meta_556, tibble::as_tibble(LC))

LC |>
  head() |>
  knitr::kable(digits = 4)
```

| NE | EO | BA | MO | EM_CT | CM_CT | E_CT | N_CT | EM_HT | CM_HT | E_HT | N_HT | B | DC | NK |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.4926 | 0.0315 | 0 | 0.0823 | 0.0258 | 0.0066 | 0.0549 | 0.0656 | 0 | 0.0857 | 0.0000 | 0.0734 | 0.0212 | 0 | 0.0430 |
| 0.4198 | 0.0526 | 0 | 0.1169 | 0.0216 | 0.0131 | 0.0477 | 0.0613 | 0 | 0.1251 | 0.0000 | 0.1039 | 0.0224 | 0 | 0.0000 |
| 0.2144 | 0.0758 | 0 | 0.1567 | 0.0000 | 0.0001 | 0.0920 | 0.0489 | 0 | 0.1007 | 0.0057 | 0.1432 | 0.0594 | 0 | 0.0515 |
| 0.5141 | 0.0374 | 0 | 0.0596 | 0.0155 | 0.0081 | 0.0952 | 0.0193 | 0 | 0.0840 | 0.0169 | 0.0970 | 0.0080 | 0 | 0.0255 |
| 0.5345 | 0.0283 | 0 | 0.0719 | 0.0317 | 0.0052 | 0.0452 | 0.0609 | 0 | 0.0915 | 0.0000 | 0.0661 | 0.0157 | 0 | 0.0414 |
| 0.5398 | 0.0268 | 0 | 0.0719 | 0.0353 | 0.0070 | 0.0410 | 0.0584 | 0 | 0.0814 | 0.0000 | 0.0707 | 0.0160 | 0 | 0.0422 |

### Visualizing Deconvolution Reproducibility

``` r

meta_556 |>
  tidyr::pivot_longer(
    cols = dplyr::all_of(cell_types),
    names_to = "cell_type", values_to = "proportion") |>
  ggplot(aes(x = subject_id, y = proportion, color = subject_id)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.5) +
  geom_jitter(width = 0.15, size = 1.8, alpha = 0.8) +
  scale_y_continuous(trans = "log10") +
  facet_wrap(vars(cell_type), scales = "free_y") +
  labs(
    title = "GSE250556: Cell type deconvolution across technical replicates",
    subtitle = "Leukocyte composition estimates (HRS reference) grouped by subject",
    x = "Subject ID",
    y = "Estimated proportion (log10 scale)",
    color = "Subject") +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "none",
    strip.text = element_text(face = "bold", size = 10),
    axis.text.x = element_text(angle = 45, hjust = 1))
#> Warning in transformation$transform(x): NaNs produced
#> Warning in scale_y_continuous(trans = "log10"): log-10 transformation
#> introduced infinite values.
#> Warning in transformation$transform(x): NaNs produced
#> Warning in scale_y_continuous(trans = "log10"): log-10 transformation
#> introduced infinite values.
#> Warning: Removed 127 rows containing non-finite outside the scale range
#> (`stat_boxplot()`).
#> Warning: Removed 69 rows containing missing values or values outside the scale
#> range (`geom_point()`).
```

![](benchmark_gse250556-plot_replicates-1.png)

The plot illustrates high consistency across technical replicates within
each subject, demonstrating robust reproducibility for
[`estimateLC()`](https://hhhh5.github.io/ewastools/reference/cell_composition.md).
