# Package index

## Import & Data Management

Import IDAT files, manage sample subsets, and fetch manifests or GEO
metadata.

- [`read_idats()`](https://hhhh5.github.io/ewastools/reference/read_idats.md)
  : Read .idat files
- [`drop_samples()`](https://hhhh5.github.io/ewastools/reference/drop_samples.md)
  : Drop samples
- [`fetch_manifest()`](https://hhhh5.github.io/ewastools/reference/fetch_manifest.md)
  : Download and cache BeadChip manifests
- [`fetch_gse_meta()`](https://hhhh5.github.io/ewastools/reference/fetch_gse_meta.md)
  : Fetch sample metadata for a GEO Series (GSE)

## Quality Control

Screen assays using BeadArray controls, detection p-values, and sex
checks.

- [`sample_qc()`](https://hhhh5.github.io/ewastools/reference/sample_qc.md)
  : Per-sample quality control summary
- [`control_metrics()`](https://hhhh5.github.io/ewastools/reference/control_metrics.md)
  [`sample_failure()`](https://hhhh5.github.io/ewastools/reference/control_metrics.md)
  : Quality control metrics
- [`detectionP()`](https://hhhh5.github.io/ewastools/reference/detectionP.md)
  [`detectionP.neg()`](https://hhhh5.github.io/ewastools/reference/detectionP.md)
  [`mask()`](https://hhhh5.github.io/ewastools/reference/detectionP.md)
  [`eval_detP_cutoffs()`](https://hhhh5.github.io/ewastools/reference/detectionP.md)
  [`detectionP.minfi()`](https://hhhh5.github.io/ewastools/reference/detectionP.md)
  : Detection p-values
- [`check_sex()`](https://hhhh5.github.io/ewastools/reference/check_sex.md)
  [`predict_sex()`](https://hhhh5.github.io/ewastools/reference/check_sex.md)
  : Infer the sex of sample donors

## Preprocessing

Correct dye bias and compute methylation beta-values.

- [`correct_dye_bias()`](https://hhhh5.github.io/ewastools/reference/Preprocessing.md)
  [`beta_values()`](https://hhhh5.github.io/ewastools/reference/Preprocessing.md)
  : Dye-bias correction and beta-values

## Genotyping & Sample Tracking

Call SNP probe genotypes to detect contamination and verify sample
identity.

- [`call_genotypes()`](https://hhhh5.github.io/ewastools/reference/call_genotypes.md)
  [`snp_outliers()`](https://hhhh5.github.io/ewastools/reference/call_genotypes.md)
  : Genotype calling
- [`check_snp_agreement()`](https://hhhh5.github.io/ewastools/reference/check_snp_agreement.md)
  [`enumerate_sample_donors()`](https://hhhh5.github.io/ewastools/reference/check_snp_agreement.md)
  : Check agreement of genetic fingerprint between samples

## Cell Composition & Epigenetic Scores

Estimate cell-type proportions and compute epigenetic clocks and scores.

- [`estimateLC()`](https://hhhh5.github.io/ewastools/reference/cell_composition.md)
  : Cell composition estimation
- [`episcore()`](https://hhhh5.github.io/ewastools/reference/episcore.md)
  : Epigenetic scores and clocks
