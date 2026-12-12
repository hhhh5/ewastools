# Epigenetic scores and clocks

Compute published DNA methylation scores and epigenetic clocks from a
matrix of beta-values.

## Usage

``` r
episcore(beta, model)
```

## Arguments

- beta:

  Matrix (or `ff` matrix) of beta-values with probe IDs as row names and
  samples as columns.

- model:

  Character string naming the model to compute. Supported models are:

  - `"horvath2013"`: Multi-tissue epigenetic age (years; 353 CpGs)
    \[1\].

  - `"hannum2013"`: Adult blood chronological age (years; 71 CpGs)
    \[2\].

  - `"knight2016"`: Cord-blood gestational age (weeks; 148 CpGs) \[3\].

  - `"bohlin2016"`: Cord-blood gestational age (days; 96 CpGs) \[4\].

  - `"reese2017"`: Cord-blood maternal smoking score (26 CpGs) \[5\].

  - `"horvath2018"`: Skin & blood epigenetic age (years; 391 CpGs)
    \[6\].

  - `"phenoage2018"`: Phenotypic biological age (years; 513 CpGs) \[7\].

  - `"zhang2019"`: Blood chronological age, Elastic Net (years; 514
    CpGs; per-sample z-standardized betas) \[8\].

  - `"lee2019"`: Placental gestational age, RPC (weeks; 1,125 CpGs)
    \[9\].

  - `"dnamtl2019"`: Estimated leukocyte telomere length (kb; 140 CpGs)
    \[10\].

  - `"pedbe2020"`: Pediatric buccal epigenetic age (years; 94 CpGs)
    \[11\].

  - `"haftorn2021"`: Cord-blood EPIC gestational age (days; 176 CpGs)
    \[12\].

## Value

A named numeric vector of calculated scores, one per sample (column of
`beta`).

## Note

While `ewastools` itself is dedicated to the public domain (CC0),
bundled model coefficients are reproduced from their original
open-access publications and remain subject to their respective
citations and any underlying institutional patent terms for commercial
diagnostic use.

## References

\[1\] Horvath S. DNA methylation age of human tissues and cell types.
Genome Biology. 2013;14:R115. DOI:10.1186/gb-2013-14-10-r115

\[2\] Hannum G, et al. Genome-wide methylation profiles reveal
quantitative views of human aging rates. Molecular Cell.
2013;49(2):359-67. DOI:10.1016/j.molcel.2012.10.016

\[3\] Knight AK, et al. An epigenetic clock for gestational age at birth
based on blood methylation data. Genome Biology. 2016;17:206.
DOI:10.1186/s13059-016-1068-z

\[4\] Bohlin J, et al. Prediction of gestational age based on
genome-wide differentially methylated regions. Genome Biology.
2016;17:207. DOI:10.1186/s13059-016-1063-4

\[5\] Reese SE, et al. DNA methylation score as a biomarker in newborns
for sustained maternal smoking during pregnancy. Environmental Health
Perspectives. 2017;125(4):760-6. DOI:10.1289/EHP333

\[6\] Horvath S, et al. Epigenetic clock for skin and blood cells
applied to Hutchinson Gilford Progeria Syndrome and ex vivo studies.
Aging. 2018;10(7):1758-75. DOI:10.18632/aging.101508

\[7\] Levine ME, et al. An epigenetic biomarker of aging for lifespan
and healthspan. Aging. 2018;10(4):573-91. DOI:10.18632/aging.101414

\[8\] Zhang Q, et al. Improved precision of epigenetic clock estimates
across tissues and its implication for biological ageing. Genome
Medicine. 2019;11:54. DOI:10.1186/s13073-019-0667-1

\[9\] Lee Y, et al. Placental epigenetic clocks: estimating gestational
age using placental DNA methylation levels. Aging. 2019;11(12):4238-53.
DOI:10.18632/aging.102049

\[10\] Lu AT, et al. DNA methylation-based estimator of telomere length.
Aging. 2019;11(16):5895-923. DOI:10.18632/aging.102173

\[11\] McEwen LM, et al. The PedBE clock accurately estimates DNA
methylation age in pediatric buccal cells. PNAS. 2020;117(38):23329-35.
DOI:10.1073/pnas.1820843116

\[12\] Haftorn KL, et al. An EPIC predictor of gestational age and its
application to newborns conceived by assisted reproductive technologies.
Clinical Epigenetics. 2021;13:82. DOI:10.1186/s13148-021-01055-z

## Examples

``` r
# Compute a score on a small synthetic beta matrix using the reese2017 probes
csv = system.file("extdata", "reese2017.csv", package = "ewastools")
probes = data.table::fread(csv, skip = "probe_id")$probe_id[-1]
set.seed(1)
beta = matrix(runif(length(probes) * 2), nrow = length(probes), ncol = 2,
              dimnames = list(probes, c("sample1", "sample2")))
episcore(beta, "reese2017")
#>    sample1    sample2 
#>   4.035469 -25.568029 
```
