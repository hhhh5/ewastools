# ewastools: a quality control toolset for the Illumina Infinium DNA methylation platforms [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.7329019.svg)](https://doi.org/10.5281/zenodo.7329019)

The following functionality is offered for the 27K, 450K, EPIC(v1/v2),
MSA and Mouse (experimental) BeadChips:

- Screen for problematic samples, e.g. failed assays, mislabeled or
  contaminated samples (`control_metrics`, `check_sex`, `snp_outliers`,
  `check_snp_agreement`).
- Compute detection p-values and mask respective data points
  (`detectionP`, `mask`).
- Preprocess the data (`correct_dye_bias`, `beta_values`).
- Estimate leukocyte composition (`estimateLC`) and epigenetic scores
  (`methylation_score`).

**Vignettes:** - Recommended QC workflow:
<https://hhhh5.github.io/ewastools/articles/exemplary_ewas.html> -
Sample tracking and cell type deconvolution benchmark (`GSE250556`):
<https://hhhh5.github.io/ewastools/articles/benchmark_gse250556.html> -
Dye-bias correction benchmark (`GSE174422` and `GSE174390`):
<https://hhhh5.github.io/ewastools/articles/benchmark_dye_bias.html>

Package documentation is available at
<https://hhhh5.github.io/ewastools/>.

An open access paper describing the quality checks implemented in this
package in detail is available at
<http://doi.org/10.1186/s13148-018-0504-1>. A vignette demonstrating the
application of quality control checks on a public dataset is provided as
well.

A second paper (open access) describing the improved detection p-values
implemented in `ewastools` can be found at
<https://doi.org/10.1186/s13148-019-0615-3>.

**For installation please run
`devtools::install_github("hhhh5/ewastools")`**
