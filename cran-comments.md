## Test environments
* local Ubuntu 26.04.1 LTS, R 4.6.2
* win-builder (R-devel)
* GitHub Actions (ubuntu-latest, R-release)

## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission.
* Possibly misspelled words in DESCRIPTION (`Epigenome`, `Heiss`, `MSA`,
  `epigenetic`, `methylation`) are domain terms and an author surname and are
  spelled correctly.
* `minfi` (in `Suggests`) is a Bioconductor package
  (<https://bioconductor.org/packages/minfi/>) used conditionally via
  `requireNamespace("minfi", quietly = TRUE)` in `detectionP.minfi()`.

## Notes for CRAN reviewers
* Large Illumina BeadChip manifests, necessary to load the data,
  are stored as .rds files (~48 MB total) and hosted on GitHub Releases.
  These are downloaded on demand with MD5 verification into
  `tools::R_user_dir("ewastools", "cache")` when `read_idats()` or
  `fetch_manifest()` is called by the user. All CRAN tests and examples run
  offline using `tempdir()` and do not write to the user's home filespace.
