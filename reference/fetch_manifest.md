# Download and cache BeadChip manifests

Downloads one or more platform manifest `.rds` files from the
`ewastools` release archive into the local user cache (verifying MD5
integrity), returning their local file paths.
[`read_idats`](https://hhhh5.github.io/ewastools/reference/read_idats.md)
downloads manifests automatically on first use for each platform; call
`fetch_manifest()` directly if you want to pre-populate the cache (e.g.,
on an HPC login node before running offline jobs).

## Usage

``` r
fetch_manifest(
  platform = names(MANIFEST_MD5),
  overwrite = FALSE,
  quiet = FALSE
)
```

## Arguments

- platform:

  Character vector of platform names (`"27K"`, `"450K"`, `"EPICv1"`,
  `"EPICv2"`, `"MSA"`, `"MOUSE"`). Defaults to all supported platforms.

- overwrite:

  Logical; if `TRUE`, re-download even if a cached file already exists.

- quiet:

  Logical; if `TRUE`, suppress download messages.

## Value

Named character vector of local file paths to the cached `.rds`
manifests.

## Details

Manifest lookup and caching can be customized via options or environment
variables:

- `options(ewastools.manifest_dir = "/path/to/dir")` or
  `EWASTOOLS_MANIFEST_DIR`: read pre-downloaded `<platform>.rds` files
  directly without network access.

- `options(ewastools.cache_dir = "/path/to/cache")` or
  `EWASTOOLS_CACHE_DIR`: override the default cache directory
  (`tools::R_user_dir("ewastools", "cache")`).

- `options(ewastools.manifest_url = "...")`: override the download base
  URL.

## Examples

``` r
if (FALSE) { # \dontrun{
# Pre-download the EPICv2 manifest into the local user cache
fetch_manifest("EPICv2")
} # }
```
