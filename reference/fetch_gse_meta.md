# Fetch sample metadata for a GEO Series (GSE)

Download and parse sample-level metadata for a Gene Expression Omnibus
(GEO) Series accession.

## Usage

``` r
fetch_gse_meta(acc)
```

## Arguments

- acc:

  Character string specifying a GEO Series accession (e.g.,
  `"GSE174422"`).

## Value

A [`tibble`](https://tibble.tidyverse.org/reference/tibble.html) with
one row per sample (`gsm`), parsed sample characteristics, and (when
available) `red` and `grn` IDAT file URLs.

## Author

Jonathan Heiss

## Examples

``` r
if (FALSE) { # \dontrun{
meta = fetch_gse_meta("GSE174390")
head(meta)
} # }
```
