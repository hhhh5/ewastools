#' Fetch sample metadata for a GEO Series (GSE)
#'
#' @description Download and parse sample-level metadata for a Gene Expression Omnibus (GEO)
#' Series accession.
#'
#' @author Jonathan Heiss
#' @param acc Character string specifying a GEO Series accession (e.g., \code{"GSE174422"}).
#'
#' @return A \code{\link[tibble]{tibble}} with one row per sample (\code{gsm}), parsed sample characteristics,
#'   and (when available) \code{red} and \code{grn} IDAT file URLs.
#'
#' @examples
#' \dontrun{
#' meta = fetch_gse_meta("GSE174390")
#' head(meta)
#' }
#' @export
#'
fetch_gse_meta = function(acc) {
  checkmate::assert_string(acc, pattern = "^GSE\\d+$")

  # Query GEO's brief SOFT text endpoint for all GSM records belonging to the series
  url = sprintf("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=%s&targ=gsm&form=text&view=brief", acc)

  lines = tryCatch(
    readLines(url, warn = FALSE),
    error = function(e) {
      stop(sprintf("Failed to download GEO metadata for '%s': %s", acc, conditionMessage(e)),
           call. = FALSE)
    }
  )

  # Split the flat SOFT text into one character vector per `^SAMPLE = GSM...` block
  blocks = split(lines, cumsum(stringr::str_detect(lines, "^\\^SAMPLE = GSM")))
  names(blocks) = purrr::map_chr(blocks, 1L) |> stringr::str_extract("GSM\\d+")

  blocks |>
    purrr::map(\(x) tibble::tibble(line = x)) |>
    dplyr::bind_rows(.id = "gsm") |>
    # Split each SOFT line into key (`name`) and value on the first " = " delimiter
    tidyr::separate_wider_delim(line, delim = " = ", names = c("name", "value"),
      too_many = "merge", too_few = "align_start") |>
    # Drop the block header line and strip SOFT `!Sample_` prefix and `_ch1` channel suffix
    dplyr::filter(name != "^SAMPLE") |>
    dplyr::mutate(
      name = stringr::str_remove(name, "^!Sample_"),
      name = stringr::str_remove(name, "_ch1$")) |>
    # Keep core sample metadata, characteristics, and supplementary file links
    dplyr::filter(name %in% c("title", "source_name", "type", "platform_id",
      "organism", "characteristics", "treatment_protocol", "supplementary_file")) |>
    # Label Red and Green IDAT supplementary file URLs and rewrite ftp:// to https://
    dplyr::mutate(
      value = dplyr::if_else(name == "supplementary_file",
                             stringr::str_replace(value, "^ftp://", "https://"),
                             value),
      name = dplyr::case_when(
        name == "supplementary_file" & stringr::str_detect(value, "(?i)_Red\\.idat") ~ "red",
        name == "supplementary_file" & stringr::str_detect(value, "(?i)_Grn\\.idat") ~ "grn",
        TRUE ~ name)) |>
    # Split `key: value` pairs for `characteristics`
    tidyr::separate_wider_delim(value, delim = ": ",
      names = c("name2", "value2"), too_many = "merge", too_few = "align_end",
      cols_remove = FALSE) |>
    dplyr::mutate(
      value = dplyr::if_else(name == "characteristics" & !is.na(name2), value2, value),
      name  = dplyr::if_else(name == "characteristics" & !is.na(name2), name2,  name),
      name2 = NULL, value2 = NULL) |>
    tidyr::pivot_wider(values_fn = \(x) paste(x, collapse = "; "))
}