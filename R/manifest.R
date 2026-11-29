.manifest_cache = new.env(parent = emptyenv())

# Supported BeadChip platforms and their IDAT feature (`nSNPsRead`) count ranges.
# Ranges accommodate minor bead-count changes across Illumina DMAP/scanner revisions
# while staying disjoint from other Illumina arrays (e.g. Allergy at 54700-54800,
# EPIC+ at 1055583).
PLATFORMS = tibble::tribble(
   ~platform, ~min_features, ~max_features, ~chr,    ~mapinfo,
   "27K",       55200L,        55400L,      "chr36", "mapinfo36",
   "450K",     622000L,       623000L,      "chr37", "mapinfo37",
   "EPICv1",  1032000L,      1033000L,      "chr38", "mapinfo38", # early EPIC scan type
   "EPICv1",  1050000L,      1053000L,      "chr38", "mapinfo38", # current EPIC scan type
   "EPICv2",  1105000L,      1105300L,      "chr38", "mapinfo38",
   "MSA",      384400L,       384600L,      "chr38", "mapinfo38",
   "MOUSE",    315000L,       362000L,      "chr",   "mapinfo"
)

detect_platform = function(n_features) {
   i = which(n_features >= PLATFORMS$min_features & n_features <= PLATFORMS$max_features)
   if (length(i) != 1L)
      stop(sprintf("Unknown platform (number of features: %d)", n_features), call. = FALSE)
   PLATFORMS$platform[i]
}

#' Load Illumina methylation array manifest and control probes
#'
#' Lazy-loads the manifest and controls for a specified platform from \code{inst/extdata/},
#' standardizes column names and index columns, and caches the result in memory.
#'
#' @param platform Platform name: "27K", "450K", "EPICv1", "EPICv2", "MSA", or "MOUSE"
#' @return A list with prepared \code{data.table} elements \code{manifest} and \code{controls}.
#' @noRd
read_manifest = function(platform) {
   if (!exists(platform, envir = .manifest_cache, inherits = FALSE)) {
      spec = PLATFORMS[match(platform, PLATFORMS$platform), ]
      if (is.na(spec$platform))
         stop(sprintf("Unknown platform '%s'.", platform), call. = FALSE)

      rds_file = system.file("extdata", paste0(platform, ".rds"), package = "ewastools")
      if (!nzchar(rds_file) || !file.exists(rds_file))
         stop(sprintf("Manifest for platform '%s' not found.", platform), call. = FALSE)

      m = readRDS(rds_file)
      setDT(m$manifest)
      setDT(m$controls)

      # Harmonize chromosome and mapping coordinate column names
      setnames(m$manifest, c(spec$chr, spec$mapinfo), c("chr", "mapinfo"))

      m$manifest[, index := seq_len(.N)]
      m$controls[, index := seq_len(.N)]

      # Row indices within the channel-specific out-of-band matrices (`oobR` for Grn, `oobG` for Red)
      m$manifest[channel == "Grn", OOBi := seq_len(.N)]
      m$manifest[channel == "Red", OOBi := seq_len(.N)]

      assign(platform, m, envir = .manifest_cache)
   }
   get(platform, envir = .manifest_cache, inherits = FALSE)
}
