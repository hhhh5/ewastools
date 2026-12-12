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

MANIFEST_RELEASE_URL = "https://github.com/hhhh5/ewastools/releases/download/manifests-v1"

# Pinned MD5 checksums for the platform manifest `.rds` files hosted in the release archive.
# Cache filenames embed the first 8 hex chars so updating a manifest never serves a stale copy.
MANIFEST_MD5 = c(
   "27K"    = "09acd4e5439cf722392b76ee3b323435",
   "450K"   = "a0f0c0c7ab1ca06779cd0955c70f772d",
   "EPICv1" = "4c81cb16c257412f50d3ddb6840dd36e",
   "EPICv2" = "7a1577f145c0aebb17c0ecd7df215a21",
   "MSA"    = "ed9d3f92f4a26836c51279c4612ed895",
   "MOUSE"  = "206ee12e3f6af25bb989c0bf82415dea"
)

detect_platform = function(n_features) {
   i = which(n_features >= PLATFORMS$min_features & n_features <= PLATFORMS$max_features)
   if (length(i) != 1L)
      stop(sprintf("Unknown platform (number of features: %d)", n_features), call. = FALSE)
   PLATFORMS$platform[i]
}

manifest_cache_dir = function() {
   dir = getOption("ewastools.cache_dir", Sys.getenv("EWASTOOLS_CACHE_DIR", ""))
   if (!nzchar(dir)) dir = tools::R_user_dir("ewastools", "cache")
   dir
}

manifest_checksum = function(platform) {
   MANIFEST_MD5[[platform]]
}

manifest_cache_path = function(platform, cache_dir = manifest_cache_dir()) {
   hash_prefix = substr(manifest_checksum(platform), 1L, 8L)
   file.path(cache_dir, sprintf("%s-%s.rds", platform, hash_prefix))
}

#' Download and cache BeadChip manifests
#'
#' Downloads one or more platform manifest \code{.rds} files from the \code{ewastools}
#' release archive into the local user cache (verifying MD5 integrity), returning their
#' local file paths. \code{\link{read_idats}} downloads manifests automatically on first
#' use for each platform; call \code{fetch_manifest()} directly if you want to pre-populate
#' the cache (e.g., on an HPC login node before running offline jobs).
#'
#' Manifest lookup and caching can be customized via options or environment variables:
#' \itemize{
#'   \item \code{options(ewastools.manifest_dir = "/path/to/dir")} or
#'     \code{EWASTOOLS_MANIFEST_DIR}: read pre-downloaded \code{<platform>.rds} files
#'     directly without network access.
#'   \item \code{options(ewastools.cache_dir = "/path/to/cache")} or
#'     \code{EWASTOOLS_CACHE_DIR}: override the default cache directory
#'     (\code{tools::R_user_dir("ewastools", "cache")}).
#'   \item \code{options(ewastools.manifest_url = "...")}: override the download base URL.
#' }
#'
#' @param platform Character vector of platform names (\code{"27K"}, \code{"450K"},
#'   \code{"EPICv1"}, \code{"EPICv2"}, \code{"MSA"}, \code{"MOUSE"}). Defaults to all
#'   supported platforms.
#' @param overwrite Logical; if \code{TRUE}, re-download even if a cached file already exists.
#' @param quiet Logical; if \code{TRUE}, suppress download messages.
#' @return Named character vector of local file paths to the cached \code{.rds} manifests.
#' @examples
#' \dontrun{
#' # Pre-download the EPICv2 manifest into the local user cache
#' fetch_manifest("EPICv2")
#' }
#' @export
#'
fetch_manifest = function(platform = names(MANIFEST_MD5), overwrite = FALSE, quiet = FALSE) {
   checkmate::assert_subset(platform, choices = names(MANIFEST_MD5), empty.ok = FALSE)
   checkmate::assert_flag(overwrite)
   checkmate::assert_flag(quiet)

   cache_dir = manifest_cache_dir()
   if (!dir.exists(cache_dir)) {
      dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
   }
   base_url = sub("/+$", "", getOption("ewastools.manifest_url", MANIFEST_RELEASE_URL))

   # Raise download timeout to at least 300s for large (~17 MB) EPIC manifests
   old_timeout = getOption("timeout")
   on.exit(options(timeout = old_timeout), add = TRUE)
   if (is.null(old_timeout) || old_timeout < 300) {
      options(timeout = 300)
   }

   paths = stats::setNames(character(length(platform)), platform)

   for (p in platform) {
      dest = manifest_cache_path(p, cache_dir)
      expected_md5 = manifest_checksum(p)

      if (!overwrite && file.exists(dest)) {
         paths[[p]] = dest
         next
      }

      url = paste0(base_url, "/", p, ".rds")
      if (!quiet) {
         message(sprintf("Downloading %s manifest to %s ...", p, dest))
      }

      # Download into the same directory as `dest` so file.rename() is an atomic same-FS move
      tmp = tempfile(pattern = paste0(p, "_"), tmpdir = cache_dir, fileext = ".rds.tmp")
      ok = tryCatch({
         status = utils::download.file(url, destfile = tmp, mode = "wb", quiet = quiet)
         identical(status, 0L)
      }, error = function(e) {
         unlink(tmp)
         stop(sprintf(
            "Failed to download %s manifest from %s: %s\nSet options(ewastools.manifest_dir = ...) or EWASTOOLS_MANIFEST_DIR for offline use.",
            p, url, conditionMessage(e)
         ), call. = FALSE)
      })

      if (!ok || !file.exists(tmp)) {
         unlink(tmp)
         stop(sprintf("Failed to download %s manifest from %s.", p, url), call. = FALSE)
      }

      actual_md5 = unname(tools::md5sum(tmp))
      if (!identical(actual_md5, expected_md5)) {
         unlink(tmp)
         stop(sprintf(
            "MD5 checksum mismatch for %s manifest (expected %s, got %s). File discarded.",
            p, expected_md5, actual_md5
         ), call. = FALSE)
      }

      if (!file.rename(tmp, dest)) {
         # Fallback copy if rename fails (e.g. Windows overwrite quirks)
         copied = file.copy(tmp, dest, overwrite = TRUE)
         unlink(tmp)
         if (!copied) stop(sprintf("Failed to move downloaded %s manifest to %s.", p, dest), call. = FALSE)
      }

      paths[[p]] = dest
   }

   paths
}

locate_manifest = function(platform, quiet = FALSE) {
   # 1. Explicit user/offline directory override
   override_dir = getOption("ewastools.manifest_dir", Sys.getenv("EWASTOOLS_MANIFEST_DIR", ""))
   if (nzchar(override_dir)) {
      override_file = file.path(override_dir, paste0(platform, ".rds"))
      if (file.exists(override_file)) return(override_file)
   }

   # 2. Bundled manifest inside the installed package (if present)
   bundled = system.file("extdata", paste0(platform, ".rds"), package = "ewastools")
   if (nzchar(bundled) && file.exists(bundled)) return(bundled)

   # 3. Local user cache, downloading from the release archive on first use
   unname(fetch_manifest(platform, overwrite = FALSE, quiet = quiet))
}

#' Load Illumina methylation array manifest and control probes
#'
#' Lazy-loads the manifest and controls for a specified platform from a local override
#' directory, bundled \code{inst/extdata/}, or the local user cache (downloading on demand
#' via \code{\link{fetch_manifest}}), standardizes column names and index columns, and
#' caches the prepared tables in memory.
#'
#' @param platform Platform name: "27K", "450K", "EPICv1", "EPICv2", "MSA", or "MOUSE"
#' @param quiet Logical; if \code{TRUE}, suppress download messages.
#' @return A list with prepared \code{data.table} elements \code{manifest} and \code{controls}.
#' @noRd
read_manifest = function(platform, quiet = FALSE) {
   if (!exists(platform, envir = .manifest_cache, inherits = FALSE)) {
      spec = PLATFORMS[match(platform, PLATFORMS$platform), ]
      if (is.na(spec$platform))
         stop(sprintf("Unknown platform '%s'.", platform), call. = FALSE)

      rds_file = locate_manifest(platform, quiet = quiet)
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
