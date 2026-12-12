#' Read .idat files
#' 
#' @description Import and annotate the data from .idat files.
#' 
#' @param idat_files Character vector of relative or absolute filepaths without
#' "_Grn.idat" and "_Red.idat" suffixes.
#' IDATs for red and green channel must have the same prefix and be stored in the same folder.
#' Gzipped files (".idat.gz") are supported as well.
#'
#' E.g., a sample with the files "file/path/sample1_Red.idat" and
#' "file/path/sample1_Grn.idat" would be passed as "file/path/sample1".
#'
#' All .idat files are assumed to be from the same platform.
#'
#' @param quiet If \code{TRUE}, suppresses the progress bar (useful for RMarkdown scripts).
#' @param on_disk If \code{TRUE}, data will be stored on disk using the \code{ff} package.
#'    This will be slower but enables processing datasets larger than memory.
#' @param extended If \code{TRUE}, also import the bead-level standard deviation (\code{S}, \code{T})
#'    and bead-count (\code{N}, \code{V}) matrices. Defaults to \code{FALSE}, which halves peak
#'    memory usage while still masking zero-bead observations as \code{NA}.
#'
#' @return A list containing
#' \item{platform}{Name of the BeadChip (27K/450K/EPICv1/EPICv2/MSA/MOUSE)}
#' \item{manifest}{A data.table describing the probes}
#' \item{M}{Intensities of probes targeting methylated sequences}
#' \item{U}{Intensities of probes targeting unmethylated sequences}
#' \item{S}{Standard deviations of the bead intensities underlying \code{M} (only if \code{extended = TRUE})}
#' \item{T}{Standard deviations of the bead intensities underlying \code{U} (only if \code{extended = TRUE})}
#' \item{N}{Number of beads from which average intensities in \code{M} were derived (only if \code{extended = TRUE})}
#' \item{V}{Number of beads from which average intensities in \code{U} were derived (only if \code{extended = TRUE})}
#' \item{controls}{A data.table describing the control probes}
#' \item{ctrlG}{Intensities of the control probes in the green color channel}
#' \item{ctrlR}{Intensities of the control probes in the red color channel}
#' \item{ctrlN}{Number of beads underlying the control probe intensities}
#' \item{oobG}{List of matrices \code{M} and \code{U} with out-of-band intensities in the green
#'   color channel (of Infinium type I probes measured in the red color channel)}
#' \item{oobR}{List of matrices \code{M} and \code{U} with out-of-band intensities in the red
#'   color channel (of Infinium type I probes measured in the green color channel)}
#' \item{meta}{A tibble with sample metadata: \code{sample_id} (file name without path), scan
#'   \code{date} and \code{time}, Sentrix \code{barcode} and \code{position}}
#'
#' The intensity matrices have one row per probe (in the order of \code{manifest}) and one column
#' per sample. If \code{on_disk = TRUE}, they are \code{ff} objects (except for control probes).
#' 
#' @examples
#' \dontrun{
#' read_idats('9976861004_R01C01')
#' }
#'
#' @export
#'
read_idats = function(idat_files, quiet = FALSE, on_disk = FALSE, extended = FALSE)
{
   checkmate::assert_character(idat_files, min.len = 1, any.missing = FALSE)
   checkmate::assert_flag(quiet)
   checkmate::assert_flag(on_disk)
   checkmate::assert_flag(extended)

   if (on_disk) {
      if(!requireNamespace("ff", quietly = TRUE))
         stop("Package 'ff' is required but not installed.")
   }

   zipped = !file.exists(paste0(idat_files, "_Grn.idat"))
   suffix = ifelse(zipped, ".idat.gz", ".idat")

   ex = file.exists(paste0(idat_files,"_Grn",suffix)) & file.exists(paste0(idat_files,"_Red",suffix))
   if (!all(ex)) stop("Some .idat files are missing")

   ## How many different features/bead types are there?
   # All idats are assumed to be from the same platform.
   # (Consider that Type I probes have each two different beads)
   P = illuminaio::readIDAT(paste0(idat_files[1], "_Grn", suffix[1]))$nSNPsRead
   if (!quiet)
      message(sprintf("Number of features: %d", P))

   ## Pick appropriate manifest
   # We assume that all .idats use the same platform; they can differ slightly in #features
   platform = detect_platform(P)

   # Deep-copy cached tables so in-place mutations below do not alter `.manifest_cache`
   m = read_manifest(platform, quiet = quiet)
   manifest = copy(m$manifest)
   controls = copy(m$controls)

   I = nrow(manifest)
   J = length(idat_files)

   # Allocate the matrices that will hold the data
   if (on_disk) {

      # Methylated (M) and unmethylated (U) signal intensities
      # ("double" because these intensities will be adjusted)
      M = ff::ff(vmode = "double",  dim = c(I, J))
      U = ff::ff(vmode = "double",  dim = c(I, J))

      if (extended) {
         # Standard deviations for the methylated (S) and unmethylated (T) intensities
         S = ff::ff(vmode = "integer", dim = c(I, J))
         T = ff::ff(vmode = "integer", dim = c(I, J))
         # Number of beads underlying methylated (N) and unmethylated (V) intensities
         N = ff::ff(vmode = "integer", dim = c(I, J))
         V = ff::ff(vmode = "integer", dim = c(I, J))
      }

      oobG = list(
         M = ff::ff(vmode = "double", dim = c(manifest[channel == "Red", .N], J)),
         U = ff::ff(vmode = "double", dim = c(manifest[channel == "Red", .N], J)))

      oobR = list(
         M = ff::ff(vmode = "double", dim = c(manifest[channel == "Grn", .N], J)),
         U = ff::ff(vmode = "double", dim = c(manifest[channel == "Grn", .N], J)))

   } else {

      # Methylated (M) and unmethylated (U) signal intensities
      # ("double" because these intensities will be adjusted)
      M = U = matrix(NA_real_, nrow = I, ncol = J)

      if (extended) {
         # Standard deviations for the methylated (S) and unmethylated (T) intensities
         S = T = matrix(NA_integer_, nrow = I, ncol = J)
         # Number of beads underlying methylated (N) and unmethylated (V) signal intensities
         N = V = matrix(NA_integer_, nrow = I, ncol = J)
      }

      oobG = list(
         M = matrix(NA_real_, nrow = manifest[channel == "Red", .N], ncol = J),
         U = matrix(NA_real_, nrow = manifest[channel == "Red", .N], ncol = J))

      oobR = list(
         M = matrix(NA_real_, nrow = manifest[channel == "Grn", .N], ncol = J),
         U = matrix(NA_real_, nrow = manifest[channel == "Grn", .N], ncol = J))
   }

   # Signal intensities of control probes
   # (as their number is low, these will be always stored in memory, even for `on_disk == TRUE`)
   ctrlG = ctrlR = matrix(NA_real_, nrow = nrow(controls), ncol = J)
   ctrlN = matrix(NA_integer_, nrow = nrow(controls), ncol = J)

   if (!quiet) pb = txtProgressBar(min = 0, max = J, style = 3)

   barcodes  = rep(NA_character_, J)
   positions = rep(NA_character_, J)
   dates     = rep(NA_character_, J)

   COL_MEAN   = 1L
   COL_SD     = 2L
   COL_NBEADS = 3L

   prev_idat_order = NULL

   for (j in seq_len(J)) {

      red = illuminaio::readIDAT(paste0(idat_files[j], "_Red", suffix[j]))
      grn = illuminaio::readIDAT(paste0(idat_files[j], "_Grn", suffix[j]))

      idat_order = red$MidBlock
      if(!identical(idat_order, grn$MidBlock)) stop("Red and green .idat files do not agree!")

      barcodes [j] = red$Barcode
      positions[j] = red$Unknowns$MostlyA # illuminaio stores Sentrix position (e.g. "R01C01") here

      # Row 2 of RunInfo holds the scan timestamp (row 1 is decode); sometimes absent
      if (NROW(red$RunInfo) > 1) dates[j] = red$RunInfo[2,1]

      # Recompute address-to-row indices only when a sample's bead order (`MidBlock`) changes
      if (!identical(idat_order, prev_idat_order)) {
         manifest[,Ui := match(addressU, idat_order)]
         manifest[,Mi := match(addressM, idat_order)]
         controls[, i := match(address , idat_order)]

         # Type II probes ("Both") use one bead (`addressU`) read in both channels, so Mi shares Ui
         setindexv(manifest,"channel")
         manifest["Both", Mi := Ui, on = "channel"]

         iR = manifest["Red",  on = "channel"]
         iG = manifest["Grn",  on = "channel"]
         i2 = manifest["Both", on = "channel"]

         prev_idat_order = idat_order
      }

      # Probes with zero beads on the chip (result of random chip assembly)
      # are set to intensity zero in the .idat files; mark them as missing (NA).
      # Standard deviations require at least two bead observations.
      # Mask in-memory per-sample vectors before writing to U/M/oob/S/T so each
      # target column is written only once (important when on_disk = TRUE / ff).

      ## Type I Red probes
      nU = red$Quants[iR$Ui, COL_NBEADS]
      nM = red$Quants[iR$Mi, COL_NBEADS]
      zU = which(nU == 0L)
      zM = which(nM == 0L)

      u_val = red$Quants[iR$Ui, COL_MEAN]; u_val[zU] = NA
      m_val = red$Quants[iR$Mi, COL_MEAN]; m_val[zM] = NA
      U[iR$index, j] = u_val
      M[iR$index, j] = m_val

      oob_u = grn$Quants[iR$Ui, COL_MEAN]; oob_u[zU] = NA
      oob_m = grn$Quants[iR$Mi, COL_MEAN]; oob_m[zM] = NA
      oobG$U[iR$OOBi, j] = oob_u
      oobG$M[iR$OOBi, j] = oob_m

      if (extended) {
         t_sd = red$Quants[iR$Ui, COL_SD]; t_sd[which(nU < 2L)] = NA_integer_
         s_sd = red$Quants[iR$Mi, COL_SD]; s_sd[which(nM < 2L)] = NA_integer_
         T[iR$index, j] = t_sd
         V[iR$index, j] = nU
         S[iR$index, j] = s_sd
         N[iR$index, j] = nM
      }

      ## Type I Green probes
      nU = grn$Quants[iG$Ui, COL_NBEADS]
      nM = grn$Quants[iG$Mi, COL_NBEADS]
      zU = which(nU == 0L)
      zM = which(nM == 0L)

      u_val = grn$Quants[iG$Ui, COL_MEAN]; u_val[zU] = NA
      m_val = grn$Quants[iG$Mi, COL_MEAN]; m_val[zM] = NA
      U[iG$index, j] = u_val
      M[iG$index, j] = m_val

      oob_u = red$Quants[iG$Ui, COL_MEAN]; oob_u[zU] = NA
      oob_m = red$Quants[iG$Mi, COL_MEAN]; oob_m[zM] = NA
      oobR$U[iG$OOBi, j] = oob_u
      oobR$M[iG$OOBi, j] = oob_m

      if (extended) {
         t_sd = grn$Quants[iG$Ui, COL_SD]; t_sd[which(nU < 2L)] = NA_integer_
         s_sd = grn$Quants[iG$Mi, COL_SD]; s_sd[which(nM < 2L)] = NA_integer_
         T[iG$index, j] = t_sd
         V[iG$index, j] = nU
         S[iG$index, j] = s_sd
         N[iG$index, j] = nM
      }

      ## Type II probes (measured in both channels: Red for Unmethylated, Green for Methylated)
      nU = red$Quants[i2$Ui, COL_NBEADS]
      nM = grn$Quants[i2$Mi, COL_NBEADS]

      u_val = red$Quants[i2$Ui, COL_MEAN]; u_val[which(nU == 0L)] = NA
      m_val = grn$Quants[i2$Mi, COL_MEAN]; m_val[which(nM == 0L)] = NA
      U[i2$index, j] = u_val
      M[i2$index, j] = m_val

      if (extended) {
         t_sd = red$Quants[i2$Ui, COL_SD]; t_sd[which(nU < 2L)] = NA_integer_
         s_sd = grn$Quants[i2$Mi, COL_SD]; s_sd[which(nM < 2L)] = NA_integer_
         T[i2$index, j] = t_sd
         V[i2$index, j] = nU
         S[i2$index, j] = s_sd
         N[i2$index, j] = nM
      }

      ## Control probes
      # Not keeping the SD for control probes ATM
      cN = red$Quants[controls$i, COL_NBEADS]
      zC = which(cN == 0L)
      cR = red$Quants[controls$i, COL_MEAN]; cR[zC] = NA
      cG = grn$Quants[controls$i, COL_MEAN]; cG[zC] = NA
      ctrlR[controls$index, j] = cR
      ctrlG[controls$index, j] = cG
      ctrlN[controls$index, j] = cN

      if(!quiet) setTxtProgressBar(pb, j)

   }

   if(!quiet) close(pb)

   # Extract sample IDs from the file names (using the last portion of the path)
   sample_ids = basename(idat_files)
   ts = lubridate::mdy_hms(dates, tz = "UTC", locale = "C", quiet = TRUE)

   meta = tibble::tibble(
       sample_id = sample_ids
      ,date = as.IDate(ts, tz = "UTC")
      ,time = as.ITime(ts, tz = "UTC")
      ,barcode = barcodes
      ,position = positions
      )

   raw = if (extended) {
      list(
          platform = platform
         ,manifest = manifest
         ,U = U, T = T, V = V
         ,M = M, S = S, N = N
         ,controls = controls
         ,ctrlG = ctrlG, ctrlR = ctrlR, ctrlN = ctrlN
         ,oobG = oobG, oobR = oobR
         ,meta = meta
      )
   } else {
      list(
          platform = platform
         ,manifest = manifest
         ,U = U, M = M
         ,controls = controls
         ,ctrlG = ctrlG, ctrlR = ctrlR, ctrlN = ctrlN
         ,oobG = oobG, oobR = oobR
         ,meta = meta
      )
   }

   return(raw)
}

#' Drop samples
#' @description Drop samples from the object returned by \code{read_idats()}.
#'    Used for removing samples that failed quality control before computing
#'    beta-values.
#'
#' @param raw Output of \code{\link{read_idats}}.
#' @param j Indices (column numbers) of the samples to drop.
#'
#' @return A modified \code{raw} object without the dropped samples.
#'
#' @examples
#' \dontrun{
#' raw = read_idats(c("sample1", "sample2"))
#' raw = drop_samples(raw, 2L)
#' }
#'
#' @export
#'
drop_samples = function(raw, j = NULL){

   checkmate::assert_list(raw)
   checkmate::assert_names(names(raw), must.include = c("U", "M", "ctrlG", "ctrlR", "ctrlN", "oobG", "oobR", "meta"))

   if (is.logical(j)) j = which(j)
   if (is.null(j) || length(j) == 0L) return(raw)

   drop_cols = function(x, j) {
      if (!inherits(x, "ff")) {
         return(x[, -j, drop = FALSE])
      }

      # ff matrices do not support negative column subsetting directly, so copy kept columns
      # into a newly allocated on-disk matrix
      cols_to_keep = setdiff(seq_len(ncol(x)), j)
      res = ff::ff(vmode = ff::vmode(x), dim = c(nrow(x), length(cols_to_keep)))
      for (k in seq_along(cols_to_keep)) {
         res[, k] = x[, cols_to_keep[k]]
      }
      rownames(res) = rownames(x)
      colnames(res) = colnames(x)[cols_to_keep]
      return(res)
   }

   raw$U = drop_cols(raw$U, j)
   raw$M = drop_cols(raw$M, j)

   for (field in c("T", "S", "V", "N", "detP")) {
      if (!is.null(raw[[field]]))
         raw[[field]] = drop_cols(raw[[field]], j)
   }

   raw$ctrlG = drop_cols(raw$ctrlG, j)
   raw$ctrlR = drop_cols(raw$ctrlR, j)
   raw$ctrlN = drop_cols(raw$ctrlN, j)

   raw$oobG$M = drop_cols(raw$oobG$M, j)
   raw$oobG$U = drop_cols(raw$oobG$U, j)
   raw$oobR$M = drop_cols(raw$oobR$M, j)
   raw$oobR$U = drop_cols(raw$oobR$U, j)

   raw$meta = raw$meta[-j, , drop = FALSE]

   return(raw)
}
