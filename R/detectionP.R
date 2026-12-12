#' @title Detection p-values
#' @description Detection p-values assess whether the signal from a given probe is significantly
#' different from background noise.
#'
#' \code{detectionP()} is the recommended approach that generates realistic p-values as described in Heiss and Just, 2019.
#' It estimates the background signal based on the opposite signal at
#' completely methylated and completely unmethylated probes.
#'
#' \code{detectionP.neg()} follows the approach used in GenomeStudio, which computes p-values based on the
#' intensities of negative control probes (yielding unrealistically small p-values).
#'
#' \code{detectionP.minfi()} provides an implementation for \code{RGChannelSet} objects as used in the \code{minfi} package.
#'
#' \code{eval_detP_cutoffs()} generates a plot showing the number of undetected chrY probes among
#' male and female subjects for various p-value thresholds, in order to empirically choose a threshold.
#'
#' Finally, \code{mask()} masks all observations with detection p-values above a specified threshold,
#' i.e., sets the corresponding intensities in \code{M} and \code{U} to \code{NA}.
#'
#' @author Jonathan Heiss
#' @param raw Output of \code{\link{read_idats}}. Must include component \code{detP} for
#' \code{mask()} and \code{eval_detP_cutoffs()}.
#' @param threshold p-value threshold above which observations are set to \code{NA}. Must be on the
#' same scale as \code{raw$detP}, i.e., on the log10 scale if p-values were computed with \code{detectionP.neg()}.
#' @param males,females Column indices of male and female subjects.
#' @param rgSet A \code{minfi} \code{RGChannelSet} object.
#'
#' @return For \code{detectionP()} and \code{detectionP.neg()}, a modified \code{raw} list object with a
#' \code{detP} component (a matrix of detection p-values) added. \code{detectionP()} computes p-values
#' on the linear scale, whereas \code{detectionP.neg()} returns p-values on the log10 scale.
#' If the data was imported with \code{on_disk = TRUE}, \code{detP} is an \code{ff} object.
#' @return For \code{detectionP.minfi()}, a matrix of detection p-values with probe IDs as row names.
#' @return For \code{mask()}, a modified \code{raw} list object with undetected observations set to \code{NA}.
#' @return For \code{eval_detP_cutoffs()}, Plot of the 90\% quantile (males) and 10\% quantile (females) of the number of undetected
#' chrY probes for each p-value cut-off.
#'
#' @references{Heiss JA, Just AC. Improved filtering of DNA methylation microarray data by detection
#' p-values and its impact on downstream analyses. Clinical Epigenetics (2019) 11:15}
#' @examples
#' \dontrun{
#' raw = read_idats("9976861004_R01C01") |>
#'   detectionP() |>
#'   mask(0.01)
#' }
#' @rdname detectionP
#' @export
#'
detectionP = function(raw)
{
   checkmate::assert_list(raw)
   checkmate::assert_names(names(raw), must.include = c("manifest", "M", "U"))

   with(raw, {

      if (inherits(M, "ff")) {
         detP = ff::ff(NA_real_, dim = c(nrow(U), ncol(U)))
      } else {
         detP = matrix(NA_real_, nrow = nrow(U), ncol = ncol(U))
      }

      iR = manifest[channel == "Red" , index]
      iG = manifest[channel == "Grn" , index]
      i2 = manifest[channel == "Both", index]
        
      for(j in seq_len(ncol(M))){

         beta = M[,j]/(U[,j]+M[,j])
            
         # Red color channel
         # Locate the peaks (summits) of the beta distribution for (un)methylated sites
         sR = summits(beta[iR])

         # Pick 1000 CpG sites closest to the peaks:
         # sR[2] is the methylated peak. Observations near it provide the unmethylated background signal.
         bkgU = head(order(abs(beta[iR]-sR[2])), n = 1000)
         # sR[1] is the unmethylated peak. Observations near it provide the methylated background signal.
         bkgM = head(order(abs(beta[iR]-sR[1])), n = 1000)

         bkgU = iR[bkgU]
         bkgM = iR[bkgM]

         # Compute median and median absolute deviation (MAD) for these background signals
         muUR = median(U[bkgU, j], na.rm = TRUE)
         muMR = median(M[bkgM, j], na.rm = TRUE)

         sdUR = mad(U[bkgU, j], na.rm = TRUE)
         sdMR = mad(M[bkgM, j], na.rm = TRUE)

         # Green color channel: repeat background estimation
         sG = summits(beta[iG])

         bkgU = head(order(abs(beta[iG]-sG[2])), n = 1000)
         bkgM = head(order(abs(beta[iG]-sG[1])), n = 1000)

         bkgU = iG[bkgU]
         bkgM = iG[bkgM]

         muUG = median(U[bkgU,j], na.rm = TRUE)
         muMG = median(M[bkgM,j], na.rm = TRUE)

         sdUG = mad(U[bkgU,j], na.rm = TRUE)
         sdMG = mad(M[bkgM,j], na.rm = TRUE)

         # Calculate detection p-values using normal cumulative distribution function (pnorm)
         # for the combined M + U intensities, comparing them against the sum of the background distributions.
         # Type II probes read U in red and M in green, so their background combines UR and MG.
         detP[iR,j] = pnorm(U[iR,j]+M[iR,j],mean=muUR+muMR,sd=sqrt(sdUR^2+sdMR^2),lower.tail=FALSE)
         detP[iG,j] = pnorm(U[iG,j]+M[iG,j],mean=muUG+muMG,sd=sqrt(sdUG^2+sdMG^2),lower.tail=FALSE)
         detP[i2,j] = pnorm(U[i2,j]+M[i2,j],mean=muUR+muMG,sd=sqrt(sdUR^2+sdMG^2),lower.tail=FALSE)

      }
      
      raw$detP = detP
      return(raw)
   })
}

#' @rdname detectionP
#' @export
#'
detectionP.neg = function(raw)
{
   checkmate::assert_list(raw)
   checkmate::assert_names(names(raw), must.include = c("manifest", "M", "U", "controls", "ctrlG", "ctrlR"))

   with(raw, {

      bkgR = bkgG = controls[group == "NEGATIVE",index] 

      bkgR = ctrlR[bkgR,,drop=FALSE]
      bkgG = ctrlG[bkgG,,drop=FALSE]

      muG = apply(bkgG,2,median,na.rm=TRUE)
      sdG = apply(bkgG,2,mad   ,na.rm=TRUE)

      muR = apply(bkgR,2,median,na.rm=TRUE) 
      sdR = apply(bkgR,2,mad   ,na.rm=TRUE) 

      if (inherits(M, "ff")) {
         detP = ff::ff(NA_real_, dim = c(nrow(U), ncol(U)))
      } else {
         detP = matrix(NA_real_, nrow = nrow(U), ncol = ncol(U))
      }

      # Total signal U + M sums two background distributions (2*mu, sqrt(2)*sd within one channel;
      # muR + muG, sqrt(sdR^2 + sdG^2) across channels). Return log10 p-values via `log.p = TRUE`
      # to avoid floating-point underflow to 0.

      # Red channel probes
      i = manifest[channel == "Red" ,index] 
      for(j in seq_len(ncol(M)))  
         detP[i,j] = pnorm(U[i, j] + M[i, j], mean = 2 * muR[j], sd = sqrt(2) * sdR[j],
                           lower.tail = FALSE, log.p = TRUE) / log(10)
     
      # Green channel probes
      i = manifest[channel == "Grn" ,index] 
      for(j in seq_len(ncol(M)))  
         detP[i,j] = pnorm(U[i, j] + M[i, j], mean = 2 * muG[j], sd = sqrt(2) * sdG[j],
                           lower.tail = FALSE, log.p = TRUE) / log(10)
     
      # Type II probes (both channels)
      i = manifest[channel == "Both",index] 
      for(j in seq_len(ncol(M))) 
         detP[i,j] = pnorm(U[i, j] + M[i, j], mean = muR[j] + muG[j], sd = sqrt(sdR[j]^2 + sdG[j]^2),
                           lower.tail = FALSE, log.p = TRUE) / log(10)

      raw$detP = detP
      return(raw)
   })
}



#' @rdname detectionP
#' @export
#'
mask = function(raw,threshold)
{
   checkmate::assert_list(raw)
   checkmate::assert_names(names(raw), must.include = c("M", "U", "detP"))
   checkmate::assert_number(threshold)
    
   for (j in seq_len(ncol(raw$M))) {
     undetected = which(raw$detP[, j] > threshold)
     raw$U[undetected, j] = NA_real_
     raw$M[undetected, j] = NA_real_
   }

   return(raw)
}

#' @rdname detectionP
#' @export
#'
eval_detP_cutoffs = function(raw,males=NULL,females=NULL){

   checkmate::assert_list(raw)
   checkmate::assert_names(names(raw), must.include = c("manifest", "detP"))
   checkmate::assert_integerish(males, lower = 1, upper = ncol(raw$detP), min.len = 1, any.missing = FALSE)
   checkmate::assert_integerish(females, lower = 1, upper = ncol(raw$detP), min.len = 1, any.missing = FALSE)

   # Females lack chrY (true negatives, should be undetected) while males carry chrY (true positives,
   # should be detected), so comparing female 10% vs. male 90% quantiles measures cutoff separation.
   chrY = raw$manifest[forcats::fct_match(chr, "chrY"), index]
   chrY = raw$detP[chrY, , drop = FALSE]

   cutoffs = c(1, 0.5, 0.1, 0.05, 0.01, 0.001, 0.0001)

   tmp = sapply(cutoffs,function(t){ colSums(chrY > t,na.rm=TRUE) })
     males = apply(tmp[  males, , drop = FALSE], 2, quantile, prob = 0.9)
   females = apply(tmp[females, , drop = FALSE], 2, quantile, prob = 0.1)

   # Plot the quantiles of undetected chr Y probes
   plot  (-log10(cutoffs),females,ylim=c(0,nrow(chrY)),ylab='Chr Y # undetected ',xlab='p-value cutoff',xaxt="n")
   points(-log10(cutoffs),males,pch=3)
   axis(1,at=-log10(cutoffs),labels=cutoffs)
   legend('topleft',pch=c(3,1),legend=c('Male 90% Quantile','Female 10% Quantile'))
   invisible(NULL)
}

#' @rdname detectionP
#' @export
#'
detectionP.minfi = function(rgSet)
{
   if (!requireNamespace("minfi", quietly = TRUE))
      stop("Package 'minfi' is required for 'detectionP.minfi()'.")

   checkmate::assert_class(rgSet, "RGChannelSet")

   locusNames = minfi::getManifestInfo(rgSet, "locusNames")
   detP = matrix(NA_real_,ncol=ncol(rgSet),nrow=length(locusNames),dimnames = list(locusNames, colnames(rgSet)))

   i2 = minfi::getProbeInfo(rgSet, type = "II")
   iR = minfi::getProbeInfo(rgSet, type = "I-Red")
   iG = minfi::getProbeInfo(rgSet, type = "I-Green")

   i2 = as.data.table(as.data.frame(i2))
   iR = as.data.table(as.data.frame(iR))
   iG = as.data.table(as.data.frame(iG))

   betas   = minfi::getBeta(rgSet)
   betasIr = betas[iR$Name, , drop = FALSE]
   betasIg = betas[iG$Name, , drop = FALSE]
   rm(betas)

   reds   = minfi::getRed(rgSet)
   greens = minfi::getGreen(rgSet)
   rm(rgSet)

   muUR = muMR = muUG = muMG = numeric(ncol(detP))
   sdUR = sdMR = sdUG = sdMG = numeric(ncol(detP))

   for(j in seq_len(ncol(detP))){

      sR = summits(betasIr[,j])
      sG = summits(betasIg[,j])

      # Red channel (AddressA = unmethylated bead, AddressB = methylated bead)
      bkgU = head(order(abs(betasIr[,j]-sR[2])), n = 1000)
      bkgM = head(order(abs(betasIr[,j]-sR[1])), n = 1000)

      bkgU = iR$AddressA[bkgU]
      bkgM = iR$AddressB[bkgM]

      bkgU = reds[bkgU,j]
      bkgM = reds[bkgM,j]

      muUR[j] = median(bkgU,na.rm=TRUE)
      muMR[j] = median(bkgM,na.rm=TRUE)

      sdUR[j] = mad(bkgU,na.rm=TRUE)
      sdMR[j] = mad(bkgM,na.rm=TRUE)

      # Green channel
      bkgU = head(order(abs(betasIg[,j]-sG[2])), n = 1000)
      bkgM = head(order(abs(betasIg[,j]-sG[1])), n = 1000)

      bkgU = iG$AddressA[bkgU]
      bkgM = iG$AddressB[bkgM]

      bkgU = greens[bkgU,j]
      bkgM = greens[bkgM,j]

      muUG[j] = median(bkgU,na.rm=TRUE)
      muMG[j] = median(bkgM,na.rm=TRUE)

      sdUG[j] = mad(bkgU,na.rm=TRUE)
      sdMG[j] = mad(bkgM,na.rm=TRUE)
   }

   # Vectorized over the full probe-by-sample matrix: `rep(..., each = nrow)` aligns per-sample
   # background parameters with R's column-major matrix layout. Type II probes share `AddressA`
   # across red (U) and green (M).
   detP[iR$Name,] = pnorm(reds  [iR$AddressA,]+reds  [iR$AddressB,], mean=rep(muUR+muMR,each=nrow(iR)), sd=rep(sqrt(sdUR^2+sdMR^2),each=nrow(iR)), lower.tail=FALSE)
   detP[iG$Name,] = pnorm(greens[iG$AddressA,]+greens[iG$AddressB,], mean=rep(muUG+muMG,each=nrow(iG)), sd=rep(sqrt(sdUG^2+sdMG^2),each=nrow(iG)), lower.tail=FALSE)
   detP[i2$Name,] = pnorm(reds  [i2$AddressA,]+greens[i2$AddressA,], mean=rep(muUR+muMG,each=nrow(i2)), sd=rep(sqrt(sdUR^2+sdMG^2),each=nrow(i2)), lower.tail=FALSE)

   detP
}

#' Return peaks of beta-value distribution
#'
#' Return the locations of the two peaks (completely methylated and unmethylated CpG sites)
#' of the beta-value distribution.
#'
#' @param beta Numeric vector of beta-values.
#' @return A numeric vector of length 2 containing the locations of the lower (unmethylated)
#' and upper (methylated) summits.
#' @noRd
summits = function (beta)
{
   # Compute kernel density estimation with fixed bandwidth
   d = density(beta, bw = 0.01, na.rm = TRUE)

   # Divide beta-values into unmethylated (< 0.4) and methylated (> 0.6) regions
   l = which(d$x < 0.4)
   u = which(d$x > 0.6)

   # Find coordinates of the maximum density value in each region
   l = l[which.max(d$y[l])]
   u = u[which.max(d$y[u])]

   # Return the corresponding x-coordinates (beta-values)
   d$x[c(l, u)]
}