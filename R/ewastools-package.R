#' @import data.table
#' @importFrom graphics axis boxplot curve hist legend plot points
#' @importFrom stats coef dbeta density mad median na.omit pnorm quantile
#' @importFrom utils head read.table setTxtProgressBar txtProgressBar
NULL

# Silence R CMD check NOTEs for data.table/tidyverse NSE column names and `with(raw, ...)` bindings
utils::globalVariables(c(
   "M", "Mi", "OOBi", "U", "Ui",
   "address", "addressM", "addressU", "agreement",
   "channel", "chr", "controls", "ctrlG", "ctrlR",
   "donor1", "donor2", "group", "i", "index",
   "line", "manifest", "name", "name2", "par",
   "snps", "value", "value2", "x"
))
