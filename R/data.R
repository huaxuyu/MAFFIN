#' Example metabolic feature intensity table
#'
#' Data included with MAFFIN to demonstrate feature selection, intensity
#' correction, normalization, and evaluation. The first row contains sample
#' group labels. Remaining rows contain measured metabolic features.
#'
#' @format A data frame with 2,093 rows and 51 columns. The first column holds
#'   feature identifiers and the second contains retention times. Remaining
#'   columns hold biological samples, blank samples, quality-control samples,
#'   and serial quality-control samples. Group labels in the first row identify
#'   the role of each column.
#' @usage data(TestingData)
"TestingData"

#' Example metabolic feature intensity table (legacy name)
#'
#' The example data distributed under the legacy name \code{FeatureTable}.
#' See \code{\link{TestingData}} for the input format and column roles.
#'
#' @format A data frame with 2,093 rows and 51 columns, including a first row
#'   of sample group labels and a first column of feature identifiers.
#' @usage data(FeatureTable)
"FeatureTable"
