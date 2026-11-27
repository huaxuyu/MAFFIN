
#' Maximal density fold change normalization
#'
#' @description
#' Sample normalization using maximal density fold change.
#'
#' @param FeatureTable Data frame with features in row and samples in column (default).
#' @param IntThreshold A numeric value indicating the feature intensity threshold. Feature is detected when its intensity larger than this value.
#' @param SampleInCol \code{TRUE} if samples are in column. \code{FALSE} if samples are in row.
#' @param output \code{TRUE} will output the result table in current working directory
#' @param OutputNormFactors \code{TRUE} will print the normalization factors after normalization
#' @param RunEvaluation \code{TRUE} will evaluate the normalization results by intragroup variation.
#' @param bwOpt \code{NA} automatically optimizes the bandwidth using the selected reference sample and \code{IntThreshold}. If no sample group has replicates, the bandwidth defaults to 0.25. A finite, positive numeric value sets the bandwidth and skips optimization.
#'
#' @details
#' \code{FeatureTable} contains measured or corrected signal intensities of metabolic features,
#' with features in row and samples in column (default). The column names should
#' be sample names, and the first row should be sample group names (e.g. control, case).\cr
#' The first column should be unique feature identifiers.
#' For group names, please use: \cr
#' "RT" for retention time column; \cr
#' "QC" for quality control samples between real samples (normal QC samples); \cr
#' "blank" for blank samples; \cr
#' "SQC_###" for serial QC samples with a certain loading amount.
#' For example, SQC_1.0 means a serial QC sample with injection volume of 1.0 uL. \cr
#' An example of \code{FeatureTable} is provided as \code{TestingData} in this package.
#'
#' @return
#' This function will return a list that contains four items if \code{RunEvaluation = TRUE}:
#' the normalized feature table, normalization factors, PRMAD of original data,
#' and PRMAD of normalized data. The last two items will not be generated if
#' \code{RunEvaluation = FALSE}. When a Quality column is present, evaluation
#' includes only features labeled \code{high}; other features retain their
#' positions in the returned PRMAD vectors with \code{NaN} values.
#'
#' @export
#'
#' @references Yu, Huaxu, and Tao Huan. "MAFFIN: Metabolomics Sample Normalization
#' Using Maximal Density Fold Change with High-Quality Metabolic Features and Corrected
#' Signal Intensities." \emph{bioRxiv} (2021).
#'
#' @examples
#' MDFCNormedTable = MDFCNorm(TestingData)


MDFCNorm = function(FeatureTable, IntThreshold=0, SampleInCol=TRUE, output=FALSE,
                    OutputNormFactors=FALSE, RunEvaluation=TRUE, bwOpt=NA){
  message("Normalization is running...")
  if (length(bwOpt) != 1 || (!is.numeric(bwOpt) && !identical(bwOpt, NA)) ||
      (!is.na(bwOpt) && (!is.finite(bwOpt) || bwOpt <= 0))) {
    stop("bwOpt must be NA or a finite, positive bandwidth.")
  }
  if (!is.numeric(IntThreshold) || length(IntThreshold) != 1 ||
      !is.finite(IntThreshold) || IntThreshold < 0) {
    stop("IntThreshold must be a finite, non-negative value.")
  }

  # Transpose FeatureTable if samples are in row
  FeatureTable = as_feature_table(FeatureTable, SampleInCol)

  # Find names of sample groups
  group_seq = tolower(as.character(FeatureTable[1,-1]))
  temp = !(group_seq=="featurequality" | group_seq=="model" | group_seq=="sqc_points")
  group_seq = group_seq[temp]

  # Convert feature intensities to numeric values
  # Remove the first row and column for downstream processing
  IntTable = FeatureTable[-1, -1, drop = FALSE]
  IntTable = IntTable[, temp, drop = FALSE]

  # Test if all cells in IntTable are numeric
  IntTable = tryCatch(intensity_matrix(IntTable),warning=function(w) w)
  if(inherits(IntTable,"warning")){
    print("Non-numeric value is found in feature intensities. Return NA.")
    return(NA)
  }

  # Find sample files
  temp = !(grepl("SQC", group_seq,ignore.case = T) | group_seq=="blank" | group_seq=="rt" | group_seq=="qc")
  sample_table = data.matrix(IntTable[, temp, drop = FALSE])
  if (!ncol(sample_table)) stop("No biological sample columns are available.")

  group_seq1 = tolower(as.character(FeatureTable[1,-1]))
  temp = !(grepl("SQC", group_seq1,ignore.case = T) | group_seq1=="blank" | group_seq1=="rt" | group_seq1=="qc" |
             group_seq1=="featurequality" | group_seq1=="model" | group_seq1=="sqc_points")
  FeatureTable_index = (2:ncol(FeatureTable))[c(temp)]
  group_vector = as.character(FeatureTable[1,FeatureTable_index])

  if (is.na(bwOpt) && all(table(group_vector) == 1)) {
    bwOpt = 0.25
  }

  # Only use high-quality features if labeled
  quality_exist = !is.null(FeatureTable$Quality)
  if (quality_exist) {
    hq_table = sample_table[FeatureTable$Quality[-1] %in% "high", , drop = FALSE]
  } else{
    hq_table = sample_table
  }
  if (!nrow(hq_table)) stop("No high-quality features are available for normalization.")


  # Find the reference file with the most detected features
  f_number = c()
  for (i in 1:ncol(hq_table)) {
    f_number[i] = sum(hq_table[,i] > IntThreshold)
  }

  # Normalization Main
  # Data matrix for normalized data

  ref_index = which.max(f_number)
  ref_file = as.numeric(hq_table[, ref_index])

  if (is.na(bwOpt)) {
    best_bw = bw_opt(hq_table, group_vector, ref_index = ref_index,
                     IntThreshold = IntThreshold)
    message(paste0("The bandwidth is optimized to ", best_bw, "."))
  } else {
    best_bw = bwOpt
    message(paste0("The bandwidth is set to ", best_bw, "."))
  }

  f = c()

  for (i in 1:ncol(sample_table)) {
    if(i == ref_index){
      f[i] = 1
      next
    }
    # Use the commonly detected features for normalization
    fc_seq = common_fold_changes(as.numeric(hq_table[,i]), ref_file, IntThreshold)
    d = density(log2(fc_seq), bw = best_bw)
    norm_factor = 2^d$x[which.max(d$y)]
    validate_norm_factors(norm_factor, 1)
    f[i] = norm_factor
    FeatureTable[-1,FeatureTable_index[i]] = as.numeric(FeatureTable[-1,FeatureTable_index[i]]) / norm_factor
  }
  names(f) = colnames(sample_table)

  if (RunEvaluation) {
    pRMAD_each1 = c()
    pRMAD_each2 = c()
    pRSD_each1 = c()
    pRSD_each2 = c()
    for (i in 1:(nrow(FeatureTable)-1)) {
      if (quality_exist) {
        if(!FeatureTable$Quality[i+1] %in% "high"){
          pRMAD_each1[i] = NaN
          pRMAD_each2[i] = NaN
          pRSD_each1[i] = NaN
          pRSD_each2[i] = NaN
          next
        }
      }

      d1 = as.numeric(sample_table[i,])
      d2 = as.numeric(FeatureTable[i+1, FeatureTable_index])
      pRMAD_each1[i] = pooled_rMAD(d1, group_vector)
      pRMAD_each2[i] = pooled_rMAD(d2, group_vector)
      pRSD_each1[i] = pooled_rsd(d1, group_vector)
      pRSD_each2[i] = pooled_rsd(d2, group_vector)
    }
    pRMAD1 = round(median(pRMAD_each1[is.finite(pRMAD_each1)]), digits = 4)
    pRMAD2 = round(median(pRMAD_each2[is.finite(pRMAD_each2)]), digits = 4)
    message(paste0("The median of PRMAD changed from ",
                   pRMAD1, " to ", pRMAD2, " after normalization."))

    pRSD1 = round(median(pRSD_each1[is.finite(pRSD_each1)]), digits = 4)
    pRSD2 = round(median(pRSD_each2[is.finite(pRSD_each2)]), digits = 4)
    message(paste0("The median of PRSD changed from ",
                   pRSD1, " to ", pRSD2, " after normalization."))
  }


  if (output) {
    write.csv(FeatureTable, "normalized data table.csv", row.names = F)
  }

  if (OutputNormFactors) {
    message("Normalization factors:")
    cat(round(f, digits = 3))
  }
  results = list(FeatureTable, f)
  names(results) = c("NormedTable", "NormFactor")
  if (RunEvaluation) {
    results = list(FeatureTable, f, pRMAD_each1, pRMAD_each2)
    names(results) = c("NormedTable", "NormFactor", "OriPRMAD", "NormedPRMAD")
  }
  message("Normalization is done.")
  return(results)
}
