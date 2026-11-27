# This is to store the internal functions in MAFFIN package

# Keep tabular dimensions and column names for either input orientation.
as_feature_table = function(FeatureTable, SampleInCol) {
  if (!SampleInCol) FeatureTable = t(FeatureTable)
  FeatureTable = as.data.frame(FeatureTable, stringsAsFactors = FALSE,
                               check.names = FALSE)
  if (nrow(FeatureTable) < 2 || ncol(FeatureTable) < 2) {
    stop("FeatureTable must contain group labels, features, and sample columns.")
  }
  FeatureTable[] = lapply(FeatureTable, as.character)
  FeatureTable
}

intensity_matrix = function(IntTable) {
  result = as.matrix(data.frame(lapply(IntTable, as.numeric), check.names = FALSE))
  if (!ncol(result) || any(!is.finite(result))) {
    stop("Feature intensities must be finite numeric values in at least one sample column.")
  }
  result
}

validate_norm_factors = function(factors, n_samples) {
  if (!is.numeric(factors) || length(factors) != n_samples ||
      any(!is.finite(factors) | factors <= 0)) {
    stop("Normalization factors must contain one finite, positive value per sample.")
  }
}

common_fold_changes = function(sample, reference, IntThreshold = 0) {
  detected = is.finite(sample) & is.finite(reference) &
    sample > max(0, IntThreshold) & reference > max(0, IntThreshold)
  ratios = sample[detected] / reference[detected]
  ratios = ratios[is.finite(ratios) & ratios > 0]
  if (!length(ratios)) {
    stop("No commonly detected high-quality features between a sample and its reference.")
  }
  ratios
}

# Calculate the pooled relative median absolute deviation
pooled_rMAD = function(data, group_vector) {
  unique_g = unique(group_vector)
  degrees = length(group_vector) - length(unique_g)
  if (degrees <= 0 || any(!is.finite(data)) || mean(data) == 0) return(NaN)
  pMAD = 0
  for (i in seq_along(unique_g)) {
    d = data[group_vector == unique_g[i]]
    if (length(d) < 2) next
    pMAD = pMAD + (length(d)-1)*mad(d)^2
  }
  pMAD = sqrt(pMAD / degrees)
  prMAD = pMAD / mean(data)
  return(prMAD)
}


# Calculate the pooled relative standard deviation
pooled_rsd = function(data, group_vector) {
  unique_g = unique(group_vector)
  degrees = length(group_vector) - length(unique_g)
  if (degrees <= 0 || any(!is.finite(data)) || mean(data) == 0) return(NaN)
  psd = 0
  for (i in seq_along(unique_g)) {
    d = data[group_vector == unique_g[i]]
    if (length(d) < 2) next
    psd = psd + (length(d)-1)*var(d)
  }
  psd = sqrt(psd / degrees)
  prsd = psd / mean(data)
  return(prsd)
}


# Optimize bandwidth
bw_opt = function(df, group_vector, bw_seq = seq(0.1,10,0.1),
                   ref_index = 1L, IntThreshold = 0) {
  if (!length(bw_seq) || any(!is.finite(bw_seq) | bw_seq <= 0)) {
    stop("Candidate bandwidth values must be finite and positive.")
  }
  if (length(ref_index) != 1 || is.na(ref_index) ||
      !ref_index %in% seq_len(ncol(df))) stop("Invalid reference sample index.")
  sample_indices = setdiff(seq_len(ncol(df)), ref_index)
  # Use exactly the same reference and detected features as final normalization.
  log_ratios = lapply(sample_indices, function(i) {
    log2(common_fold_changes(df[, i], df[, ref_index], IntThreshold))
  })
  message("Optimizing bandwidth...")
  pb = txtProgressBar(min = 0, max = length(bw_seq), style = 3)
  on.exit(close(pb))
  pRMAD = c()

  for (b in seq_along(bw_seq)) {
    opt_df = df
    for (j in seq_along(sample_indices)) {
      i = sample_indices[j]
      d = density(log_ratios[[j]], bw = bw_seq[b])
      norm_factor = 2^d$x[which.max(d$y)]
      opt_df[,i] = as.numeric(df[,i]) / norm_factor
    }
    pRMAD_each = c()
    for (i in seq_len(nrow(opt_df))) {
      sample_data = as.numeric(opt_df[i,])
      pRMAD_each[i] = pooled_rMAD(sample_data, group_vector)
    }
    pRMAD[b] = median(pRMAD_each[is.finite(pRMAD_each)])
    setTxtProgressBar(pb, b)
  }
  if (!any(is.finite(pRMAD))) {
    stop("Bandwidth cannot be optimized without finite within-group variation.")
  }
  pRMAD[!is.finite(pRMAD)] = Inf
  return(bw_seq[which.min(pRMAD)])
}

#Create function for cross-validation
cross_validation = function(intensity_seq,conc_seq,order_number) {
  # Each split holds out two points and needs at least three training points.
  if (length(intensity_seq) < 5 || sd(intensity_seq) == 0) return(0)
  order_number = min(order_number, length(intensity_seq) - 3L)
  comparison_result = c()
  for (p in 2:(length(intensity_seq)-3)) {
    for (q in (p+2):(length(intensity_seq)-1)) {
      real_FC = conc_seq[q]/conc_seq[p]

      valid_data1 = as.numeric(intensity_seq[p])
      valid_data2 = as.numeric(intensity_seq[q])

      training_intensity_seq = intensity_seq[-c(p,q)]
      training_conc_seq = conc_seq[-c(p,q)]

      #Uncalibrated Ratio
      Uncali_FC = as.numeric(valid_data2/valid_data1)

      #Linear regression
      Linear_valid_data = calibrate_intensity(training_intensity_seq,training_conc_seq,1,c(valid_data1,valid_data2))
      Linear_calibrated_FC = Linear_valid_data[[1]][2]/Linear_valid_data[[1]][1]

      #Quadratic regression
      if(order_number >= 2){
        Quadratic_valid_data = calibrate_intensity(training_intensity_seq,training_conc_seq,2,c(valid_data1,valid_data2))
        Quadratic_Calibrated_FC = Quadratic_valid_data[[1]][2]/Quadratic_valid_data[[1]][1]
      } else{Quadratic_Calibrated_FC = Inf}


      #Cubic regression if order number is 3
      if(order_number >= 3){
        Cubic_valid_data = calibrate_intensity(training_intensity_seq,training_conc_seq,3,c(valid_data1,valid_data2))
        Cubic_Calibrated_FC = Cubic_valid_data[[1]][2]/Cubic_valid_data[[1]][1]
      } else{Cubic_Calibrated_FC = Inf}

      FC_diff = abs(c(Uncali_FC,Linear_calibrated_FC,Quadratic_Calibrated_FC,Cubic_Calibrated_FC)-real_FC)
      FC_diff[!is.finite(FC_diff)] = Inf
      if (any(is.finite(FC_diff))) {
        comparison_result = c(comparison_result, which.min(FC_diff))
      }
    }
  }
  if (!length(comparison_result)) return(0)
  #Use lower order of regression if two models show same performance in cross-cvalidation
  return(as.numeric(names(sort(table(comparison_result),decreasing=TRUE)[1]))-1)
}


# Create function for MS signal calibration
# Need to input selected QC intensities, selected QC concentrations, regression model, and intensities for calibration
calibrate_intensity = function(s_QC_int, s_QC_conc, model_level, real_intensities){

  if(model_level != 0){
    calibrated_intensity = c()

    Re_coeff = lm(as.numeric(s_QC_int) ~ poly(s_QC_conc, model_level, raw = T))$coefficients

    for (int in 1:length(real_intensities)) {
      cali_int = 0
      if(real_intensities[int] == 0) {
        calibrated_intensity = c(calibrated_intensity,cali_int)
        next
      }
      Re_equation = polynom::polynomial(c(Re_coeff[1]-real_intensities[int],Re_coeff[2:length(Re_coeff)]))
      All_solutions = solve(Re_equation)
      All_solutions = Re(All_solutions[which(Im(All_solutions) == 0)])

      pre_cali_int = (All_solutions[All_solutions < tail(s_QC_conc,1) & All_solutions > 0])

      if(length(pre_cali_int) == 0){pre_cali_int = (All_solutions[All_solutions < 1.5*tail(s_QC_conc,1)])}
      if(length(pre_cali_int) == 0){pre_cali_int = (All_solutions[All_solutions < 2*tail(s_QC_conc,1)])}
      if(length(pre_cali_int) != 0){cali_int = max(pre_cali_int)}

      if(model_level == 1){cali_int = All_solutions}

      if(cali_int<0){cali_int = real_intensities[int]/s_QC_int[1]*s_QC_conc[1]}
      calibrated_intensity = c(calibrated_intensity,cali_int)
    }
    calibrated_intensity = list(calibrated_intensity)} else {calibrated_intensity = list(real_intensities)}

  return(calibrated_intensity)
}
