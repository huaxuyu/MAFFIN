library(MAFFIN)

bw_opt = getFromNamespace("bw_opt", "MAFFIN")
pooled_rMAD = getFromNamespace("pooled_rMAD", "MAFFIN")
pooled_rsd = getFromNamespace("pooled_rsd", "MAFFIN")
cross_validation = getFromNamespace("cross_validation", "MAFFIN")

expect_equal = function(actual, expected, tolerance = 1e-8) {
  stopifnot(isTRUE(all.equal(actual, expected, tolerance = tolerance,
                            check.attributes = FALSE)))
}
expect_error = function(expr, pattern) {
  error = tryCatch({ force(expr); NULL }, error = identity)
  stopifnot(inherits(error, "error"), grepl(pattern, conditionMessage(error)))
}
quiet = function(expr) {
  invisible(capture.output(value <- suppressMessages(force(expr))))
  value
}
feature_table = function(x, groups = rep("case", ncol(x)), quality = NULL) {
  x = as.matrix(x)
  result = data.frame(Feature = c("Group", paste0("f", seq_len(nrow(x)))),
                      rbind(groups, x), check.names = FALSE,
                      stringsAsFactors = FALSE)
  names(result)[-1] = paste0("sample", seq_len(ncol(x)))
  if (!is.null(quality)) result$Quality = c("FeatureQuality", quality)
  result
}
methods = list(
  MDFC = function(x, ...) MDFCNorm(x, bwOpt = 0.5, ...),
  Median = MedianNorm, Sum = SumNorm, PQN = PQNNorm,
  Quantile = QuantileNorm,
  Factors = function(x, ...) NormByFactors(x, rep(1, 4), ...)
)

# An independent bandwidth oracle using the chosen reference and threshold.
bandwidth_oracle = function(x, groups, ref, threshold = 0,
                            candidates = seq(0.1, 10, 0.1)) {
  scores = vapply(candidates, function(bw) {
    factors = vapply(seq_len(ncol(x)), function(j) {
      if (j == ref) return(1)
      use = x[, j] > threshold & x[, ref] > threshold
      d = density(log2(x[use, j] / x[use, ref]), bw = bw)
      2^d$x[which.max(d$y)]
    }, numeric(1))
    normalized = sweep(x, 2, factors, "/")
    values = apply(normalized, 1, function(row) {
      pieces = split(row, groups)
      numerator = sum(vapply(pieces, function(g) {
        (length(g) - 1) * mad(g)^2
      }, numeric(1)))
      sqrt(numerator / (length(row) - length(pieces))) / mean(row)
    })
    median(values[is.finite(values)])
  }, numeric(1))
  candidates[which.min(scores)]
}

failures = character()
check = function(name, expr) {
  tryCatch({ force(expr); cat("PASS:", name, "\n") }, error = function(e) {
    failures <<- c(failures, name)
    cat("FAIL:", name, "-", conditionMessage(e), "\n")
  })
}

set.seed(42)
x = matrix(exp(rnorm(120, 4, 1)), ncol = 4)
x[1:5, 1] = 0
x[6:8, 3] = 0
x[9:10, 4] = 0
x[, 2] = pmax(x[, 2], 25)
groups = c("A", "A", "B", "B")

check("bandwidth uses the chosen reference and intensity threshold", {
  for (threshold in c(0, 20)) {
    expected = bandwidth_oracle(x, groups, 2, threshold)
    actual = quiet(bw_opt(x, groups, ref_index = 2,
                         IntThreshold = threshold))
    expect_equal(actual, expected)
    auto = quiet(MDFCNorm(feature_table(x, groups), IntThreshold = threshold))
    fixed = quiet(MDFCNorm(feature_table(x, groups), IntThreshold = threshold,
                           bwOpt = expected))
    expect_equal(auto$NormFactor, fixed$NormFactor)
    expect_equal(auto$NormFactor[2], 1)
  }
})

check("automatic normalization is invariant to sample column order", {
  original = quiet(MDFCNorm(feature_table(x, groups)))
  order = c(2, 4, 1, 3)
  reordered = quiet(MDFCNorm(feature_table(x[, order], groups[order])))
  expect_equal(original$NormFactor, reordered$NormFactor[order(order)])
})

check("explicit bandwidth is respected with singleton groups", {
  input = feature_table(x, c("A", "A", "B", "C"))
  result = quiet(MDFCNorm(input, bwOpt = 2))
  comparable = quiet(MDFCNorm(feature_table(x), bwOpt = 2))
  expect_equal(result$NormFactor, comparable$NormFactor)
})

check("all six normalizers evaluate only high quality features", {
  raw = feature_table(rbind(c(10, 20, 15, 25), c(20, 30, 25, 35),
                            c(1, 100, 1, 100), c(1, 200, 1, 200)),
                      quality = c("high", "high", "low | LowRSD", "low"))
  for (normalize in methods) {
    messages = character()
    result = quiet(withCallingHandlers(normalize(raw), message = function(m) {
      messages <<- c(messages, conditionMessage(m))
    }))
    stopifnot(all(is.finite(result$OriPRMAD[1:2])),
              all(is.finite(result$NormedPRMAD[1:2])),
              all(is.nan(result$OriPRMAD[3:4])),
              all(is.nan(result$NormedPRMAD[3:4])))
    expect_equal(result$OriPRMAD[1], mad(c(10, 20, 15, 25)) / 17.5)
    original_sd = median(c(sd(c(10, 20, 15, 25)) / 17.5,
                            sd(c(20, 30, 25, 35)) / 27.5))
    expected_message = paste0("The median of PRSD changed from ",
                               round(original_sd, 4), " to ")
    stopifnot(any(startsWith(messages, expected_message)))
  }
})

check("missing and unknown quality labels are excluded consistently", {
  raw = feature_table(matrix(1:16, ncol = 4),
                      quality = c("high", "high", NA, "unclassified"))
  for (normalize in methods) {
    result = quiet(normalize(raw))
    stopifnot(all(is.finite(result$OriPRMAD[1:2])),
              all(is.nan(result$OriPRMAD[3:4])),
              all(is.nan(result$NormedPRMAD[3:4])))
  }
})

check("FeatureSelection labels are excluded from downstream evaluation", {
  input = feature_table(rbind(c(10, 20, 15, 25), c(20, 40, 30, 50), c(1, 100, 1, 100)))
  input$blank = c("blank", 0, 0, 100)
  selected = quiet(FeatureSelection(input))
  stopifnot(selected$Quality[2] == "high", startsWith(selected$Quality[4], "low"))
  for (normalize in methods) {
    result = quiet(normalize(selected))
    stopifnot(is.finite(result$OriPRMAD[1]), is.nan(result$OriPRMAD[3]))
  }
})

check("unlabeled features remain eligible for evaluation", {
  input = feature_table(matrix(1:12, ncol = 4))
  expected = apply(matrix(1:12, ncol = 4), 1, function(row) mad(row) / mean(row))
  for (normalize in methods) {
    result = quiet(normalize(input))
    expect_equal(result$OriPRMAD, expected)
    stopifnot(nrow(result$NormedTable) == nrow(input))
  }
})

check("one sample remains a column and has undefined pooled variation", {
  input = feature_table(matrix(c(10, 20, 30), ncol = 1))
  for (normalize in list(MDFCNorm, MedianNorm, SumNorm, PQNNorm, QuantileNorm)) {
    result = quiet(normalize(input))
    stopifnot(ncol(result$NormedTable) == 2, all(is.nan(result$OriPRMAD)))
  }
})

check("one feature and samples in rows retain their dimensions", {
  input = feature_table(matrix(c(10, 20, 30, 40), nrow = 1), quality = "high")
  for (normalize in methods) {
    a = quiet(normalize(input))
    b = quiet(normalize(t(input), SampleInCol = FALSE))
    expect_equal(a, b)
    stopifnot(nrow(a$NormedTable) == 2, all(is.finite(a$OriPRMAD)))
  }
})

check("evaluation honors requested groups and ignores metadata", {
  input = feature_table(rbind(c(10, 14, 100, 1000), c(20, 28, 200, 2000)),
                        c("Case", "case", "other", "QC"), c("high", "low"))
  expect_equal(EvaPRMAD(input, "CASE"), rep(mad(c(10, 14)) / 12, 2))
  expect_equal(EvaPRSD(input, "CASE"), rep(sd(c(10, 14)) / 12, 2))
  expect_equal(EvaPRSD(t(input), "CASE", SampleInCol = FALSE),
               EvaPRSD(input, "CASE"))
  expect_error(EvaPRMAD(input, "missing"), "group|Group")
})

check("pooled statistics ignore zero degrees of freedom from singleton groups", {
  data = c(10, 14, 100)
  expect_equal(pooled_rsd(data, c("a", "a", "b")), sd(c(10, 14)) / mean(data))
  expect_equal(pooled_rMAD(data, c("a", "a", "b")), mad(c(10, 14)) / mean(data))
  stopifnot(is.nan(pooled_rsd(data, c("a", "b", "c"))),
            is.nan(pooled_rMAD(data, c("a", "b", "c"))))
})

check("invalid factors and unavailable normalization features fail clearly", {
  input = feature_table(matrix(1:12, ncol = 4))
  for (f in list(1:2, c(1, 1, 1, 0), c(1, NA, 1, 1), c(1, Inf, 1, 1),
                 c(1, -1, 1, 1))) {
    expect_error(quiet(NormByFactors(input, f)), "factor|Factor")
  }
  input$Quality = c("FeatureQuality", rep("low", 3))
  for (normalize in list(MDFCNorm, MedianNorm, SumNorm, PQNNorm)) {
    expect_error(quiet(normalize(input)), "high-quality")
  }
  disjoint = feature_table(matrix(c(10, 0, 0, 20), ncol = 2))
  expect_error(quiet(MDFCNorm(disjoint, bwOpt = 0.5)), "common|detected")
  expect_error(quiet(PQNNorm(disjoint)), "common|detected")
  expect_error(quiet(SumNorm(feature_table(matrix(0, 2, 2)))), "factor|Factor")
  expect_error(quiet(MedianNorm(feature_table(matrix(0, 2, 2)))), "factor|Factor")
  controls_only = feature_table(matrix(1:12, ncol = 4), rep("QC", 4))
  for (normalize in methods) {
    expect_error(quiet(normalize(controls_only)), "biological sample")
  }
})

check("non-finite intensities fail before normalization", {
  for (value in c(NA_real_, Inf, -Inf)) {
    input = feature_table(matrix(1:12, ncol = 4))
    input[2, 2] = value
    for (normalize in methods) {
      expect_error(quiet(normalize(input)), "finite numeric")
    }
  }
})

check("bandwidth validation and a one-element candidate sequence", {
  expect_equal(quiet(bw_opt(x, groups, bw_seq = 0.5, ref_index = 2)), 0.5)
  for (bw in list(0, -1, Inf, c(0.1, 0.2))) {
    expect_error(quiet(MDFCNorm(feature_table(x), bwOpt = bw)), "bandwidth|bwOpt")
  }
})

sqc_input = feature_table(rbind(c(10, 20, 30, 40, 50, 20, 25, 30, 35),
                               c(20, 40, 60, 80, 100, 40, 50, 60, 70)),
                         c(paste0("SQC_", 1:5), rep("case", 4)))
check("intensity correction retains the first SQC group and interoperable metadata", {
  result = quiet(IntCorrection(sqc_input))
  stopifnot(is.data.frame(result), result$Quality[1] == "FeatureQuality",
            all(result$SQC_points[-1] == "5"))
  normed = quiet(MDFCNorm(result, bwOpt = 0.5))
  stopifnot(all(is.finite(normed$NormFactor)))
  shuffled = sqc_input[, c(1, 6, 4, 2, 5, 3, 7:10)]
  reordered = quiet(IntCorrection(shuffled))
  expect_equal(result[, names(reordered)], reordered)
})

check("constant and undetected SQC signals do not crash quality filtering", {
  input = sqc_input
  input[2, 2:6] = 10
  input[3, 2:6] = 0
  selected = quiet(FeatureSelection(input))
  stopifnot(all(startsWith(selected$Quality[-1], "low")))
  corrected = quiet(IntCorrection(input))
  stopifnot(all(corrected$Quality[-1] == "low"))
  expect_equal(cross_validation(1:4, 1:4, 3), 0)
})

check("MAFFIN pipeline handles both input orientations", {
  normal = quiet(MAFFINNorm(sqc_input))
  transposed = quiet(MAFFINNorm(t(sqc_input), SampleInCol = FALSE))
  expect_equal(normal, transposed)
})

check("intensity correction preserves sample alignment with reordered metadata", {
  input = quiet(FeatureSelection(sqc_input))
  corrected = quiet(IntCorrection(input))
  shuffled = input[, c(1, ncol(input), 2:(ncol(input) - 1))]
  reordered = quiet(IntCorrection(shuffled))
  expect_equal(corrected[, names(reordered)], reordered)
})

check("evaluation output flags write per-feature results", {
  previous = getwd()
  destination = tempfile("maffin-evaluation-")
  dir.create(destination)
  tryCatch({
    setwd(destination)
    input = feature_table(matrix(1:12, ncol = 4))
    mad = EvaPRMAD(input, "case", output = TRUE)
    sd = EvaPRSD(input, "case", output = TRUE)
    expect_equal(read.csv("PRMAD.csv")$PRMAD, mad)
    expect_equal(read.csv("PRSD.csv")$PRSD, sd)
  }, finally = {
    setwd(previous)
    unlink(destination, recursive = TRUE)
  })
})

if (length(failures)) stop("Regression failures: ", paste(failures, collapse = "; "))
