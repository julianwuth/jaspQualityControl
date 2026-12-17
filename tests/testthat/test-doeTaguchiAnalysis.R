context("[Quality Control] DoE Taguchi Analysis")

# Helpers ####

.taguchiAnalysisOptions <- function(responses, factors, type = "smallerTheBetter") {
  options <- analysisOptions("doeTaguchiAnalysis")
  options$responses                    <- responses
  options$factors                      <- factors
  options$signalToNoiseType            <- type
  options$runTable                     <- TRUE
  options$responseTableSignalToNoise   <- TRUE
  options$responseTableMeans           <- TRUE
  options$optimalLevelsTable           <- TRUE
  options$anovaTable                   <- TRUE
  options$mainEffectsPlotSignalToNoise <- TRUE
  options$mainEffectsPlotMeans         <- TRUE
  options
}

.taguchiColumn <- function(table, name) vapply(table[["data"]], function(row) as.numeric(row[[name]]), numeric(1))

.taguchiFootnotes <- function(table) vapply(table[["footnotes"]], `[[`, character(1), "text")

# Two-level array with two response columns: smaller the better ####

exampleData <- read.csv(testthat::test_path("..", "..", "inst", "examples", "TaguchiDesignAnalysis.csv"))
options <- .taguchiAnalysisOptions(c("y1", "y2"), c("A", "B", "C"))
results <- runAnalysis("doeTaguchiAnalysis", exampleData, options, view = FALSE)

test_that("Smaller-the-better S/N ratios per run match", {
  table <- results[["results"]][["runTable"]]
  expect_equal(.taguchiColumn(table, "sn"), c(-14.149733, -21.702617, -8.129134, -20.170333), tolerance = 1e-6)
  expect_equal(.taguchiColumn(table, "mean"), c(5, 12, 2.5, 10))
  expect_equal(.taguchiColumn(table, "sd"), c(sd(c(4, 6)), sd(c(10, 14)), sd(c(2, 3)), sd(c(8, 12))))
  jaspTools::expect_snapshot_table(table, "taguchi-two-level-smaller-the-better-runs")
})

test_that("Response table for S/N ratios matches", {
  table <- results[["results"]][["responseTableSignalToNoise"]]
  # mean S/N of factor A at level -1 and at level 1
  expect_equal(table[["data"]][[1]][["level1"]], -14.91588, tolerance = 1e-6)
  expect_equal(table[["data"]][[1]][["level2"]], -17.16003, tolerance = 1e-6)
  jaspTools::expect_snapshot_table(table, "taguchi-two-level-smaller-the-better-response-sn")
})

test_that("Response table for means matches", {
  table <- results[["results"]][["responseTableMeans"]]
  jaspTools::expect_snapshot_table(table, "taguchi-two-level-smaller-the-better-response-means")
})

test_that("Optimal levels and prediction match", {
  jaspTools::expect_snapshot_table(results[["results"]][["optimalLevelsTable"]], "taguchi-two-level-smaller-the-better-optimal")
  jaspTools::expect_snapshot_table(results[["results"]][["predictionTable"]], "taguchi-two-level-smaller-the-better-prediction")
})

test_that("ANOVA of a saturated array shows no error term", {
  table <- results[["results"]][["anovaTable"]]
  sources <- vapply(table[["data"]], `[[`, character(1), "source")
  expect_identical(sources, c("A", "B", "C", "Total"))
  expect_true(any(grepl("saturated design", .taguchiFootnotes(table))))
  jaspTools::expect_snapshot_table(table, "taguchi-two-level-smaller-the-better-anova")
})

test_that("Main effects plot for S/N ratios matches", {
  plotName <- results[["results"]][["mainEffectsPlotSignalToNoise"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "taguchi-main-effects-sn")
})

test_that("Main effects plot for means matches", {
  plotName <- results[["results"]][["mainEffectsPlotMeans"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "taguchi-main-effects-means")
})

# Signal-to-noise ratios ####

test_that("S/N ratios follow their definitions", {
  sn <- jaspQualityControl:::.doeTaguchiSignalToNoise
  expect_equal(sn(c(1, 2, 3), "smallerTheBetter"), -6.6901, tolerance = 1e-4)
  expect_equal(sn(c(1, 2), "largerTheBetter"), 2.0412, tolerance = 1e-4)
  y <- c(9, 11) # mean 10, variance 2
  expect_equal(sn(y, "nominalTheBest"), 10 * log10(100 / 2))
  expect_equal(sn(y, "nominalTheBestVarianceOnly"), -10 * log10(2))
})

test_that("Larger-the-better and nominal-the-best S/N ratios per run match base R", {
  data <- data.frame(F1 = c("lo", "lo", "hi", "hi"), F2 = c("lo", "hi", "lo", "hi"),
                     r1 = c(9, 18, 4, 30), r2 = c(11, 22, 6, 34), r3 = c(10, 20, 5, 29))
  y <- as.matrix(data[c("r1", "r2", "r3")])
  expected <- list(
    largerTheBetter            = apply(y, 1, function(v) -10 * log10(mean(1 / v^2))),
    nominalTheBest             = apply(y, 1, function(v) 10 * log10(mean(v)^2 / var(v))),
    nominalTheBestVarianceOnly = apply(y, 1, function(v) -10 * log10(var(v)))
  )
  for (type in names(expected)) {
    results <- runAnalysis("doeTaguchiAnalysis", data, .taguchiAnalysisOptions(c("r1", "r2", "r3"), c("F1", "F2"), type), view = FALSE)
    expect_equal(.taguchiColumn(results[["results"]][["runTable"]], "sn"), unname(expected[[type]]), info = type)
  }
})

# Response tables, optimal levels and prediction by hand ####

test_that("Delta, rank, optimal levels and additive prediction match a hand calculation", {
  # S/N (smaller the better) per run: 0, -40, -20, -60 dB
  data <- data.frame(F1 = c("lo", "lo", "hi", "hi"), F2 = c("lo", "hi", "lo", "hi"),
                     r1 = c(1, 100, 10, 1000), r2 = c(1, 100, 10, 1000))
  results <- runAnalysis("doeTaguchiAnalysis", data, .taguchiAnalysisOptions(c("r1", "r2"), c("F1", "F2")), view = FALSE)
  expect_equal(.taguchiColumn(results[["results"]][["runTable"]], "sn"), c(0, -40, -20, -60))

  # levels in sorted order (hi, lo): F1 hi = (-20 - 60) / 2 = -40, lo = (0 - 40) / 2 = -20, delta 20
  #                                  F2 hi = (-40 - 60) / 2 = -50, lo = (0 - 20) / 2 = -10, delta 40
  responseSn <- results[["results"]][["responseTableSignalToNoise"]]
  expect_equal(.taguchiColumn(responseSn, "level1"), c(-40, -50))
  expect_equal(.taguchiColumn(responseSn, "level2"), c(-20, -10))
  expect_equal(.taguchiColumn(responseSn, "delta"), c(20, 40))
  expect_equal(.taguchiColumn(responseSn, "rank"), c(2, 1))

  # means per run 1, 100, 10, 1000: F1 hi 505, lo 50.5; F2 hi 550, lo 5.5
  responseMeans <- results[["results"]][["responseTableMeans"]]
  expect_equal(.taguchiColumn(responseMeans, "delta"), c(505 - 50.5, 550 - 5.5))

  optimal <- results[["results"]][["optimalLevelsTable"]][["data"]]
  expect_identical(vapply(optimal, `[[`, character(1), "level"), c("lo", "lo"))
  expect_equal(vapply(optimal, `[[`, numeric(1), "sn"), c(-20, -10))
  expect_equal(vapply(optimal, `[[`, numeric(1), "mean"), c(50.5, 5.5))

  # overall averages: S/N -30, mean 277.75; prediction = average + sum of (level mean - average)
  prediction <- results[["results"]][["predictionTable"]][["data"]]
  expect_equal(vapply(prediction, `[[`, numeric(1), "sn"), c(-30, -30 + (-20 + 30) + (-10 + 30)))
  expect_equal(vapply(prediction, `[[`, numeric(1), "mean"), c(277.75, 277.75 + (50.5 - 277.75) + (5.5 - 277.75)))
})

# Mixed two- and three-level factors with replicated runs ####

set.seed(1)
mixedData <- expand.grid(Q = c("a", "b", "c"), R = c("x", "y"), replicate = 1:2)
mixedData <- mixedData[c("R", "Q")]
center <- 10 + 2 * (mixedData$R == "y") + c(a = 0, b = 1, c = 3)[as.character(mixedData$Q)]
for (j in 1:3)
  mixedData[[paste0("m", j)]] <- round(center + rnorm(nrow(mixedData), sd = 0.5 + 0.5 * (mixedData$Q == "c")), 2)
mixedOptions <- .taguchiAnalysisOptions(c("m1", "m2", "m3"), c("R", "Q"), "nominalTheBest")
mixedResults <- runAnalysis("doeTaguchiAnalysis", mixedData, mixedOptions, view = FALSE)

test_that("ANOVA of the S/N ratios matches lm() when there are error degrees of freedom", {
  y  <- as.matrix(mixedData[c("m1", "m2", "m3")])
  sn <- apply(y, 1, function(v) 10 * log10(mean(v)^2 / var(v)))
  reference <- anova(lm(sn ~ R + Q, data = data.frame(sn = sn, R = factor(mixedData$R), Q = factor(mixedData$Q))))
  table <- mixedResults[["results"]][["anovaTable"]]
  expect_identical(vapply(table[["data"]], `[[`, character(1), "source"), c("R", "Q", "Error", "Total"))
  expect_equal(.taguchiColumn(table, "df")[1:3], reference[["Df"]])
  expect_equal(.taguchiColumn(table, "ss")[1:3], reference[["Sum Sq"]])
  expect_equal(.taguchiColumn(table, "f")[1:2], reference[["F value"]][1:2])
  expect_equal(.taguchiColumn(table, "p")[1:2], reference[["Pr(>F)"]][1:2])
  expect_equal(sum(.taguchiColumn(table, "contribution")[1:3]), 100)
})

test_that("ANOVA gives an aliased factor zero degrees of freedom and a note", {
  aliasedData <- mixedData
  aliasedData[["S"]] <- ifelse(aliasedData[["R"]] == "x", "s1", "s2") # same split of the runs as R
  aliasedOptions <- .taguchiAnalysisOptions(c("m1", "m2", "m3"), c("R", "Q", "S"), "nominalTheBest")
  aliasedResults <- runAnalysis("doeTaguchiAnalysis", aliasedData, aliasedOptions, view = FALSE)
  table <- aliasedResults[["results"]][["anovaTable"]]
  expect_equal(.taguchiColumn(table, "df"), c(0, 2, 0, 8, 11))
  expect_equal(.taguchiColumn(table, "ss")[c(1, 3)], c(0, 0))
  expect_true(any(grepl("the effects of R, S are (partly) aliased", .taguchiFootnotes(table), fixed = TRUE)))
  expect_false(any(grepl("not balanced", .taguchiFootnotes(table))))
})

test_that("ANOVA notes that contributions do not add up to 100% when the runs are not balanced", {
  expect_false(any(grepl("not balanced", .taguchiFootnotes(mixedResults[["results"]][["anovaTable"]]))))
  unbalancedData <- mixedData
  unbalancedData$m1[c(1, 2, 6)] <- NA # leaves the remaining runs unbalanced
  unbalancedResults <- runAnalysis("doeTaguchiAnalysis", unbalancedData, mixedOptions, view = FALSE)
  table <- unbalancedResults[["results"]][["anovaTable"]]
  expect_true(any(grepl("contributions do not add up to 100%", .taguchiFootnotes(table), fixed = TRUE)))
  expect_true("3 runs with a missing value were left out." %in% .taguchiFootnotes(table))
})

test_that("Response table with factors of different levels numbers the levels", {
  table <- mixedResults[["results"]][["responseTableSignalToNoise"]]
  expect_true(is.na(table[["data"]][[1]][["level3"]]) || is.null(table[["data"]][[1]][["level3"]]) || identical(table[["data"]][[1]][["level3"]], ""))
  expect_true("Levels 1, 2, ... in order: R: x, y; Q: a, b, c." %in% .taguchiFootnotes(table))
  jaspTools::expect_snapshot_table(table, "taguchi-mixed-levels-nominal-the-best-response-sn")
})

test_that("Main effects plot with two- and three-level factors matches", {
  plotName <- mixedResults[["results"]][["mainEffectsPlotSignalToNoise"]][["data"]]
  testPlot <- mixedResults[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "taguchi-main-effects-sn-mixed-levels")
})

# Data checks ####

test_that("Runs with a missing value are left out with a note", {
  data <- rbind(exampleData, data.frame(A = 1, B = 1, C = -1, y1 = NA, y2 = 5))
  results <- runAnalysis("doeTaguchiAnalysis", data, .taguchiAnalysisOptions(c("y1", "y2"), c("A", "B", "C")), view = FALSE)
  table <- results[["results"]][["runTable"]]
  expect_length(table[["data"]], 4)
  expect_true("1 run with a missing value was left out." %in% .taguchiFootnotes(table))
})

test_that("Zero or negative responses with larger the better and one response column with nominal the best give clear errors", {
  for (value in c(0, -100)) {
    data <- exampleData
    data$y1[2] <- value
    results <- runAnalysis("doeTaguchiAnalysis", data, .taguchiAnalysisOptions(c("y1", "y2"), c("A", "B", "C"), "largerTheBetter"), view = FALSE)
    expect_match(results[["results"]][["errorMessage"]], "must be larger than zero", info = value)
  }

  results <- runAnalysis("doeTaguchiAnalysis", exampleData, .taguchiAnalysisOptions("y1", c("A", "B", "C"), "nominalTheBest"), view = FALSE)
  expect_match(results[["results"]][["errorMessage"]], "at least two response columns")

  # a run without variation has an infinite nominal-the-best S/N ratio
  data <- exampleData
  data$y2[1] <- data$y1[1]
  results <- runAnalysis("doeTaguchiAnalysis", data, .taguchiAnalysisOptions(c("y1", "y2"), c("A", "B", "C"), "nominalTheBest"), view = FALSE)
  expect_match(results[["results"]][["errorMessage"]], "not finite for run\\(s\\) 1")
})

test_that("Nominal the best notes runs with a mean of zero or below", {
  data <- exampleData
  data[1, c("y1", "y2")] <- c(-4, 2)
  results <- runAnalysis("doeTaguchiAnalysis", data, .taguchiAnalysisOptions(c("y1", "y2"), c("A", "B", "C"), "nominalTheBest"), view = FALSE)
  expect_identical(results[["status"]], "complete")
  expect_true(any(grepl("The mean of run(s) 1 is zero or negative", .taguchiFootnotes(results[["results"]][["runTable"]]), fixed = TRUE)))
  results <- runAnalysis("doeTaguchiAnalysis", exampleData, .taguchiAnalysisOptions(c("y1", "y2"), c("A", "B", "C"), "nominalTheBest"), view = FALSE)
  expect_false(any(grepl("zero or negative", .taguchiFootnotes(results[["results"]][["runTable"]]))))
})

test_that("Without assigned variables the analysis shows empty tables", {
  options <- .taguchiAnalysisOptions(list(), list())
  results <- runAnalysis("doeTaguchiAnalysis", exampleData, options, view = FALSE)
  expect_identical(results[["status"]], "complete")
  table <- results[["results"]][["runTable"]]
  expect_length(table[["data"]], 0)
  expect_identical(vapply(table[["schema"]][["fields"]], `[[`, character(1), "name"), c("run", "sn", "mean", "sd"))
})

test_that("All options of the form are listed by analysisOptions()", {
  options <- analysisOptions("doeTaguchiAnalysis")
  expected <- c("signalToNoiseType", "runTable", "responseTableSignalToNoise", "responseTableMeans", "optimalLevelsTable",
                "anovaTable", "mainEffectsPlotSignalToNoise", "mainEffectsPlotMeans")
  expect_true(all(expected %in% names(options)))
  expect_identical(options$signalToNoiseType, "smallerTheBetter")
})
