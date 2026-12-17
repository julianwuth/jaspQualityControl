context("[Quality Control] DoE Space-Filling Design")

# options as the form sends them, with the factor table given explicitly
spaceFillingOptions <- function(names = c("Voltage", "Time"), low = c(10, 4), high = c(22, 10), runs = 15L, seed = 1L) {
  k <- length(names)
  rows <- paste("Row", seq_len(k) - 1L)
  options <- analysisOptions("doeSpaceFillingDesign")
  options$numberOfFactors <- k
  options$factors <- list(
    list(levels = rows, name = "data 1", values = as.list(names)),
    list(levels = rows, name = "data 2", values = as.list(low)),
    list(levels = rows, name = "data 3", values = as.list(high))
  )
  options$numberOfRuns                     <- runs
  options$lhsType                          <- "random"
  options$maximinIterations                <- 1000L
  options$lhsPointPosition                 <- "random"
  options$setSeed                          <- TRUE
  options$seed                             <- seed
  options$randomSeed                       <- 1L
  options$designCriteriaTable              <- TRUE
  options$spaceFillingPlot                 <- TRUE
  options$spaceFillingPlotType             <- "allPairs"
  options$spaceFillingPlotHorizontalFactor <- 1L
  options$spaceFillingPlotVerticalFactor   <- 2L
  options$displayDesign                    <- TRUE
  options$codedOutput                      <- FALSE
  options$runOrder                         <- "runOrderRandom"
  options$exportDesignFile                 <- ""
  options$actualExporter                   <- FALSE
  options
}

# design table as a numeric matrix with one column per factor
designMatrix <- function(results, k) {
  rows <- results[["results"]][["designTable"]][["data"]]
  sapply(seq_len(k), function(j) vapply(rows, function(row) as.numeric(row[[paste0("x", j)]]), numeric(1)))
}

lhsRandom  <- jaspQualityControl:::.doeLhsRandom
lhsMaximin <- jaspQualityControl:::.doeLhsMaximin
isLatin    <- jaspQualityControl:::.doeLhsIsLatin
criteria   <- jaspQualityControl:::.doeLhsCriteria

# every column of ceiling(x * N) is a permutation of 1..N
expectLatin <- function(x, info = NULL) {
  n <- nrow(x)
  expect_true(all(x > 0 & x < 1), info = info)
  for (j in seq_len(ncol(x)))
    expect_setequal(ceiling(x[, j] * n), seq_len(n))
  expect_true(isLatin(x), info = info)
}

test_that("form lists every option", {
  options <- analysisOptions("doeSpaceFillingDesign")
  expected <- c("numberOfFactors", "numberOfRuns", "factors", "lhsType", "maximinIterations", "lhsPointPosition",
                "setSeed", "seed", "randomSeed", "designCriteriaTable", "spaceFillingPlot", "spaceFillingPlotType",
                "spaceFillingPlotHorizontalFactor", "spaceFillingPlotVerticalFactor", "displayDesign", "codedOutput",
                "runOrder", "exportDesignFile", "actualExporter")
  expect_true(all(expected %in% names(options)), info = paste(setdiff(expected, names(options)), collapse = ", "))
  expect_identical(options$lhsType, "random")
  expect_identical(options$lhsPointPosition, "random")
  expect_equal(options$numberOfFactors, 2)
  expect_equal(options$numberOfRuns, 10)
  expect_equal(options$maximinIterations, 1000)
})

test_that("random Latin hypercube has one run in every interval of every factor", {
  for (seed in 1:5) {
    set.seed(seed)
    x <- lhsRandom(12L, 4L)
    expect_identical(dim(x), c(12L, 4L))
    expectLatin(x, info = paste("seed", seed))
  }
  set.seed(3)
  expectLatin(lhsRandom(2L, 3L))
})

test_that("maximin Latin hypercube keeps the Latin property and improves the minimum distance", {
  starts <- finals <- numeric(0)
  for (seed in 1:6) {
    set.seed(seed)
    start <- lhsRandom(15L, 3L)
    set.seed(seed)
    final <- lhsMaximin(15L, 3L, 500L)
    expectLatin(final, info = paste("seed", seed))
    starts[seed] <- min(dist(start))
    finals[seed] <- min(dist(final))
  }
  expect_true(all(finals >= starts))
  expect_gt(mean(finals), 1.5 * mean(starts))
  # deterministic given the random number generator state
  set.seed(10)
  a <- lhsMaximin(8L, 2L, 200L)
  set.seed(10)
  b <- lhsMaximin(8L, 2L, 200L)
  expect_identical(a, b)
})

test_that("checker and criteria agree with hand-computed 4-run designs", {
  # one run in each quarter of both factors: ranks (1, 2, 3, 4) and (3, 1, 2, 4)
  x <- matrix(c(0.1, 0.4, 0.7, 0.9,
                0.6, 0.2, 0.4, 0.9), ncol = 2)
  expect_true(isLatin(x))
  expect_identical(ceiling(x * 4), matrix(c(1, 2, 3, 4, 3, 1, 2, 4), ncol = 2))
  result <- criteria(x)
  # closest pair: (0.4, 0.2) and (0.7, 0.4), squared distance 0.09 + 0.04
  expect_equal(result$minDistance, sqrt(0.13))
  # centred cross products: 0.1275; sums of squares: 0.3675 and 0.2675
  expect_equal(result$maxAbsCorrelation, 0.1275 / sqrt(0.3675 * 0.2675))
  expect_equal(result$maxAbsCorrelation, 0.40665, tolerance = 1e-4)

  # the second factor has two runs in its top quarter (0.8 and 0.9) and none in [0.5, 0.75)
  y <- matrix(c(0.1, 0.4, 0.7, 0.9,
                0.8, 0.2, 0.4, 0.9), ncol = 2)
  expect_false(isLatin(y))
  expect_identical(sort(ceiling(y[, 2] * 4)), c(1, 2, 4, 4))
  result <- criteria(y)
  expect_equal(result$minDistance, sqrt(0.13))
  expect_equal(result$maxAbsCorrelation, 0.0425 / sqrt(0.3675 * 0.3275))
  # two runs in the first quarter of the first factor
  expect_false(isLatin(matrix(c(0.1, 0.2, 0.7, 0.9, 0.6, 0.2, 0.4, 0.9), ncol = 2)))
  # values on the boundary of the unit interval are rejected
  expect_false(isLatin(matrix(c(0, 0.4, 0.7, 0.9, 0.6, 0.2, 0.4, 0.9), ncol = 2)))
})

test_that("design is scaled to the factor ranges and keeps one run per interval", {
  options <- spaceFillingOptions()
  results <- runAnalysis("doeSpaceFillingDesign", "debug.csv", options, view = FALSE)
  expect_identical(results$status, "complete")
  x <- designMatrix(results, 2)
  expect_identical(dim(x), c(15L, 2L))
  expect_true(all(x[, 1] > 10 & x[, 1] < 22))
  expect_true(all(x[, 2] > 4 & x[, 2] < 10))
  expectLatin(cbind((x[, 1] - 10) / 12, (x[, 2] - 4) / 6))
  fields <- results[["results"]][["designTable"]][["schema"]][["fields"]]
  expect_identical(vapply(fields, `[[`, character(1), "title")[3:4], c("Voltage", "Time"))
})

test_that("same seed gives the same design, another seed a different one", {
  options <- spaceFillingOptions()
  a <- designMatrix(runAnalysis("doeSpaceFillingDesign", "debug.csv", options, view = FALSE), 2)
  b <- designMatrix(runAnalysis("doeSpaceFillingDesign", "debug.csv", options, view = FALSE), 2)
  options$seed <- 2L
  c <- designMatrix(runAnalysis("doeSpaceFillingDesign", "debug.csv", options, view = FALSE), 2)
  expect_identical(a, b)
  expect_false(isTRUE(all.equal(a, c)))
  # without "Set seed" the seed drawn by the form is used
  options$setSeed <- FALSE
  options$randomSeed <- 1L
  d <- designMatrix(runAnalysis("doeSpaceFillingDesign", "debug.csv", options, view = FALSE), 2)
  expect_identical(a, d)
})

test_that("interval midpoints give equally spaced coded levels", {
  options <- spaceFillingOptions(runs = 8L)
  options$lhsPointPosition <- "midpoint"
  options$codedOutput <- TRUE
  options$runOrder <- "runOrderStandard"
  results <- runAnalysis("doeSpaceFillingDesign", "debug.csv", options, view = FALSE)
  x <- designMatrix(results, 2)
  expect_equal(x[, 1], (1:8 - 0.5) / 8) # standard order sorts by the first factor
  expect_equal(sort(x[, 2]), (1:8 - 0.5) / 8)
})

test_that("design criteria table equals a direct computation on the coded design", {
  options <- spaceFillingOptions(names = c("A", "B", "C"), low = c(0, 0, 0), high = c(1, 1, 1), runs = 12L, seed = 4L)
  options$lhsType <- "maximin"
  options$maximinIterations <- 300L
  options$codedOutput <- TRUE
  results <- runAnalysis("doeSpaceFillingDesign", "debug.csv", options, view = FALSE)
  x <- designMatrix(results, 3)
  expectLatin(x)
  rows <- results[["results"]][["designCriteriaTable"]][["data"]]
  r <- cor(x)
  expect_equal(rows[[1]][["value"]], min(dist(x)), tolerance = 1e-6)
  expect_equal(rows[[2]][["value"]], max(abs(r[upper.tri(r)])), tolerance = 1e-6)
  # the random start is the Latin hypercube drawn with the same seed
  set.seed(4)
  start <- lhsRandom(12L, 3L)
  r0 <- cor(start)
  expect_equal(rows[[1]][["start"]], min(dist(start)), tolerance = 1e-6)
  expect_equal(rows[[2]][["start"]], max(abs(r0[upper.tri(r0)])), tolerance = 1e-6)
  expect_gte(rows[[1]][["value"]], rows[[1]][["start"]])
  jaspTools::expect_snapshot_table(results[["results"]][["designCriteriaTable"]], "maximin-design-criteria")
  jaspTools::expect_snapshot_table(results[["results"]][["designTable"]], "maximin-design-coded")
  jaspTools::expect_snapshot_table(results[["results"]][["designSummaryTable"]], "maximin-design-summary")
})

test_that("exported worksheet carries the factor names", {
  options <- spaceFillingOptions()
  options$actualExporter <- TRUE
  options$exportDesignFile <- tempfile(fileext = ".csv")
  on.exit(unlink(options$exportDesignFile))
  results <- runAnalysis("doeSpaceFillingDesign", "debug.csv", options, view = FALSE)
  exported <- read.csv(options$exportDesignFile, check.names = FALSE)
  expect_identical(names(exported), c("RunOrder", "StandardOrder", "Voltage", "Time", "Response"))
  x <- designMatrix(results, 2)
  expect_equal(exported[["Voltage"]], x[, 1])
  expect_equal(exported[["Time"]], x[, 2])
  expect_equal(exported[["RunOrder"]], 1:15)
  expect_setequal(exported[["StandardOrder"]], 1:15)
  expect_true(all(is.na(exported[["Response"]])))
})

test_that("an export that cannot be written does not stop the analysis", {
  options <- spaceFillingOptions()
  # a directory cannot be written as a file: the analysis completes and the summary says that nothing was written
  options$exportDesignFile <- tempdir()
  options$actualExporter   <- TRUE
  results <- runAnalysis("doeSpaceFillingDesign", "debug.csv", options, view = FALSE)
  expect_identical(results[["status"]], "complete")
  footnotes <- vapply(results[["results"]][["designSummaryTable"]][["footnotes"]], `[[`, character(1), "text")
  expect_true(any(grepl("could not be written", footnotes)))
  expect_false(any(grepl("is exported as", footnotes)))
})

test_that("invalid factor table gives a clear error", {
  options <- spaceFillingOptions(low = c(10, 4), high = c(10, 10))
  results <- runAnalysis("doeSpaceFillingDesign", "debug.csv", options, view = FALSE)
  table <- results[["results"]][["designSummaryTable"]]
  expect_identical(table$status, "error")
  expect_match(table$error$errorMessage, "low value of factor Voltage")
  expect_null(results[["results"]][["designTable"]])

  options <- spaceFillingOptions(names = c("A", "A"))
  results <- runAnalysis("doeSpaceFillingDesign", "debug.csv", options, view = FALSE)
  expect_match(results[["results"]][["designSummaryTable"]]$error$errorMessage, "unique")

  # an empty table, as sent by the GUI before the cells are filled
  options <- spaceFillingOptions()
  options$factors <- list(list(levels = list(), name = "data 1", values = list()),
                          list(levels = list(), name = "data 2", values = list()),
                          list(levels = list(), name = "data 3", values = list()))
  results <- runAnalysis("doeSpaceFillingDesign", "debug.csv", options, view = FALSE)
  expect_identical(results$status, "complete")
  expect_match(results[["results"]][["designSummaryTable"]]$error$errorMessage, "needs a name")
})

test_that("space-filling plot of two factors matches", {
  options <- spaceFillingOptions()
  results <- runAnalysis("doeSpaceFillingDesign", "debug.csv", options, view = FALSE)
  plotName <- results[["results"]][["spaceFillingPlot"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "space-filling-plot-two-factors")
})

test_that("space-filling plot matrix of four factors matches", {
  options <- spaceFillingOptions(names = c("A", "B", "C", "D"), low = c(0, 10, -1, 100), high = c(1, 20, 1, 200), runs = 12L)
  options$lhsType <- "maximin"
  results <- runAnalysis("doeSpaceFillingDesign", "debug.csv", options, view = FALSE)
  plotName <- results[["results"]][["spaceFillingPlot"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "space-filling-plot-matrix")
})

test_that("selected pair of factors is plotted", {
  options <- spaceFillingOptions(names = c("A", "B", "C"), low = c(0, 0, 0), high = c(1, 1, 1), runs = 6L)
  options$spaceFillingPlotType <- "selectedPair"
  options$spaceFillingPlotHorizontalFactor <- 3L
  options$spaceFillingPlotVerticalFactor <- 1L
  results <- runAnalysis("doeSpaceFillingDesign", "debug.csv", options, view = FALSE)
  plotName <- results[["results"]][["spaceFillingPlot"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  expect_identical(testPlot$scales$get_scales("x")$name, "C")
  expect_identical(testPlot$scales$get_scales("y")$name, "A")
})

test_that("A selected factor that is not in the design gives a plot error, not a failed analysis", {
  options <- spaceFillingOptions(names = c("A", "B", "C"), low = c(0, 0, 0), high = c(1, 1, 1), runs = 6L)
  options$spaceFillingPlotType <- "selectedPair"
  options$spaceFillingPlotHorizontalFactor <- 2L
  options$spaceFillingPlotVerticalFactor <- 5L
  results <- runAnalysis("doeSpaceFillingDesign", "debug.csv", options, view = FALSE)
  expect_identical(results[["status"]], "complete")
  expect_match(results[["results"]][["spaceFillingPlot"]][["error"]][["errorMessage"]], "only 3 factors")
  expect_length(results[["results"]][["designTable"]][["data"]], 6L)
})
