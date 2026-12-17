context("Example: KrigingBayesianOptimization")

# The JASP file is stored in the module's inst/examples/ folder.

test_that("doeSurrogateOptimization results match", {

  # Run the R syntax of analysis 1 of the JASP example file on the data of the file
  jaspFile <- exampleJaspFile("KrigingBayesianOptimization.jasp")
  set.seed(1)
  results <- jaspTools::runAnalysisSyntax(jaspFile = jaspFile, jaspQualityControl::doeSurrogateOptimization(
          data = NULL,
          version = "0.98.6",
          constrainedSpacePlot = TRUE,
          infillPathPlot = TRUE,
          inputs = ~ x1 + x2,
          leaveOneOutTable = TRUE,
          linearConstraints = "x1 + x2 <= 5",
          nuggetEstimate = TRUE,
          plotHorizontalInput = "x1",
          plotVerticalInput = "x2",
          randomSeed = 165249,
          response = ~ Score,
          searchBounds = list(optionKey = "variable", types = list("scale", "scale"), value = list(list(lowerSearchBound = "0", upperSearchBound = "5", variable = "x1"), list(lowerSearchBound = "0", upperSearchBound = "5", variable = "x2"))),
          setSeed = TRUE))

  # The estimates come from a numerical optimization of the likelihood that converges to about 1e-5 (relative), so the
  # numbers are compared with a relative tolerance. The suggestions footnotes contain rounded estimates and are checked
  # separately below.
  for (name in c("modelSummaryTable", "hyperparameterTable", "leaveOneOutTable", "suggestionsTable")) {
    snapshotTableNode <- results[["results"]][[name]]
    if (name == "suggestionsTable")
      snapshotTableNode[["footnotes"]] <- NULL
    jaspTools::expect_snapshot_table(snapshotTableNode, gsub("([A-Z])", "-\\L\\1", name, perl = TRUE), rtol = 1e-3)
  }

  for (name in c("predictedMeanPlot", "acquisitionPlot", "infillPathPlot", "convergencePlot", "constrainedSpacePlot"))
    expect_identical(results[["results"]][[name]][["status"]], "complete", info = name)

  # Properties that do not depend on the optimizer: the same model fitted directly to the data of the file
  data   <- read.csv(exampleJaspFile("KrigingBayesianOptimization.csv"))
  scaled <- as.matrix(data[, c("x1", "x2")]) / 5
  fits   <- lapply(jaspQualityControl:::.doeSurrogateStartSeeds(1), function(seed) {
    set.seed(seed)
    DiceKriging::km(~1, design = data.frame(x1 = scaled[, 1], x2 = scaled[, 2]), response = data$Score, covtype = "matern5_2",
                    nugget.estim = TRUE, control = list(trace = FALSE))
  })
  model <- fits[[which.max(vapply(fits, function(fit) fit@logLik, numeric(1)))]]

  summaryRows <- results[["results"]][["modelSummaryTable"]][["data"]]
  expect_length(summaryRows, 1L)
  expect_equal(summaryRows[[1]][["runs"]], nrow(data))
  expect_equal(summaryRows[[1]][["logLik"]], model@logLik, tolerance = 1e-6)

  # leave-one-out statistics agree with a direct computation
  loo    <- DiceKriging::leaveOneOut.km(model, type = "UK", trend.reestim = TRUE)
  looRow <- results[["results"]][["leaveOneOutTable"]][["data"]][[1]]
  expect_equal(looRow[["rmse"]], sqrt(mean((data$Score - loo$mean)^2)), tolerance = 1e-6)
  expect_equal(looRow[["q2"]], 1 - sum((data$Score - loo$mean)^2) / sum((data$Score - mean(data$Score))^2), tolerance = 1e-6)

  # one suggestion, feasible and inside the search region
  suggestionRows <- results[["results"]][["suggestionsTable"]][["data"]]
  expect_length(suggestionRows, 1L)
  suggestion <- c(suggestionRows[[1]][["input1"]], suggestionRows[[1]][["input2"]])
  expect_true(all(suggestion >= 0 & suggestion <= 5))
  expect_lte(sum(suggestion), 5 + 1e-8)

  # its expected improvement over the best smoothed mean at the runs, and at least that of every candidate point
  best       <- max(jaspQualityControl:::.doeSurrogatePredict(model, scaled)[["mean"]])
  expectedImprovement <- function(u) with(jaspQualityControl:::.doeSurrogatePredict(model, u),
                                          jaspQualityControl:::.doeExpectedImprovement(mean, sd, best, 0.01, "maximize"))
  expect_equal(suggestionRows[[1]][["acquisition"]], expectedImprovement(matrix(suggestion / 5, nrow = 1)), tolerance = 1e-6)
  set.seed(1)
  candidates <- jaspQualityControl:::.doeLhsRandom(1000, 2)
  candidates <- candidates[rowSums(candidates) <= 1 & jaspQualityControl:::.doeSurrogateDistance(candidates, scaled) >= 0.02, ]
  expect_gte(suggestionRows[[1]][["acquisition"]], max(expectedImprovement(candidates)) - 1e-8)

  footnotes <- vapply(results[["results"]][["suggestionsTable"]][["footnotes"]], function(x) x[["text"]], character(1))
  reference <- regmatches(footnotes, regexpr("best predicted mean at the runs \\([-0-9.e]+\\)", footnotes))
  expect_length(reference, 1L)
  expect_equal(as.numeric(gsub("[^-0-9.e]", "", sub("best predicted mean at the runs", "", reference))), best, tolerance = 1e-4)
  expect_match(footnotes, "All suggestions satisfy the linear constraints: x1 \\+ x2 <= 5.", all = FALSE)
  expect_match(footnotes, "Model fit and candidate points generated with seed 1.", all = FALSE)
})
