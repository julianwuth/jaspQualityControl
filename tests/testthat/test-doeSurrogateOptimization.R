context("[Quality Control] DoE Kriging and Bayesian Optimization")

# Options as the form sets them. The variable lists and the search-bound rows come from the assigned inputs, so
# analysisOptions() cannot derive them; they are set explicitly. All plots are off unless a test turns them on, and
# small candidate sets and grids keep the run time short.
surrogateOptions <- function(response, inputs, lower = rep("", length(inputs)), upper = rep("", length(inputs)), ...) {
  options <- jaspTools::analysisOptions("doeSurrogateOptimization")
  options$response     <- response
  options$inputs       <- inputs
  options$searchBounds <- lapply(seq_along(inputs), function(i)
    list(variable = inputs[i], lowerSearchBound = lower[i], upperSearchBound = upper[i]))
  options$plotHorizontalInput <- inputs[1]
  options$plotVerticalInput   <- if (length(inputs) > 1) inputs[2] else ""
  options$plotGridPoints      <- 20L
  options$candidatePoints     <- 300L
  options$setSeed             <- TRUE
  options$seed                <- 1L
  for (plot in c("predictedMeanPlot", "predictionSdPlot", "acquisitionPlot", "infillPathPlot", "convergencePlot",
                 "observedVsPredictedPlot", "constrainedSpacePlot", "dashboardPlot"))
    options[[plot]] <- FALSE
  settings <- list(...)
  for (name in names(settings))
    options[[name]] <- settings[[name]]
  options
}

surrogateRun <- function(data, options) {
  set.seed(1)
  jaspTools::runAnalysis("doeSurrogateOptimization", data, options, view = FALSE, quiet = TRUE)
}

suggestionRows <- function(results) results[["results"]][["suggestionsTable"]][["data"]]
suggestedInputs <- function(results, k) {
  t(vapply(suggestionRows(results), function(row) vapply(seq_len(k), function(i) row[[paste0("input", i)]], numeric(1)), numeric(k)))
}
errorMessage <- function(results) {
  if (!is.null(results[["results"]][["errorMessage"]])) results[["results"]][["errorMessage"]] else ""
}

#### Acquisition functions ####

test_that("Expected improvement agrees with the closed form", {
  ei <- jaspQualityControl:::.doeExpectedImprovement
  # mean 8.5, sd 1.2, best 6, no exploration: z = 2.0833
  expect_equal(ei(8.5, 1.2, 6, 0, "maximize"), 2.5083, tolerance = 1e-4)
  # mean 2.8, sd 0.8, best 2.0, exploration 0.01: z = 0.9875
  z <- (2.8 - 2.0 - 0.01) / 0.8
  expect_equal(ei(2.8, 0.8, 2.0, 0.01, "maximize"), (2.8 - 2.0 - 0.01) * pnorm(z) + 0.8 * dnorm(z))
  expect_equal(ei(2.8, 0.8, 2.0, 0.01, "maximize"), 0.8582, tolerance = 1e-4)
  # vectorized, zero where the prediction is certain
  mean <- c(1, 3, 5, 2)
  sd   <- c(0.5, 0, 2, 0)
  expect_equal(ei(mean, sd, 2.5, 0.1, "maximize")[c(2, 4)], c(0, 0))
  zs <- (mean[c(1, 3)] - 2.5 - 0.1) / sd[c(1, 3)]
  expect_equal(ei(mean, sd, 2.5, 0.1, "maximize")[c(1, 3)], (mean[c(1, 3)] - 2.6) * pnorm(zs) + sd[c(1, 3)] * dnorm(zs))
  # minimization mirrors maximization of the negated response
  expect_equal(ei(mean, sd, 2.5, 0.1, "minimize"), ei(-mean, sd, -2.5, 0.1, "maximize"))
  expect_true(all(ei(mean, sd, 2.5, 0.1, "minimize") >= 0))
})

test_that("Upper and lower confidence bounds", {
  ucb <- jaspQualityControl:::.doeUpperConfidenceBound
  expect_equal(ucb(c(1, 2), c(0.5, 1), 2, "maximize"), c(2, 4))
  expect_equal(ucb(c(1, 2), c(0.5, 1), 2, "minimize"), c(0, 0))
  expect_equal(ucb(3, 0.7, 0, "maximize"), 3)
})

test_that("Latin hypercube candidates have one point per stratum in every column", {
  set.seed(123)
  design <- jaspQualityControl:::.doeLhsRandom(25, 3)
  expect_equal(dim(design), c(25, 3))
  expect_true(all(design > 0 & design < 1))
  for (j in 1:3)
    expect_setequal(ceiling(design[, j] * 25), 1:25)
})

#### Linear constraints ####

test_that("Linear constraints are parsed into A x <= b", {
  parse <- jaspQualityControl:::.doeParseLinearConstraints
  inputs <- c("x1", "x2", "x10", "Feed rate")
  constraints <- parse("x1 + x2 <= 5; 2*x1 - 0.5 x10 >= -1; x2/4 + 3 < x1 - 1; `Feed rate` <= 2 * x2 + 1e2", inputs)
  expect_equal(constraints[["A"]], rbind(c(1, 1, 0, 0), c(-2, 0, 0.5, 0), c(-1, 0.25, 0, 0), c(0, -2, 0, 1)))
  expect_equal(constraints[["b"]], c(5, 1, -4, 100))
  expect_null(parse("  ", inputs))
  expect_equal(parse("Feed rate - x1 >= 0", inputs)[["A"]], matrix(c(1, 0, 0, -1), nrow = 1))
  # violation in original units
  x <- rbind(c(1, 1, 0, 0), c(4, 3, 0, 0))
  expect_equal(jaspQualityControl:::.doeConstraintViolation(x, parse("x1 + x2 <= 5", inputs)), c(0, 2))
})

test_that("Malformed linear constraints give clear errors", {
  parse <- function(text) jaspQualityControl:::.doeParseLinearConstraints(text, c("x1", "x2"))
  expect_error(parse("x1 + x3 <= 5"), "'x3', which is not one of the inputs \\(x1, x2\\)")
  expect_error(parse("x1 + x2"), "exactly one comparison")
  expect_error(parse("x1 + x2 = 5"), "equality")
  expect_error(parse("x1 * x2 <= 5"), "not a linear inequality")
  expect_error(parse("5 / x1 <= 5"), "not a linear inequality")
  expect_error(parse("x1 + <= 5"), "not a linear inequality")
  expect_error(parse("x1 <= x2 <= 5"), "exactly one comparison")
  expect_error(parse("3 <= 5"), "does not contain any input")
  expect_error(parse("x1 + (x2) <= 5"), "cannot be read")
  expect_error(parse("x1 / 0 <= 5"), "divides by zero")
})

#### Kriging model ####

testSurface <- function(x1, x2) -((x1 - 0.3)^2 + (x2 + 0.4)^2) + 2 * sin(2 * x1) * cos(2 * x2)

test_that("Without nugget the model interpolates the runs and equals a direct DiceKriging fit", {
  set.seed(2024)
  design <- 2 * jaspQualityControl:::.doeLhsRandom(12, 2) - 1
  data   <- data.frame(x1 = design[, 1], x2 = design[, 2], y = testSurface(design[, 1], design[, 2]))
  options <- surrogateOptions("y", c("x1", "x2"), lower = c("-1", "-1"), upper = c("1", "1"))
  results <- surrogateRun(data, options)
  expect_identical(results[["status"]], "complete")

  # same scaling, seed and settings as the analysis
  scaled <- data.frame(x1 = (data$x1 + 1) / 2, x2 = (data$x2 + 1) / 2)
  set.seed(1)
  direct <- DiceKriging::km(~1, design = scaled, response = data$y, covtype = "matern5_2", control = list(trace = FALSE))

  ranges <- vapply(results[["results"]][["hyperparameterTable"]][["data"]], function(row) row[["rangeScaled"]], numeric(1))
  expect_equal(ranges, direct@covariance@range.val, tolerance = 1e-6)
  rangesOriginal <- vapply(results[["results"]][["hyperparameterTable"]][["data"]], function(row) row[["range"]], numeric(1))
  expect_equal(rangesOriginal, 2 * direct@covariance@range.val, tolerance = 1e-6)
  summaryRow <- results[["results"]][["modelSummaryTable"]][["data"]][[1]]
  expect_equal(summaryRow[["logLik"]], direct@logLik, tolerance = 1e-6)
  expect_equal(summaryRow[["variance"]], direct@covariance@sd2, tolerance = 1e-6)
  expect_equal(summaryRow[["nugget"]], 0)
  expect_equal(summaryRow[["bestResponse"]], max(data$y))
  expect_equal(summaryRow[["bestRow"]], which.max(data$y))

  prediction <- jaspQualityControl:::.doeSurrogatePredict(direct, as.matrix(scaled))
  expect_equal(prediction[["mean"]], data$y, tolerance = 1e-8)
  expect_true(all(prediction[["sd"]] < 1e-6))
})

test_that("Expected improvement on a grid equals the formula on DiceKriging predictions; the suggestion is the feasible argmax", {
  set.seed(7)
  design <- 2 * jaspQualityControl:::.doeLhsRandom(10, 2) - 1
  y      <- testSurface(design[, 1], design[, 2])
  u      <- (design + 1) / 2
  set.seed(3)
  model <- DiceKriging::km(~1, design = data.frame(x1 = u[, 1], x2 = u[, 2]), response = y, covtype = "matern5_2",
                           control = list(trace = FALSE))

  grid       <- as.matrix(expand.grid(x1 = seq(0, 1, length.out = 40), x2 = seq(0, 1, length.out = 40)))
  prediction <- DiceKriging::predict.km(model, data.frame(grid), type = "UK", checkNames = FALSE)
  z          <- (prediction$mean - max(y)) / prediction$sd
  reference  <- ifelse(prediction$sd > 0, (prediction$mean - max(y)) * pnorm(z) + prediction$sd * dnorm(z), 0)
  helper     <- jaspQualityControl:::.doeSurrogatePredict(model, grid)
  expect_equal(helper[["mean"]], prediction$mean)
  expect_equal(helper[["sd"]], prediction$sd)
  expect_equal(jaspQualityControl:::.doeExpectedImprovement(helper[["mean"]], helper[["sd"]], max(y), 0, "maximize"), reference)

  # the suggestion is at least as good as the best candidate and lies in the search region
  options <- list(trendType = "constant", covarianceType = "matern5_2", nuggetEstimate = FALSE, goal = "maximize",
                  acquisitionFunction = "expectedImprovement", eiExploration = 0, ucbBeta = 2, candidatePoints = 400L,
                  numberOfSuggestions = 1L)
  fit <- list(model = model, u = u, y = y, lower = c(-1, -1), upper = c(1, 1))
  suggestion <- jaspQualityControl:::.doeSurrogateSuggest(fit, NULL, options, seed = 11)
  set.seed(11)
  candidates <- jaspQualityControl:::.doeLhsRandom(400, 2)
  candidateEi <- with(jaspQualityControl:::.doeSurrogatePredict(model, candidates),
                      jaspQualityControl:::.doeExpectedImprovement(mean, sd, max(y), 0, "maximize"))
  expect_gte(suggestion[["acquisition"]], max(candidateEi))
  expect_equal(suggestion[["x"]], 2 * suggestion[["u"]] - 1)
  expect_true(all(suggestion[["x"]] >= -1 & suggestion[["x"]] <= 1))
  # at most a little better than the best point of the fine grid (polishing finds the local maximum)
  expect_lte(suggestion[["acquisition"]], max(reference) * 1.05 + 1e-8)
})

#### One input: sequential optimization ####

test_that("One input: the suggestion lies near the maximum and improves the best value", {
  f    <- function(x) -(x - 3)^2 + 10
  data <- data.frame(x = c(0, 1, 2, 4, 5), y = f(c(0, 1, 2, 4, 5)))
  options <- surrogateOptions("y", "x", lower = "0", upper = "5", predictedMeanPlot = TRUE, acquisitionPlot = TRUE,
                              infillPathPlot = TRUE, convergencePlot = TRUE, predictionSdPlot = TRUE)
  results <- surrogateRun(data, options)
  expect_identical(results[["status"]], "complete")
  first <- suggestedInputs(results, 1)[1, 1]
  expect_gt(first, 2)
  expect_lt(first, 4)

  # run the suggestion, append it and analyse again
  data2    <- rbind(data, data.frame(x = first, y = f(first)))
  results2 <- surrogateRun(data2, options)
  expect_gt(results2[["results"]][["modelSummaryTable"]][["data"]][[1]][["bestResponse"]], max(data$y))
  second <- suggestedInputs(results2, 1)[1, 1]
  expect_gt(second, 2)
  expect_lt(second, 4)

  for (plot in c("predictedMeanPlot", "acquisitionPlot", "infillPathPlot", "convergencePlot", "predictionSdPlot"))
    expect_identical(results2[["results"]][[plot]][["status"]], "complete", info = plot)
})

#### Constraints ####

test_that("Suggestions satisfy the linear constraint", {
  f <- function(x1, x2) 15 - (x1 - 2)^2 - (x2 - 2.5)^2
  set.seed(42)
  design <- 5 * jaspQualityControl:::.doeLhsRandom(10, 2)
  design <- design[rowSums(design) <= 5, , drop = FALSE]
  data   <- data.frame(x1 = design[, 1], x2 = design[, 2], y = f(design[, 1], design[, 2]))
  for (acquisition in c("expectedImprovement", "upperConfidenceBound")) {
    options <- surrogateOptions("y", c("x1", "x2"), lower = c("0", "0"), upper = c("5", "5"),
                                linearConstraints = "x1 + x2 <= 5", numberOfSuggestions = 3L, acquisitionFunction = acquisition)
    results <- surrogateRun(data, options)
    expect_identical(results[["status"]], "complete")
    x <- suggestedInputs(results, 2)
    expect_equal(nrow(x), 3)
    expect_true(all(rowSums(x) <= 5 + 1e-8), info = acquisition)
    expect_true(all(x >= 0 & x <= 5), info = acquisition)
  }
})

#### Example data ####

test_that("Example data: noisy response with a nugget and a constraint", {
  data    <- read.csv(exampleJaspFile("KrigingBayesianOptimization.csv"))
  options <- surrogateOptions("Score", c("x1", "x2"), lower = c("0", "0"), upper = c("5", "5"),
                              nuggetEstimate = TRUE, linearConstraints = "x1 + x2 <= 5", numberOfSuggestions = 2L,
                              numberOfInitialRuns = 5L, leaveOneOutTable = TRUE, predictedMeanPlot = TRUE,
                              acquisitionPlot = TRUE, infillPathPlot = TRUE, convergencePlot = TRUE,
                              observedVsPredictedPlot = TRUE, constrainedSpacePlot = TRUE, dashboardPlot = TRUE)
  results <- surrogateRun(data, options)
  expect_identical(results[["status"]], "complete")

  summaryRow <- results[["results"]][["modelSummaryTable"]][["data"]][[1]]
  expect_equal(summaryRow[["runs"]], 18)
  expect_equal(summaryRow[["bestResponse"]], max(data$Score))
  expect_gt(summaryRow[["nugget"]], 0)

  x <- suggestedInputs(results, 2)
  expect_equal(nrow(x), 2)
  expect_true(all(rowSums(x) <= 5 + 1e-8))

  # leave-one-out statistics equal those of DiceKriging
  scaled <- data.frame(x1 = data$x1 / 5, x2 = data$x2 / 5)
  set.seed(1)
  direct <- DiceKriging::km(~1, design = scaled, response = data$Score, covtype = "matern5_2", nugget.estim = TRUE,
                            control = list(trace = FALSE))
  loo    <- DiceKriging::leaveOneOut.km(direct, type = "UK", trend.reestim = TRUE)
  looRow <- results[["results"]][["leaveOneOutTable"]][["data"]][[1]]
  expect_equal(looRow[["rmse"]], sqrt(mean((data$Score - loo$mean)^2)), tolerance = 1e-6)
  expect_equal(looRow[["q2"]], 1 - sum((data$Score - loo$mean)^2) / sum((data$Score - mean(data$Score))^2), tolerance = 1e-6)

  # with a nugget the predicted mean response is smooth at the runs: y - nugget * C^-1 (y - F beta)
  predict  <- jaspQualityControl:::.doeSurrogatePredict
  smoothed <- data$Score - direct@covariance@nugget * backsolve(direct@T, direct@z)
  expect_equal(predict(direct, as.matrix(scaled))[["mean"]], as.numeric(smoothed), tolerance = 1e-8)
  expect_false(isTRUE(all.equal(as.numeric(smoothed), data$Score)))
  # elsewhere it agrees with predict.km(), whose standard deviation also contains the noise
  set.seed(9)
  newPoints <- matrix(runif(10), 5)
  reference <- DiceKriging::predict.km(direct, data.frame(x1 = newPoints[, 1], x2 = newPoints[, 2]), type = "UK", checkNames = FALSE)
  expect_equal(predict(direct, newPoints)[["mean"]], reference$mean, tolerance = 1e-8)
  expect_equal(predict(direct, newPoints)[["sd"]]^2, reference$sd^2 - direct@covariance@nugget, tolerance = 1e-8)
  # the expected improvement is relative to the best smoothed mean at the runs
  expect_match(vapply(results[["results"]][["suggestionsTable"]][["footnotes"]], function(x) x[["text"]], character(1)),
               sprintf("best predicted mean at the observed runs \\(%s\\)", format(signif(max(smoothed), 6))), all = FALSE)

  for (plot in c("predictedMeanPlot", "acquisitionPlot", "infillPathPlot", "convergencePlot", "observedVsPredictedPlot",
                 "constrainedSpacePlot", "dashboardPlot"))
    expect_identical(results[["results"]][[plot]][["status"]], "complete", info = plot)

  # the convergence plot depends on the data only
  plotName <- results[["results"]][["convergencePlot"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "convergence-plot")
})

test_that("Plot axes: the selected inputs, otherwise the first (other) input; the rest is held at the chosen values", {
  axes <- jaspQualityControl:::.doeSurrogatePlotAxes
  fit  <- list(x = cbind(a = c(1, 2, 3), b = c(4, 5, 6), c = c(7, 8, 9)), y = c(2, 5, 1), lower = c(0, 0, 0), upper = c(4, 10, 20))
  options <- list(plotHorizontalInput = "c", plotVerticalInput = "a", plotOtherInputsAt = "bestObserved", goal = "maximize")
  expect_equal(axes(fit, options)[c("axes", "held")], list(axes = c(3, 1), held = 2))
  expect_equal(axes(fit, options)[["values"]], c(2, 5, 8))
  options$plotVerticalInput <- "c"
  expect_equal(axes(fit, options)[["axes"]], c(3, 1))
  options$plotHorizontalInput <- ""
  options$plotVerticalInput   <- ""
  options$plotOtherInputsAt   <- "center"
  options$goal                <- "minimize"
  expect_equal(axes(fit, options)[c("axes", "held", "values")], list(axes = c(1, 2), held = 3, values = c(2, 5, 10)))
})

test_that("Surface plots show only the runs inside the search region", {
  data <- data.frame(a = c(0.2, 1.1, 2.3, 3.4, 4.6, 5.5, 6.7, 7.4, 8.6, 9.5, 0.9, 5.1),
                     b = c(5.3, 9.1, 1.7, 7.6, 3.2, 0.4, 6.4, 2.6, 8.4, 4.4, 2.1, 6.9))
  data$y <- with(data, -(a - 4)^2 - (b - 5)^2)
  options <- surrogateOptions("y", c("a", "b"), lower = c("1", "1"), upper = c("9", "9"), predictedMeanPlot = TRUE)
  results <- surrogateRun(data, options)
  expect_identical(results[["status"]], "complete")
  plotName <- results[["results"]][["predictedMeanPlot"]][["data"]]
  built    <- ggplot2::ggplot_build(results[["state"]][["figures"]][[plotName]][["obj"]])
  # the axes end at the edges of the raster, half a grid cell beyond the search region
  halfCell <- 8 / (options$plotGridPoints - 1) / 2
  expect_equal(built$layout$panel_params[[1]]$x.range, c(1, 9) + c(-1, 1) * halfCell)
  expect_equal(built$layout$panel_params[[1]]$y.range, c(1, 9) + c(-1, 1) * halfCell)
  runs <- Filter(function(layer) "shape" %in% names(layer) && all(layer$shape == 21), built$data)
  expect_length(runs, 1L)
  expect_equal(nrow(runs[[1]]), sum(data$a >= 1 & data$a <= 9 & data$b >= 1 & data$b <= 9))
})

test_that("Plots with constraints: one opaque raster, infeasible cells grey; legends below the infill path and constraint plots", {
  data <- data.frame(a = c(0.2, 1.1, 2.3, 3.4, 4.6, 5.5, 6.7, 7.4, 8.6, 9.5, 0.9, 5.1),
                     b = c(5.3, 9.1, 1.7, 7.6, 3.2, 0.4, 6.4, 2.6, 8.4, 4.4, 2.1, 6.9))
  data$y <- with(data, -(a - 4)^2 - (b - 5)^2)
  options <- surrogateOptions("y", c("a", "b"), linearConstraints = "a + b <= 12", acquisitionPlot = TRUE, infillPathPlot = TRUE,
                              constrainedSpacePlot = TRUE)
  results <- surrogateRun(data, options)
  plotObject <- function(name) results[["state"]][["figures"]][[results[["results"]][[name]][["data"]]]][["obj"]]
  for (name in c("infillPathPlot", "constrainedSpacePlot"))
    expect_identical(plotObject(name)$theme$legend.position, "bottom", info = name)

  # a semi-transparent raster on top would make the conversion to the interactive plot very slow
  for (name in c("acquisitionPlot", "constrainedSpacePlot")) {
    rasters <- Filter(function(layer) inherits(layer$geom, "GeomRaster"), plotObject(name)$layers)
    expect_length(rasters, 1L)
    expect_null(rasters[[1]]$mapping$alpha)
  }
  acquisition <- plotObject("acquisitionPlot")$data
  infeasible  <- acquisition$x + acquisition$y > 12 + 1e-6
  expect_true(any(infeasible))
  expect_true(all(is.na(acquisition$z[infeasible])))
  expect_false(anyNA(acquisition$z[acquisition$x + acquisition$y < 12 - 1e-6]))
})

#### Input checks ####

test_that("Invalid search bounds, constraints and too few runs give errors", {
  data <- data.frame(x1 = c(0.1, 0.5, 0.9, 0.3, 0.7, 0.2), x2 = c(0.2, 0.8, 0.4, 0.6, 0.1, 0.9))
  data$y <- data$x1 + data$x2^2

  results <- surrogateRun(data, surrogateOptions("y", c("x1", "x2"), lower = c("abc", "")))
  expect_match(errorMessage(results), "lower search bound of x1 \\('abc'\\) is not a number")

  results <- surrogateRun(data, surrogateOptions("y", c("x1", "x2"), lower = c("", "1"), upper = c("", "0.5")))
  expect_match(errorMessage(results), "lower search bound of x2 \\(1\\) must be smaller than its upper search bound \\(0.5\\)")

  results <- surrogateRun(data, surrogateOptions("y", c("x1", "x2"), linearConstraints = "x1 + x3 <= 1"))
  expect_match(errorMessage(results), "'x3', which is not one of the inputs")

  results <- surrogateRun(data, surrogateOptions("y", c("x1", "x2"), linearConstraints = "x1 + x2"))
  expect_match(errorMessage(results), "exactly one comparison")

  # constant trend: 1 + 2 ranges + variance = 4 parameters; a linear trend adds 2
  results <- surrogateRun(data, surrogateOptions("y", c("x1", "x2"), trendType = "linear"))
  expect_match(errorMessage(results), "has 6 parameters .* at least 7 complete runs; the data have 6")

  results <- surrogateRun(rbind(data, data[1, ]), surrogateOptions("y", c("x1", "x2")))
  expect_match(errorMessage(results), "identical input settings")

  # constraints that exclude the whole search region
  results <- surrogateRun(data, surrogateOptions("y", c("x1", "x2"), linearConstraints = "x1 + x2 >= 10"))
  expect_identical(results[["results"]][["suggestionsTable"]][["status"]], "error")
})

test_that("The form provides every option the analysis reads", {
  path    <- testthat::test_path("..", "..", "R", "doeSurrogateOptimization.R")
  skip_if_not(file.exists(path), "R source not available (installed package)")
  source  <- readLines(path)
  read    <- unique(unlist(regmatches(source, gregexpr('options\\[\\["[A-Za-z]+"\\]\\]', source))))
  read    <- gsub('options\\[\\["|"\\]\\]', "", read)
  deps    <- unlist(lapply(c(".doeSurrogateModelDependencies", ".doeSurrogateAcquisitionDependencies", ".doeSurrogatePlotSettings"),
                           function(name) get(name, envir = asNamespace("jaspQualityControl"))))
  formOptions <- c(names(jaspTools::analysisOptions("doeSurrogateOptimization")), "inputs", "searchBounds")
  expect_true(all(c(read, deps) %in% formOptions), info = paste(setdiff(c(read, deps), formOptions), collapse = ", "))
})
