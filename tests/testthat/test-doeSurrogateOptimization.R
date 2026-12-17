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
  expect_error(parse("x1 + x2 <= 5, x1 >= 1"), "Separate several constraints by semicolons")
  expect_error(parse("x1 <= 2,5"), "use a point as decimal separator")
})

test_that("Signs, the minus sign character and inputs named like numbers", {
  parse <- jaspQualityControl:::.doeParseLinearConstraints
  expect_equal(parse("2 * -1 * x1 \u2212 x2 <= -3 * -1", c("x1", "x2"))[c("A", "b")], list(A = matrix(c(-2, -1), nrow = 1), b = 3))
  expect_equal(parse("x1 / -2 >= \u22121", c("x1", "x2"))[c("A", "b")], list(A = matrix(c(0.5, 0), nrow = 1), b = 1))
  # a bare number is a number; an input whose name is a number is written between backticks
  expect_equal(parse("2 * `2` + x <= 2", c("2", "x"))[c("A", "b")], list(A = matrix(c(2, 1), nrow = 1), b = 2))
  # commas, comparison signs and minus sign characters between backticks belong to the name
  inputs <- c("Temp, C", "a<b", "x \u2212 y")
  expect_equal(parse("`Temp, C` + `a<b` - 2 * `x \u2212 y` \u2264 5", inputs)[c("A", "b")], list(A = matrix(c(1, 1, -2), nrow = 1), b = 5))
  # the minus sign character in a search bound
  expect_equal(jaspQualityControl:::.doeSurrogateParseBound("\u22121.5", 0, "x", TRUE), -1.5)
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

  # same scaling and settings as the analysis; the analysis keeps the best of the fits from five starting seeds
  scaled     <- data.frame(x1 = (data$x1 + 1) / 2, x2 = (data$x2 + 1) / 2)
  startSeeds <- jaspQualityControl:::.doeSurrogateStartSeeds(1)
  expect_equal(startSeeds[1], 1)
  expect_length(unique(startSeeds), 5)
  fits <- lapply(startSeeds, function(seed) {
    set.seed(seed)
    DiceKriging::km(~1, design = scaled, response = data$y, covtype = "matern5_2", control = list(trace = FALSE))
  })
  direct <- fits[[which.max(vapply(fits, function(model) model@logLik, numeric(1)))]]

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
  suggestion <- jaspQualityControl:::.doeSurrogateSuggest(fit, NULL, options, seed = 11, allowed = rep(TRUE, length(y)))
  set.seed(11)
  candidates <- jaspQualityControl:::.doeLhsRandom(400, 2)
  # candidates closer than the minimum distance to a run are left out
  candidates <- candidates[jaspQualityControl:::.doeSurrogateDistance(candidates, u) >= 0.02, ]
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

test_that("The best value so far uses only runs inside the search region that satisfy the constraints", {
  f <- function(a, b) a + b - 0.3 * (a - 1)^2
  set.seed(11)
  design <- 2 * jaspQualityControl:::.doeLhsRandom(12, 2)
  data   <- data.frame(a = design[, 1], b = design[, 2], y = f(design[, 1], design[, 2]))
  feasible <- data$a + data$b <= 1.5
  # the best run overall violates the constraint
  expect_false(feasible[which.max(data$y)])

  options <- surrogateOptions("y", c("a", "b"), lower = c("0", "0"), upper = c("2", "2"), linearConstraints = "a + b <= 1.5",
                              convergencePlot = TRUE)
  results <- surrogateRun(data, options)
  expect_identical(results[["status"]], "complete")
  footnotes <- vapply(results[["results"]][["suggestionsTable"]][["footnotes"]], function(x) x[["text"]], character(1))
  expect_match(footnotes, sprintf("best observed response \\(%s\\)", format(signif(max(data$y[feasible]), 6))), all = FALSE)
  expect_match(footnotes, sprintf("%i runs lie outside the search region or violate the linear constraints", sum(!feasible)), all = FALSE)
  expect_false(any(grepl("practically zero", footnotes)))
  expect_gt(suggestionRows(results)[[1]][["acquisition"]], 0)
  summaryRow <- results[["results"]][["modelSummaryTable"]][["data"]][[1]]
  expect_equal(summaryRow[["bestResponse"]], max(data$y[feasible]))
  expect_equal(summaryRow[["bestRow"]], which(feasible)[which.max(data$y[feasible])])

  # the best so far in the convergence plot
  plotObject <- results[["state"]][["figures"]][[results[["results"]][["convergencePlot"]][["data"]]]][["obj"]]
  steps <- Filter(function(layer) inherits(layer$geom, "GeomStep"), plotObject$layers)[[1]]$data
  expect_equal(max(steps$best), max(data$y[feasible]))

  # runs outside narrower search bounds do not count either
  results <- surrogateRun(data, surrogateOptions("y", c("a", "b"), lower = c("0", "0"), upper = c("1", "1")))
  inside  <- data$a <= 1 & data$b <= 1
  expect_equal(results[["results"]][["modelSummaryTable"]][["data"]][[1]][["bestResponse"]], max(data$y[inside]))
  expect_gt(suggestionRows(results)[[1]][["acquisition"]], 0)
})

test_that("Without an allowed run the reference value is the best predicted mean in the feasible region", {
  data <- data.frame(a = c(0.6, 1.9, 1.2, 0.9, 1.6, 1.4, 0.7, 2.0, 1.1, 1.8),
                     b = c(1.5, 0.8, 1.9, 0.6, 1.3, 0.5, 2.0, 1.7, 1.1, 1.0))
  data$y <- with(data, -(a - 0.3)^2 - (b - 0.2)^2)
  expect_true(all(data$a + data$b > 0.8))
  options <- surrogateOptions("y", c("a", "b"), lower = c("0", "0"), upper = c("2", "2"), linearConstraints = "a + b <= 0.8",
                              convergencePlot = TRUE)
  results <- surrogateRun(data, options)
  expect_identical(results[["status"]], "complete")
  footnotes <- vapply(results[["results"]][["suggestionsTable"]][["footnotes"]], function(x) x[["text"]], character(1))
  expect_match(footnotes, "No run lies inside the search region and satisfies the linear constraints, so the expected improvement is over the best predicted mean", all = FALSE)
  x <- suggestedInputs(results, 2)
  expect_lte(sum(x), 0.8 + 1e-8)
  expect_gt(suggestionRows(results)[[1]][["acquisition"]], 0)

  # in a batch, the reference value does not drop below the best predicted mean in the feasible region
  options$numberOfSuggestions <- 3L
  set.seed(1)
  model  <- DiceKriging::km(~1, design = data.frame(x1 = data$a / 2, x2 = data$b / 2), response = data$y, covtype = "matern5_2",
                            control = list(trace = FALSE))
  fit    <- list(model = model, u = cbind(data$a, data$b) / 2, y = data$y, lower = c(0, 0), upper = c(2, 2))
  constraints <- jaspQualityControl:::.doeParseLinearConstraints("a + b <= 0.8", c("a", "b"))
  batch  <- jaspQualityControl:::.doeSurrogateSuggest(fit, constraints, options, seed = 1, allowed = rep(FALSE, nrow(data)))
  expect_identical(batch[["bestReference"]], "feasibleRegion")
  expect_equal(nrow(batch[["x"]]), 3)
  expect_true(all(rowSums(batch[["x"]]) <= 0.8 + 1e-8))
  set.seed(1)
  candidates <- jaspQualityControl:::.doeSurrogateCandidates(options$candidatePoints, 2, constraints, c(0, 0), c(2, 2))
  firstBest  <- max(jaspQualityControl:::.doeSurrogatePredict(model, candidates[["u"]])[["mean"]])
  expect_equal(batch[["best"]], firstBest)
  # the second suggestion: model updated with the first one at its predicted mean; the reference is the better of the
  # feasible-region value and that believed response
  predict  <- jaspQualityControl:::.doeSurrogatePredict
  believed <- predict(model, batch[["u"]][1, , drop = FALSE])[["mean"]]
  updated  <- jaspQualityControl:::.doeSurrogateKm(rbind(fit$u, batch[["u"]][1, ]), c(fit$y, believed), options, 1,
                                                   jaspQualityControl:::.doeSurrogateCovariance(model))
  second   <- predict(updated, batch[["u"]][2, , drop = FALSE])
  # the believed response is worse than the feasible-region value, so the reference matters here
  expect_lt(believed, firstBest)
  expect_equal(batch[["acquisition"]][2],
               jaspQualityControl:::.doeExpectedImprovement(second$mean, second$sd, max(firstBest, believed), options$eiExploration, "maximize"),
               tolerance = 1e-8)
  summaryTable <- results[["results"]][["modelSummaryTable"]]
  expect_null(summaryTable[["data"]][[1]][["bestRow"]])
  expect_match(vapply(summaryTable[["footnotes"]], function(x) x[["text"]], character(1)), "there is no best observed run", all = FALSE)
  expect_identical(results[["results"]][["convergencePlot"]][["status"]], "complete")
})

# noisy test function on [0, 5]^2, simulated
batchData <- function() {
  set.seed(5)
  design <- 5 * jaspQualityControl:::.doeLhsRandom(15, 2)
  data   <- data.frame(a = design[, 1], b = design[, 2])
  data$y <- with(data, 10 - (a - 2)^2 - (b - 2.5)^2 + sin(2 * a)) + rnorm(15, sd = 0.2)
  data
}

expectDistinctSuggestions <- function(results, data, width = 5) {
  x <- suggestedInputs(results, 2) / width
  u <- as.matrix(data[, c("a", "b")]) / width
  expect_true(all(jaspQualityControl:::.doeSurrogateDistance(x, u) >= 0.02 - 1e-9))
  if (nrow(x) > 1)
    expect_gte(min(dist(x)), 0.02 - 1e-9)
}

test_that("Batches of confidence-bound suggestions do not repeat a setting", {
  data <- batchData()
  for (nugget in c(FALSE, TRUE)) {
    options <- surrogateOptions("y", c("a", "b"), lower = c("0", "0"), upper = c("5", "5"), nuggetEstimate = nugget,
                                acquisitionFunction = "upperConfidenceBound", goal = "minimize", numberOfSuggestions = 4L)
    results <- surrogateRun(data, options)
    expect_identical(results[["status"]], "complete")
    expect_equal(length(suggestionRows(results)), 4, info = paste("nugget", nugget))
    expectDistinctSuggestions(results, data)
    footnotes <- vapply(results[["results"]][["suggestionsTable"]][["footnotes"]], function(x) x[["text"]], character(1))
    expect_match(footnotes, "Suggestions keep a distance of at least 0.02", all = FALSE)
    expect_false(any(grepl("leading minor", footnotes)))
  }
})

test_that("An expected improvement of zero everywhere gives a warning and distinct suggestions", {
  data    <- batchData()
  options <- surrogateOptions("y", c("a", "b"), lower = c("0", "0"), upper = c("5", "5"), eiExploration = 1000,
                              numberOfSuggestions = 3L)
  results <- surrogateRun(data, options)
  expect_identical(results[["status"]], "complete")
  expect_equal(length(suggestionRows(results)), 3)
  expectDistinctSuggestions(results, data)
  footnotes <- results[["results"]][["suggestionsTable"]][["footnotes"]]
  warning   <- Filter(function(x) grepl("practically zero in the whole feasible search region", x[["text"]]), footnotes)
  expect_length(warning, 1L)
})

test_that("A small feasible region gets further candidate points", {
  set.seed(2)
  design <- jaspQualityControl:::.doeLhsRandom(12, 2)
  data   <- data.frame(a = design[, 1], b = design[, 2])
  data$y <- with(data, -(a - 0.3)^2 - (b - 0.6)^2)
  options <- surrogateOptions("y", c("a", "b"), lower = c("0", "0"), upper = c("1", "1"), linearConstraints = "a + b <= 0.03",
                              candidatePoints = 1000L)
  results <- surrogateRun(data, options)
  expect_identical(results[["results"]][["suggestionsTable"]][["status"]], "complete")
  x <- suggestedInputs(results, 2)
  expect_true(all(rowSums(x) <= 0.03 + 1e-8 & x >= 0))
  footnotes <- vapply(results[["results"]][["suggestionsTable"]][["footnotes"]], function(x) x[["text"]], character(1))
  expect_match(footnotes, "Only a small part of the search region satisfies the linear constraints: [0-9]+ of [0-9,]+ random points do", all = FALSE)

  # the candidates: at least 100 feasible points, and an error that says how many points were tried if there are none
  set.seed(1)
  constraints <- jaspQualityControl:::.doeParseLinearConstraints("a + b <= 0.03", c("a", "b"))
  candidates  <- jaspQualityControl:::.doeSurrogateCandidates(1000, 2, constraints, c(0, 0), c(1, 1))
  expect_gte(nrow(candidates[["u"]]), 100)
  expect_true(all(rowSums(candidates[["u"]]) <= 0.03 + 1e-10))
  expect_error(jaspQualityControl:::.doeSurrogateCandidates(1000, 2, jaspQualityControl:::.doeParseLinearConstraints("a + b <= -1", c("a", "b")),
                                                            c(0, 0), c(1, 1), maximumDraws = 3e4),
               "None of 31,000 random points in the search region satisfies the linear constraints")
})

test_that("A numerically singular covariance matrix gives an advice instead of the error of the Cholesky decomposition", {
  set.seed(2)
  design <- jaspQualityControl:::.doeLhsRandom(10, 2)
  data   <- data.frame(a = design[, 1], b = design[, 2])
  data$a[2] <- data$a[1]
  data$b[2] <- data$b[1] + 1e-9
  data$y <- data$a + data$b^2
  results <- surrogateRun(data, surrogateOptions("y", c("a", "b")))
  message <- results[["results"]][["modelSummaryTable"]][["error"]][["errorMessage"]]
  expect_match(message, "numerically singular")
  expect_match(message, "Estimate nugget")
  expect_false(grepl("leading minor", message))
  expect_identical(jaspQualityControl:::.doeSurrogateFitErrorMessage("other problem"), "The Kriging model could not be fitted: other problem")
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

  # leave-one-out statistics equal those of DiceKriging (best of the fits from the five starting seeds)
  scaled <- data.frame(x1 = data$x1 / 5, x2 = data$x2 / 5)
  fits   <- lapply(jaspQualityControl:::.doeSurrogateStartSeeds(1), function(seed) {
    set.seed(seed)
    DiceKriging::km(~1, design = scaled, response = data$Score, covtype = "matern5_2", nugget.estim = TRUE, control = list(trace = FALSE))
  })
  direct <- fits[[which.max(vapply(fits, function(model) model@logLik, numeric(1)))]]
  expect_equal(summaryRow[["logLik"]], direct@logLik, tolerance = 1e-6)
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
               sprintf("best predicted mean at the runs \\(%s\\)", format(signif(max(smoothed), 6))), all = FALSE)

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
  allowed <- rep(TRUE, 3)
  options <- list(plotHorizontalInput = "c", plotVerticalInput = "a", plotOtherInputsAt = "bestObserved", goal = "maximize")
  expect_equal(axes(fit, options, allowed)[c("axes", "held")], list(axes = c(3, 1), held = 2))
  expect_equal(axes(fit, options, allowed)[["values"]], c(2, 5, 8))
  # the best run outside the search region or violating the constraints is not used
  expect_equal(axes(fit, options, c(TRUE, FALSE, TRUE))[["values"]], c(1, 4, 7))
  expect_equal(axes(fit, options, rep(FALSE, 3))[c("values", "heldAt")], list(values = c(2, 5, 10), heldAt = "center"))
  # the slice through a suggestion
  expect_equal(axes(fit, options, allowed, suggestion = c(3.5, 9, 1))[c("values", "heldAt")], list(values = c(3.5, 9, 1), heldAt = "suggestion"))
  options$plotVerticalInput <- "c"
  expect_equal(axes(fit, options, allowed)[["axes"]], c(3, 1))
  options$plotHorizontalInput <- ""
  options$plotVerticalInput   <- ""
  options$plotOtherInputsAt   <- "center"
  options$goal                <- "minimize"
  expect_equal(axes(fit, options, allowed)[c("axes", "held", "values")], list(axes = c(1, 2), held = 3, values = c(2, 5, 10)))
  # a selection that is not one of the inputs is an error, not silently replaced
  options$plotHorizontalInput <- "d"
  expect_error(axes(fit, options, allowed), "'d' is not one of the inputs")
})

test_that("Three inputs: the acquisition and constraint plots show the slice through the first suggestion", {
  set.seed(31)
  design <- 4 * jaspQualityControl:::.doeLhsRandom(20, 3)
  data   <- data.frame(a = design[, 1], b = design[, 2], c = design[, 3])
  data$y <- with(data, 8 - (a - 1.5)^2 - (b - 2)^2 - 0.5 * (c - 1)^2)
  options <- surrogateOptions("y", c("a", "b", "c"), lower = c("0", "0", "0"), upper = c("4", "4", "4"),
                              linearConstraints = "a + b + c <= 6", predictedMeanPlot = TRUE, acquisitionPlot = TRUE,
                              constrainedSpacePlot = TRUE)
  results <- surrogateRun(data, options)
  expect_identical(results[["status"]], "complete")
  for (plot in c("predictedMeanPlot", "acquisitionPlot", "constrainedSpacePlot"))
    expect_identical(results[["results"]][[plot]][["status"]], "complete", info = plot)
  suggestion <- suggestedInputs(results, 3)
  note <- results[["results"]][["sliceNote"]][["text"]]
  expect_match(note, sprintf("slice through the first suggested run \\(c = %s\\)", format(signif(suggestion[1, 3], 4))), fixed = FALSE)
  expect_match(note, "projected onto the slice")
  # the constraint boundary in the slice: a + b = 6 - c of the suggestion
  plotObject <- results[["state"]][["figures"]][[results[["results"]][["constrainedSpacePlot"]][["data"]]]][["obj"]]
  boundary   <- Filter(function(layer) inherits(layer$geom, "GeomAbline"), plotObject$layers)[[1]]$data
  expect_equal(boundary$intercept, 6 - suggestion[1, 3], tolerance = 1e-8)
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

test_that("Plots with constraints: one opaque raster, infeasible cells grey; one legend on the right of the infill path and constraint plots", {
  data <- data.frame(a = c(0.2, 1.1, 2.3, 3.4, 4.6, 5.5, 6.7, 7.4, 8.6, 9.5, 0.9, 5.1),
                     b = c(5.3, 9.1, 1.7, 7.6, 3.2, 0.4, 6.4, 2.6, 8.4, 4.4, 2.1, 6.9))
  data$y <- with(data, -(a - 4)^2 - (b - 5)^2)
  options <- surrogateOptions("y", c("a", "b"), linearConstraints = "a + b <= 12", acquisitionPlot = TRUE, infillPathPlot = TRUE,
                              constrainedSpacePlot = TRUE)
  results <- surrogateRun(data, options)
  plotObject <- function(name) results[["state"]][["figures"]][[results[["results"]][[name]][["data"]]]][["obj"]]
  # below the plot, the interactive plot draws the legend over the title of the horizontal axis
  for (name in c("infillPathPlot", "constrainedSpacePlot"))
    expect_identical(plotObject(name)$theme$legend.position, "right", info = name)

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
  # the interactive plot leaves out missing cells, so the region that violates the constraint is also a grey polygon on top
  layers <- plotObject("acquisitionPlot")$layers
  geoms  <- vapply(layers, function(layer) class(layer$geom)[1], character(1))
  expect_gt(which(geoms == "GeomPolygon"), which(geoms == "GeomRaster"))
  polygon <- layers[[which(geoms == "GeomPolygon")]]
  expect_identical(polygon$aes_params$fill, "grey75")
  # the search region is the range of the data (0.2 to 9.5 and 0.4 to 9.1); the raster reaches half a cell beyond it
  halfCell <- c(9.3, 8.7) / (options$plotGridPoints - 1) / 2
  corner   <- c(9.5, 9.1) + halfCell
  expect_true(all(polygon$data$x + polygon$data$y >= 12 - 1e-8))
  expect_true(any(abs(polygon$data$x - corner[1]) < 1e-8 & abs(polygon$data$y - corner[2]) < 1e-8))
  expect_equal(nrow(polygon$data), 3L) # the corner and the two points where the boundary leaves the plotted rectangle
})

test_that("Infeasible region: a constraint that is active at the held values gives no polygon", {
  polygons    <- jaspQualityControl:::.doeSurrogateInfeasiblePolygons
  constraints <- list(A = rbind(c(0, 0, 1), c(1, 1, 0)), b = c(2, 3), labels = c("x3 <= 2", "x1 + x2 <= 3"))
  axes        <- list(axes = 1:2, held = 3L, values = c(NA, NA, 2))
  # x3 is held on the boundary of the first constraint: only the second constraint cuts the slice
  result <- polygons(constraints, axes, xRange = c(0, 4), yRange = c(0, 4), tolerance = 1e-7)
  expect_identical(unique(result$violated), "x1 + x2 <= 3")
  expect_true(all(result$x + result$y >= 3 - 1e-12))
  # a violation below the tolerance counts as met, as for the cells of the surface
  axes$values[3] <- 2 + 1e-9
  expect_identical(unique(polygons(constraints, axes, c(0, 4), c(0, 4), tolerance = 1e-7)$violated), "x1 + x2 <= 3")
  # held beyond the boundary: the whole slice violates the first constraint
  axes$values[3] <- 2.5
  result <- polygons(constraints, axes, c(0, 4), c(0, 4), tolerance = 1e-7)
  first  <- result[result$violated == "x3 <= 2", ]
  expect_equal(range(first$x), c(0, 4))
  expect_equal(range(first$y), c(0, 4))
  expect_null(polygons(constraints, list(axes = 1:2, held = 3L, values = c(NA, NA, 1)), c(0, 1), c(0, 1), tolerance = 1e-7))
  # a constraint entered twice gives one polygon
  twice <- list(A = constraints$A[c(2, 2), ], b = constraints$b[c(2, 2)], labels = constraints$labels[c(2, 2)])
  once  <- list(A = constraints$A[2, , drop = FALSE], b = constraints$b[2], labels = constraints$labels[2])
  axes$values[3] <- 1
  expect_identical(polygons(twice, axes, c(0, 4), c(0, 4), tolerance = 1e-7), polygons(once, axes, c(0, 4), c(0, 4), tolerance = 1e-7))
})

test_that("Interactive plots: one legend entry per type of point, titled dashboard panels", {
  skip_if_not(exists("convertGgplotToPlotly", envir = asNamespace("jaspGraphs")), "jaspGraphs without interactive plots")
  data <- data.frame(a = c(0.2, 1.1, 2.3, 3.4, 4.6, 5.5, 6.7, 7.4, 8.6, 9.5, 0.9, 5.1),
                     b = c(5.3, 9.1, 1.7, 7.6, 3.2, 0.4, 6.4, 2.6, 8.4, 4.4, 2.1, 6.9))
  data$y <- with(data, -(a - 4)^2 - (b - 5)^2)
  options <- surrogateOptions("y", c("a", "b"), linearConstraints = "a + b <= 12", infillPathPlot = TRUE,
                              constrainedSpacePlot = TRUE, dashboardPlot = TRUE, numberOfInitialRuns = 8L)
  results <- surrogateRun(data, options)
  plotObject <- function(name) results[["state"]][["figures"]][[results[["results"]][[name]][["data"]]]][["obj"]]
  # with separate legends for fill and shape, the entries were labelled with both values, e.g. "(Run,1)"
  legendEntries <- function(name) {
    traces <- jaspGraphs::convertGgplotToPlotly(plotObject(name), returnJSON = FALSE)$x$data
    unlist(lapply(Filter(function(trace) isTRUE(trace$showlegend), traces), `[[`, "name"))
  }
  expect_identical(legendEntries("infillPathPlot"), c("Initial design", "Later run", "Suggested next run"))
  expect_identical(legendEntries("constrainedSpacePlot"), c("Feasible", "Violates constraints", "Suggested next run"))

  # the dashboard is not converted to an interactive plot, which would show one of the four panel titles and draw the
  # colour bars of both surfaces and the legends at the same place
  dashboard <- plotObject("dashboardPlot")
  expect_false(inherits(dashboard, "jaspMatrixPlot"))
  expect_identical(vapply(dashboard$subplots, function(panel) panel$labels$title, character(1)),
                   c("Predicted mean", "Acquisition function", "Infill path", "Convergence"))
})

#### Input checks ####

test_that("Invalid search bounds, constraints and too few runs give errors", {
  data <- data.frame(x1 = c(0.1, 0.5, 0.9, 0.3, 0.7, 0.2), x2 = c(0.2, 0.8, 0.4, 0.6, 0.1, 0.9))
  data$y <- data$x1 + data$x2^2

  results <- surrogateRun(data, surrogateOptions("y", c("x1", "x2"), lower = c("abc", "")))
  expect_match(errorMessage(results), "lower search bound of x1 \\('abc'\\) is not a finite number")
  # only decimal numbers: no hexadecimal numbers or infinity
  results <- surrogateRun(data, surrogateOptions("y", c("x1", "x2"), upper = c("0x10", "")))
  expect_match(errorMessage(results), "upper search bound of x1 \\('0x10'\\) is not a finite number")
  results <- surrogateRun(data, surrogateOptions("y", c("x1", "x2"), upper = c("", "Inf")))
  expect_match(errorMessage(results), "upper search bound of x2 \\('Inf'\\) is not a finite number")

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
