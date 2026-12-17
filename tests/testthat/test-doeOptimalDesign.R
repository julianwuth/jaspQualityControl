context("[Quality Control] DoE Optimal Design")

# Helpers ####

.optimalTable <- function(values) {
  list(levels = as.list(paste("Row", seq_along(values) - 1L)), values = as.list(values))
}

.optimalContinuous <- function(names, low = rep(-1, length(names)), high = rep(1, length(names)), levels = rep(3, length(names))) {
  columns <- list(names, low, high, levels)
  lapply(seq_along(columns), function(i) c(.optimalTable(columns[[i]]), name = paste("data", i)))
}

.optimalCategorical <- function(names, levels) {
  if (length(names) == 0)
    return(list(list(levels = list(), name = "data 1", values = list()),
                list(levels = list(), name = "data 2", values = list()),
                list(levels = list(), name = "data 3", values = list())))
  nLevels <- max(lengths(levels))
  columns <- c(list(names), lapply(seq_len(nLevels), function(j) vapply(levels, function(l) if (j <= length(l)) l[j] else "", character(1))))
  lapply(seq_along(columns), function(i) c(.optimalTable(columns[[i]]), name = paste("data", i)))
}

.optimalOptions <- function(continuous = c("A", "B", "C"), low = rep(-1, length(continuous)), high = rep(1, length(continuous)),
                            levels = rep(3, length(continuous)), categorical = character(0), categoricalLevels = list(),
                            criterion = "dOptimal", model = "quadratic", runs = 15, repeats = 10, allowRepeatedRuns = FALSE,
                            constraints = "", seed = 1) {
  options <- jaspTools::analysisOptions("doeOptimalDesign")
  options$numberOfContinuous   <- length(continuous)
  options$continuousVariables  <- .optimalContinuous(continuous, low, high, levels)
  options$numberOfCategorical  <- length(categorical)
  options$categoricalNoLevels  <- max(2, lengths(categoricalLevels))
  options$categoricalVariables <- .optimalCategorical(categorical, categoricalLevels)
  options$optimalityCriterion  <- criterion
  options$modelOrder           <- model
  options$numberOfRuns         <- runs
  options$optimizationRepeats  <- repeats
  options$allowRepeatedRuns    <- allowRepeatedRuns
  options$candidateConstraints <- constraints
  options$setSeed              <- TRUE
  options$seed                 <- seed
  options$randomSeed           <- 1
  options$displayDesign        <- TRUE
  options$codedOutput          <- TRUE
  options$runOrder             <- "runOrderStandard"
  options$exportDesignFile     <- ""
  options$actualExporter       <- FALSE
  options
}

.optimalRun <- function(options) {
  jaspTools::runAnalysis("doeOptimalDesign", "debug.csv", options, view = FALSE)
}

.optimalDesign <- function(results) {
  rows <- results[["results"]][["doeOptimalDesignTable"]][["data"]]
  do.call(rbind, lapply(rows, function(row) as.data.frame(row[setdiff(names(row), ".isNewGroup")], stringsAsFactors = FALSE)))
}

.optimalSummary <- function(results) {
  results[["results"]][["doeOptimalDesignSummaryTable"]][["data"]][[1]]
}

.optimalError <- function(results) {
  results[["results"]][["doeOptimalDesignSummaryTable"]][["error"]][["errorMessage"]]
}

# Options ####

test_that("The form provides every option of the analysis", {
  options <- jaspTools::analysisOptions("doeOptimalDesign")
  expected <- c("numberOfContinuous", "continuousVariables", "numberOfCategorical", "categoricalNoLevels", "categoricalVariables",
                "optimalityCriterion", "modelOrder", "numberOfRuns", "allowRepeatedRuns", "optimizationRepeats",
                "candidateConstraints", "setSeed", "seed", "randomSeed", "displayDesign", "codedOutput", "runOrder",
                "exportDesignFile", "actualExporter")
  expect_true(all(expected %in% names(options)), info = paste(setdiff(expected, names(options)), collapse = ", "))
  expect_identical(options$optimalityCriterion, "dOptimal")
  expect_identical(options$modelOrder, "quadratic")
  expect_equal(options$numberOfRuns, 15)
  expect_equal(options$optimizationRepeats, 10)
  expect_true(options$allowRepeatedRuns)
  expect_identical(options$candidateConstraints, "")
})

# Structural properties ####

test_that("Three two-level factors, linear model, 4 runs: D-optimal design is an orthogonal half fraction", {
  options <- .optimalOptions(levels = c(2, 2, 2), model = "linear", runs = 4, allowRepeatedRuns = TRUE)
  results <- .optimalRun(options)
  design  <- .optimalDesign(results)
  x <- cbind(1, as.matrix(design[c("x1", "x2", "x3")]))
  expect_equal(unname(crossprod(x)), diag(4, 4))
  expect_equal(abs(design$x1 * design$x2 * design$x3), rep(1, 4)) # all four runs satisfy C = AB or all satisfy C = -AB
  expect_length(unique(design$x1 * design$x2 * design$x3), 1)
  summary <- .optimalSummary(results)
  expect_equal(summary$dEfficiency, 100)
  expect_equal(summary$aEfficiency, 100)
  expect_equal(summary$gEfficiency, 100)
  expect_equal(summary$parameters, 4)
  expect_equal(summary$candidatesAll, 8)
})

test_that("Linear model in two factors, 8 runs with repeated runs: two replicates of the 2^2 corners", {
  options <- .optimalOptions(continuous = c("A", "B"), model = "linear", runs = 8, allowRepeatedRuns = TRUE)
  design  <- .optimalDesign(.optimalRun(options))
  x <- cbind(1, as.matrix(design[c("x1", "x2")]))
  expect_equal(unname(crossprod(x)), diag(8, 3))
  expect_equal(as.vector(table(paste(design$x1, design$x2))), rep(2, 4))

  # without repeated runs, every candidate point is used at most once
  options$allowRepeatedRuns <- FALSE
  results <- .optimalRun(options)
  design  <- .optimalDesign(results)
  expect_equal(nrow(unique(design[c("x1", "x2")])), 8)
  expect_equal(.optimalSummary(results)$distinctRuns, 8)
})

test_that("Quadratic model with continuous and discrete factors: runs from the candidate set, full-rank model matrix", {
  options <- .optimalOptions(continuous = c("Temperature", "Time"), categorical = "Catalyst", categoricalLevels = list(c("P", "Q", "R")),
                             model = "quadratic", runs = 18)
  results <- .optimalRun(options)
  expect_identical(results$status, "complete")
  design <- .optimalDesign(results)
  expect_equal(nrow(design), 18)
  expect_true(all(design$x1 %in% c(-1, 0, 1)))
  expect_true(all(design$x2 %in% c(-1, 0, 1)))
  expect_true(all(design$x_cat1 %in% c("P", "Q", "R")))
  expect_equal(nrow(unique(design[c("x1", "x2", "x_cat1")])), 18)
  data <- data.frame(t = design$x1, h = design$x2, c = factor(design$x_cat1))
  x <- stats::model.matrix(~ (t + h + c)^2 + I(t^2) + I(h^2), data)
  expect_equal(ncol(x), 12) # intercept, 2 + 2 main-effect columns, 1 + 2 + 2 interaction columns, 2 squared terms
  expect_equal(qr(x)$rank, 12)
  summary <- .optimalSummary(results)
  expect_equal(summary$parameters, 12)
  expect_equal(summary$candidatesAll, 27)
  expect_equal(summary$contFactors, 2)
  expect_equal(summary$catFactors, 1)
})

test_that("Squared terms only for continuous factors with at least 3 candidate levels", {
  options <- .optimalOptions(levels = c(3, 3, 2), model = "quadratic", runs = 12)
  results <- .optimalRun(options)
  expect_equal(.optimalSummary(results)$parameters, 9) # intercept, 3 main effects, 3 interactions, 2 squared terms
  footnotes <- vapply(results[["results"]][["doeOptimalDesignSummaryTable"]][["footnotes"]], `[[`, character(1), "text")
  expect_true(any(grepl("No squared term for C", footnotes)))
})

test_that("Uncoded output shows the factor levels in the units of the factor table", {
  options <- .optimalOptions(continuous = c("A", "B"), low = c(100, 0), high = c(200, 1), levels = c(5, 2), model = "linear", runs = 6)
  options$codedOutput <- FALSE
  design <- .optimalDesign(.optimalRun(options))
  expect_true(all(design$x1 %in% c(100, 125, 150, 175, 200)))
  expect_true(all(design$x2 %in% c(0, 1)))
})

# Equality with a direct call of the exchange algorithm ####

for (criterion in c("dOptimal", "aOptimal", "iOptimal")) {
  test_that(sprintf("%s design equals a direct optFederov() call with the same seed", criterion), {
    seed    <- 4321
    options <- .optimalOptions(criterion = criterion, model = "quadratic", runs = 14, repeats = 5, seed = seed)
    results <- .optimalRun(options)
    design  <- .optimalDesign(results)

    candidates <- AlgDesign::gen.factorial(3, 3, varNames = c("A", "B", "C"))
    set.seed(seed)
    direct <- AlgDesign::optFederov(~ A + B + C + I(A^2) + I(B^2) + I(C^2) + A:B + A:C + B:C, data = candidates, nTrials = 14,
                                    criterion = switch(criterion, dOptimal = "D", aOptimal = "A", iOptimal = "I"), nRepeats = 5,
                                    evaluateI = TRUE)
    expected <- candidates[sort(direct$rows), ]
    expect_equal(design$x1, expected$A)
    expect_equal(design$x2, expected$B)
    expect_equal(design$x3, expected$C)

    summary <- .optimalSummary(results)
    expect_equal(summary$dEfficiency, 100 * direct$D, tolerance = 1e-6)
    expect_equal(summary$aEfficiency, 100 / direct$A, tolerance = 1e-6)
    expect_equal(summary$averageVariance, direct$I, tolerance = 1e-6)
    expect_equal(summary$gEfficiency, 100 * direct$Ge, tolerance = 1e-3) # optFederov rounds Ge to 3 decimals
  })
}

test_that("Saturated designs and repeated runs with a small candidate set give a design that estimates the model", {
  # 10 candidate points for 10 parameters, or as many runs as parameters: the random starts of optFederov are often
  # singular, and its A and I exchange cannot remove a run from a saturated design
  quadraticRank <- function(design) {
    x <- stats::model.matrix(~ x1 + x2 + x3 + I(x1^2) + I(x2^2) + I(x3^2) + x1:x2 + x1:x3 + x2:x3, design)
    qr(x)$rank
  }
  for (criterion in c("dOptimal", "aOptimal", "iOptimal")) {
    for (seed in 1:3) {
      info <- paste(criterion, "seed", seed)
      options <- .optimalOptions(criterion = criterion, runs = 12, allowRepeatedRuns = TRUE, constraints = "A + B + C >= 1", seed = seed)
      results <- .optimalRun(options)
      expect_null(.optimalError(results), info = info)
      design <- .optimalDesign(results)
      expect_equal(nrow(design), 12, info = info)
      expect_true(all(design$x1 + design$x2 + design$x3 >= 1), info = info)
      expect_equal(quadraticRank(design), 10, info = info)

      options <- .optimalOptions(criterion = criterion, runs = 10, allowRepeatedRuns = FALSE, seed = seed)
      results <- .optimalRun(options)
      expect_null(.optimalError(results), info = info)
      design <- .optimalDesign(results)
      expect_equal(nrow(unique(design[c("x1", "x2", "x3")])), 10, info = info)
      expect_equal(quadraticRank(design), 10, info = info)
    }
  }
})

test_that("The in-house exchange finds orthogonal designs for the linear model", {
  exchange   <- jaspQualityControl:::.doeOptimalFedorovExchange
  candidates <- as.matrix(expand.grid(A = c(-1, 1), B = c(-1, 1), C = c(-1, 1)))
  x <- cbind(1, candidates)
  for (criterion in c("D", "A", "I")) {
    set.seed(1)
    rows <- exchange(x, nRuns = 4, criterion = criterion, repeats = 10, allowRepeats = TRUE)
    expect_equal(unname(crossprod(x[rows, ])), diag(4, 4), info = criterion)
  }
  # three factors, linear model, 8 distinct runs from the 3 x 3 x 3 grid: the 2^3 corners
  candidates <- as.matrix(expand.grid(A = c(-1, 0, 1), B = c(-1, 0, 1), C = c(-1, 0, 1)))
  x <- cbind(1, candidates)
  for (criterion in c("D", "A", "I")) {
    set.seed(3)
    rows <- exchange(x, nRuns = 8, criterion = criterion, repeats = 3, allowRepeats = FALSE)
    expect_equal(unname(crossprod(x[rows, ])), diag(8, 4), info = criterion)
  }
  # two factors, linear model, 8 runs from the 3 x 3 grid: the corners twice
  candidates <- as.matrix(expand.grid(A = c(-1, 0, 1), B = c(-1, 0, 1)))
  x <- cbind(1, candidates)
  for (criterion in c("D", "A", "I")) {
    set.seed(2)
    rows <- exchange(x, nRuns = 8, criterion = criterion, repeats = 3, allowRepeats = TRUE)
    expect_equal(unname(crossprod(x[rows, ])), diag(8, 3), info = criterion)
  }
})

# Constraints ####

test_that("A linear constraint removes the infeasible candidate points", {
  options <- .optimalOptions(continuous = c("x1", "x2"), low = c(0, 0), high = c(10, 10), model = "quadratic", runs = 8,
                             constraints = "x1 + x2 <= 15")
  options$codedOutput <- FALSE
  results <- .optimalRun(options)
  design  <- .optimalDesign(results)
  expect_true(all(design$x1 + design$x2 <= 15))
  summary <- .optimalSummary(results)
  expect_equal(summary$candidatesAll, 9)
  expect_equal(summary$candidatesFeasible, 8) # only the corner (10, 10) is removed

  options$candidateConstraints <- "x1 + x2 < 15; 2*x1 - x2 >= -5"
  options$modelOrder           <- "linear"
  options$numberOfRuns         <- 5
  results <- .optimalRun(options)
  design  <- .optimalDesign(results)
  expect_true(all(design$x1 + design$x2 < 15 & 2 * design$x1 - design$x2 >= -5))
  expect_equal(.optimalSummary(results)$candidatesFeasible, 5) # also removes (10, 5), (5, 10) and (0, 10)
})

test_that("Constraints are read as linear combinations without evaluating the text", {
  parse <- jaspQualityControl:::.doeOptimalParseConstraints
  constraints <- parse("2*Temp - 0.5 Time + 3 >= Pressure + 1e1; -Temp+Time<4", c("Temp", "Time", "Pressure"), character(0))
  expect_length(constraints, 2)
  expect_equal(unname(constraints[[1]]$coefficients), c(2, -0.5, -1))
  expect_equal(constraints[[1]]$constant, -7)
  expect_identical(constraints[[1]]$operator, ">=")
  expect_equal(unname(constraints[[2]]$coefficients), c(-1, 1, 0))
  expect_equal(constraints[[2]]$constant, -4)
  expect_identical(constraints[[2]]$operator, "<")

  # names that contain other names or spaces
  constraints <- parse("x10 + 2x1 <= 3; Feed rate >= 1", c("x1", "x10", "Feed rate"), character(0))
  expect_equal(unname(constraints[[1]]$coefficients), c(2, 1, 0))
  expect_equal(unname(constraints[[2]]$coefficients), c(0, 0, 1))
  expect_length(parse(" ; ", "A", character(0)), 0)

  # a number followed by a factor name that starts with e or E is a product, not an exponent
  constraints <- parse("2E+1 <= A; 2E1 + A <= 3; 1e1 + A >= 0", c("A", "E", "E1"), character(0))
  expect_equal(unname(constraints[[1]]$coefficients), c(-1, 2, 0))
  expect_equal(constraints[[1]]$constant, 1)
  expect_equal(unname(constraints[[2]]$coefficients), c(1, 0, 2))
  expect_equal(constraints[[3]]$constant, 10)
})

# Errors ####

test_that("Invalid input gives a clear error on the summary table", {
  expectError <- function(options, pattern) {
    results <- .optimalRun(options)
    expect_identical(results$status, "complete")
    expect_match(.optimalError(results), pattern, fixed = TRUE)
    expect_null(results[["results"]][["doeOptimalDesignTable"]])
  }

  expectError(.optimalOptions(constraints = "A + <= 1"), "The constraint 'A + <= 1' could not be read")
  expectError(.optimalOptions(constraints = "A + B"), "must contain exactly one comparison")
  expectError(.optimalOptions(constraints = "A + B = 1"), "must contain exactly one comparison")
  expectError(.optimalOptions(constraints = "A + Z <= 1"), "contains 'Z', which is not a factor name or a number")
  expectError(.optimalOptions(constraints = "A * B <= 1"), "multiplies two factors")
  expectError(.optimalOptions(constraints = "1 <= 2"), "contains no continuous factor")
  expectError(.optimalOptions(constraints = "A > 5"), "The constraints exclude all candidate points.")
  expectError(.optimalOptions(categorical = "D", categoricalLevels = list(c("a", "b")), constraints = "A + D <= 1"),
              "uses the discrete factor 'D'")
  expectError(.optimalOptions(continuous = character(0), categorical = c("D", "E"), categoricalLevels = list(c("a", "b"), c("a", "b")),
                              model = "linear", runs = 4, constraints = "D <= 1"),
              "Constraints can only use continuous factors, but the design has none.")
  expectError(.optimalOptions(model = "quadratic", runs = 9), "The model has 10 parameters, so the design needs at least 10 runs.")
  expectError(.optimalOptions(levels = c(2, 2, 2), model = "linear", runs = 9, allowRepeatedRuns = FALSE),
              "Without repeated runs, the design can have at most 8 runs")
  expectError(.optimalOptions(continuous = c("A", "A")), "Factor names must be unique")
  expectError(.optimalOptions(low = c(1, -1, -1)), "The low level of factor 'A' must be a number below its high level.")
  expectError(.optimalOptions(levels = c(1, 3, 3)), "The number of candidate levels of factor 'A' must be a whole number of at least 2.")
  expectError(.optimalOptions(continuous = c("A", "B"), model = "quadratic", runs = 6, constraints = "A + B >= 2"),
              "cannot estimate all 6 parameters")
  expectError(.optimalOptions(continuous = LETTERS[1:9], levels = rep(3, 9), model = "linear"), "candidate points; at most 10,000 are possible")
  expectError(.optimalOptions(continuous = LETTERS[1:8], levels = rep(3, 8), model = "quadratic", runs = 45, repeats = 50),
              "This search would take too long: 6561 candidate points, 45 runs, 45 model parameters and 50 random starts.")
})

# Seed ####

test_that("The same seed reproduces the design, different seeds can give a different run order", {
  options <- .optimalOptions(runs = 15, seed = 11)
  options$runOrder <- "runOrderRandom"
  design1 <- .optimalDesign(.optimalRun(options))
  design2 <- .optimalDesign(.optimalRun(options))
  expect_identical(design1, design2)
  options$seed <- 12
  design3 <- .optimalDesign(.optimalRun(options))
  expect_false(identical(design1$std.order, design3$std.order))
})

# Export ####

test_that("The exported worksheet uses the entered factor names", {
  options <- .optimalOptions(continuous = c("Temperature", "Time"), categorical = "Catalyst", categoricalLevels = list(c("P", "Q")),
                             model = "interactions", runs = 8)
  options$exportDesignFile <- tempfile(fileext = ".csv")
  options$actualExporter   <- TRUE
  on.exit(unlink(options$exportDesignFile))
  results  <- .optimalRun(options)
  exported <- utils::read.csv(options$exportDesignFile, check.names = FALSE)
  expect_identical(names(exported), c("RunOrder", "StandardOrder", "Temperature", "Time", "Catalyst", "Response"))
  design <- .optimalDesign(results)
  expect_equal(exported$Temperature, design$x1)
  expect_identical(exported$Catalyst, design$x_cat1)
  expect_true(all(is.na(exported$Response)))
})

test_that("An export that cannot be written does not stop the analysis", {
  options <- .optimalOptions(continuous = c("Temperature", "Time"), model = "interactions", runs = 8)
  # a directory cannot be written as a file: the analysis completes and the summary says that nothing was written
  options$exportDesignFile <- tempdir()
  options$actualExporter   <- TRUE
  results <- .optimalRun(options)
  expect_identical(results[["status"]], "complete")
  footnotes <- vapply(results[["results"]][["doeOptimalDesignSummaryTable"]][["footnotes"]], `[[`, character(1), "text")
  expect_true(any(grepl("could not be written", footnotes)))
  expect_false(any(grepl("is exported as", footnotes)))
})

# Snapshots ####

test_that("Design summary and design tables match", {
  options <- .optimalOptions(continuous = c("A", "B"), categorical = "C", categoricalLevels = list(c("low", "high")),
                             model = "quadratic", criterion = "iOptimal", runs = 12, allowRepeatedRuns = TRUE, seed = 2024,
                             constraints = "A + B <= 1.5")
  results <- .optimalRun(options)
  jaspTools::expect_snapshot_table(results[["results"]][["doeOptimalDesignSummaryTable"]], "optimal-design-summary")
  jaspTools::expect_snapshot_table(results[["results"]][["doeOptimalDesignTable"]], "optimal-design")
})
