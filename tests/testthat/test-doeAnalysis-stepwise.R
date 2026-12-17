context("[Quality Control] DoE Analysis - stepwise selection")

# Backward and stepwise (both directions) selection by AIC, per design. The reference is stats::step() with the same
# start, scope and direction. The analysis selects in coded units; the factors of both designs below lie symmetrically
# around 0, so coding only rescales their columns. That leaves the AIC of every candidate model unchanged, and step()
# on the data as they are takes the same path.

stepwiseRows <- function(results, dep) results[["results"]][[dep]][["collection"]][[paste0(dep, "_stepwiseTable")]][["data"]]
stepwiseAic  <- function(results, dep) vapply(stepwiseRows(results, dep), function(row) row[["AIC"]], numeric(1))
finalTerms   <- function(results, dep) {
  formula <- tail(stepwiseRows(results, dep), 1)[[1]][["formula"]]
  if (formula == "") character(0) else strsplit(formula, " + ", fixed = TRUE)[[1]]
}
stepTerms    <- function(fit) gsub("I\\((.*)\\^2\\)", "\\1^2", attr(stats::terms(fit), "term.labels")) # I(A^2) is shown as A^2
modelRsq     <- function(results, dep) results[["results"]][[dep]][["collection"]][[paste0(dep, "_tableSummary")]][["data"]][[1]][["rsq"]]

stepReference <- function(scope, data, method) {
  start <- if (method == "backward") scope else stats::update(scope, . ~ 1)
  # do.call() puts the data itself into the model call, which step() evaluates again for every candidate model
  stats::step(do.call(stats::lm, list(formula = start, data = data)), scope = scope, direction = method, trace = 0)
}

expectSameSelection <- function(results, reference) {
  expect_equal(stepwiseAic(results, "Result"), reference[["anova"]][["AIC"]])
  expect_setequal(finalTerms(results, "Result"), stepTerms(reference))
  expect_equal(modelRsq(results, "Result"), summary(reference)[["r.squared"]])
}

#### Two-level factorial design, main effects and two-factor interactions ####
factors        <- c("A", "B", "C", "D", "E")
factorialData  <- read.csv("datasets/doeAnalysis/2level5facFull.csv", fileEncoding = "UTF-8-BOM")
factorialScope <- Result ~ (A + B + C + D + E)^2

factorialStepwiseOptions <- function(method) {
  options <- doeOptions("factorial", response = "Result", continuous = factors, stepwiseMethod = method)
  options$highestOrder <- FALSE
  options$modelTerms   <- c(lapply(factors, function(factor) list(components = factor)),
                            lapply(utils::combn(factors, 2, simplify = FALSE), function(pair) list(components = pair)))
  options
}

for (method in c("backward", "both")) {
  test_that(sprintf("Factorial design, %s selection follows stats::step()", method), {
    set.seed(123)
    results <- doeRun("datasets/doeAnalysis/2level5facFull.csv", factorialStepwiseOptions(method), view = FALSE)
    expectSameSelection(results, stepReference(factorialScope, factorialData, method))
  })
}

#### Central composite design, full quadratic model ####
rsmData  <- read.csv("datasets/doeAnalysis/RSM3contCCD.csv", fileEncoding = "UTF-8-BOM")
rsmScope <- Result ~ A + B + C + I(A^2) + I(B^2) + I(C^2) + A:B + A:C + B:C

rsmStepwiseOptions <- function(method) {
  options <- doeOptions("responseSurface", response = "Result", continuous = c("A", "B", "C"), stepwiseMethod = method)
  options$rsmPredefinedModel <- TRUE
  options$rsmPredefinedTerms <- "fullQuadratic"
  options
}

for (method in c("backward", "both")) {
  test_that(sprintf("Response surface design, %s selection follows stats::step()", method), {
    set.seed(123)
    results <- doeRun("datasets/doeAnalysis/RSM3contCCD.csv", rsmStepwiseOptions(method), view = FALSE)
    expectSameSelection(results, stepReference(rsmScope, rsmData, method))
  })
}

test_that("A contour plot of a factor that the selection removed gives an error", {
  # backward selection keeps B and B^2 (see above), so the plot of A and B cannot be drawn
  options <- rsmStepwiseOptions("backward")
  options$contourSurfacePlot          <- TRUE
  options$contourSurfacePlotType      <- "contourPlot"
  options$contourSurfacePlotVariables <- c("A", "B")
  set.seed(123)
  results <- doeRun("datasets/doeAnalysis/RSM3contCCD.csv", options, view = FALSE)
  plots   <- results[["results"]][["Result"]][["collection"]][["Result_contourSurfacePlot"]][["collection"]]
  expect_named(plots, "Result_contourSurfacePlot_Contour plot of Result vs A and B")
  expect_identical(plots[[1]][["status"]], "error")
  expect_match(plots[[1]][["error"]][["errorMessage"]],
               "not included in the final model: A. They might have been removed during model selection.", fixed = TRUE)
})

test_that("A stepwise selection that fails gives an error that names the stepwise method", {
  # the full 2^2 model has as many terms as runs, so its AIC is -Inf and backward selection cannot start
  options <- doeOptions("factorial", response = "Result", continuous = c("A", "B"), stepwiseMethod = "backward")
  options$highestOrder <- FALSE
  options$modelTerms   <- list(list(components = "A"), list(components = "B"), list(components = c("A", "B")))
  set.seed(123)
  results   <- doeRun("datasets/doeAnalysis/2level2facFull.csv", options, view = FALSE)
  errorPlot <- results[["results"]][["errorPlot"]]
  expect_identical(errorPlot[["title"]], "Error")
  expect_identical(errorPlot[["status"]], "error")
  # the rest of the message is the error of stats::step(), which R may translate
  expect_match(errorPlot[["error"]][["errorMessage"]],
               "^Stepwise method failed\\. Please consider a different method or starting model\\. .+")
})

#### Backward elimination by p-value ####
# Each step removes the term with the largest p-value of its partial F-test, as long as that p-value is at least the
# alpha to remove, among the terms whose removal keeps the model hierarchical.

pValueSteps   <- function(results, dep) stepwiseRows(results, dep)[-1] # the first row is the full model
removedTerms  <- function(results, dep) vapply(pValueSteps(results, dep), function(row) row[["removed"]], character(1))
removedPs     <- function(results, dep) vapply(pValueSteps(results, dep), function(row) row[["p"]], numeric(1))
stepwiseNotes <- function(results, dep)
  vapply(results[["results"]][[dep]][["collection"]][[paste0(dep, "_stepwiseTable")]][["footnotes"]], `[[`, character(1), "text")

# drop1(test = "F") loop for models without interactions or squared terms (there every term can be removed)
manualPValueElimination <- function(formula, data, alpha) {
  fit     <- do.call(stats::lm, list(formula = formula, data = data))
  removed <- character(0)
  p       <- numeric(0)
  repeat {
    tests <- stats::drop1(fit, test = "F")[-1, , drop = FALSE]
    if (nrow(tests) == 0 || max(tests[["Pr(>F)"]]) < alpha)
      break
    worst   <- which.max(tests[["Pr(>F)"]])
    removed <- c(removed, rownames(tests)[worst])
    p       <- c(p, tests[["Pr(>F)"]][worst])
    fit     <- do.call(stats::lm, list(formula = stats::update(stats::formula(fit), paste(". ~ . -", rownames(tests)[worst])), data = data))
  }
  list(fit = fit, removed = removed, p = p)
}

screening <- data.frame(
  x1 = c(-1, 1, -1, 1, 1, 1, 1, -1, 1, 1, -1, -1, -1, -1, 1, -1),
  x2 = c(1, 1, 1, -1, -1, -1, -1, -1, 1, 1, 1, -1, 1, -1, 1, -1),
  x3 = c(1, 1, -1, 1, -1, -1, 1, 1, -1, -1, 1, -1, -1, 1, 1, -1),
  x4 = c(1, 1, -1, 1, 1, -1, -1, -1, -1, 1, -1, -1, 1, 1, -1, 1),
  x5 = c(-1, 1, 1, -1, 1, 1, -1, 1, -1, -1, -1, -1, 1, 1, 1, -1),
  x6 = c(-1, 1, 1, -1, -1, 1, 1, -1, -1, 1, 1, -1, -1, 1, -1, 1),
  y  = c(268.6630, 353.6722, 301.0794, 401.2023, 430.3320, 428.3325, 405.3607, 321.4936, 374.1001, 382.1041,
         268.5816, 346.7965, 299.3461, 316.9220, 347.8133, 348.1249)
)

test_that("2^(6-2) screening design: backward elimination by p-value drops x5, x4 and x6", {
  options <- doeOptions("factorial", response = "y", continuous = paste0("x", 1:6), stepwiseMethod = "backwardPValue")
  options$highestOrder          <- TRUE
  options$order                 <- 1
  options$stepwiseAlphaToRemove <- 0.1
  results   <- doeRun(screening, options, view = FALSE)
  reference <- manualPValueElimination(y ~ x1 + x2 + x3 + x4 + x5 + x6, screening, alpha = 0.1)

  expect_identical(removedTerms(results, "y"), c("x5", "x4", "x6"))
  expect_identical(removedTerms(results, "y"), reference[["removed"]])
  expect_equal(removedPs(results, "y"), reference[["p"]])
  expect_equal(removedPs(results, "y")[1], 0.743, tolerance = 1e-3) # equals the t-test of x5 in the full model
  expect_setequal(finalTerms(results, "y"), c("x1", "x2", "x3"))
  expect_equal(stepwiseAic(results, "y"), vapply(list(
    y ~ x1 + x2 + x3 + x4 + x5 + x6, y ~ x1 + x2 + x3 + x4 + x6, y ~ x1 + x2 + x3 + x6, y ~ x1 + x2 + x3),
    function(f) stats::extractAIC(stats::lm(f, screening))[2], numeric(1)))
  expect_equal(modelRsq(results, "y"), summary(reference[["fit"]])[["r.squared"]])
  expect_match(stepwiseNotes(results, "y")[1], "as long as that p-value is at least 0.1", fixed = TRUE)

  coefficients <- results[["results"]][["y"]][["collection"]][["y_tableCoefficients"]][["data"]]
  expect_equal(vapply(coefficients, function(row) row[["coef"]], numeric(1)),
               unname(stats::coef(reference[["fit"]])))
})

test_that("Backward elimination by p-value keeps main effects of retained interactions", {
  set.seed(1)
  data   <- expand.grid(A = c(-1, 1), B = c(-1, 1), C = c(-1, 1), rep = 1:2)
  data$Y <- 10 + 2 * data$B + 4 * data$A * data$B + stats::rnorm(nrow(data), sd = 0.3)
  options <- doeOptions("factorial", response = "Y", continuous = c("A", "B", "C"), stepwiseMethod = "backwardPValue")
  options$highestOrder <- TRUE
  options$order        <- 2
  results <- doeRun(data[c("A", "B", "C", "Y")], options, view = FALSE)
  # A has no main effect, but stays with A:B; C can only leave after its interactions
  expect_setequal(finalTerms(results, "Y"), c("A", "B", "A:B"))
  expect_setequal(removedTerms(results, "Y"), c("A:C", "B:C", "C"))
  expect_identical(tail(removedTerms(results, "Y"), 1), "C")
  expect_true(all(removedPs(results, "Y") >= 0.1))
  fullFit <- stats::lm(Y ~ A + B + C + A:B + A:C + B:C, data)
  expect_equal(removedPs(results, "Y")[1], max(stats::drop1(fullFit, test = "F")[c("A:B", "A:C", "B:C"), "Pr(>F)"]))
})

test_that("Backward elimination by p-value keeps the linear term of a retained squared term", {
  set.seed(2)
  data   <- expand.grid(A = c(-1, 0, 1), B = c(-1, 0, 1), rep = 1:2)
  data$Y <- 10 + 3 * data$A^2 + 2 * data$B + stats::rnorm(nrow(data), sd = 0.3)
  options <- doeOptions("responseSurface", response = "Y", continuous = c("A", "B"), stepwiseMethod = "backwardPValue")
  options$rsmPredefinedModel <- TRUE
  options$rsmPredefinedTerms <- "fullQuadratic"
  results <- doeRun(data[c("A", "B", "Y")], options, view = FALSE)
  expect_setequal(finalTerms(results, "Y"), c("A", "B", "A^2"))
  expect_setequal(removedTerms(results, "Y"), c("A:B", "B^2"))
})

test_that("Backward elimination by p-value removes fully aliased terms before the selection", {
  # replicated 2^(3-1) design with C = AB: each two-factor interaction is aliased with a main effect
  set.seed(2)
  data   <- expand.grid(A = c(-1, 1), B = c(-1, 1), rep = 1:3)
  data$C <- data$A * data$B
  data$Y <- 10 + 2 * data$A + 0.1 * data$B + 0.05 * data$C + stats::rnorm(nrow(data), sd = 0.5)
  data   <- data[c("A", "B", "C", "Y")]
  options <- doeOptions("factorial", response = "Y", continuous = c("A", "B", "C"), stepwiseMethod = "backwardPValue")
  options$highestOrder          <- TRUE
  options$order                 <- 2
  options$stepwiseAlphaToRemove <- 0.1
  results <- doeRun(data, options, view = FALSE)
  options$order <- 1
  resultsMainEffects <- doeRun(data, options, view = FALSE)
  reference <- manualPValueElimination(Y ~ A + B + C, data, alpha = 0.1)

  # the aliased interactions neither block the removal of their main effects nor come back
  expect_identical(removedTerms(results, "Y"), c("C", "B"))
  expect_identical(removedTerms(results, "Y"), reference[["removed"]])
  expect_equal(removedPs(results, "Y"), reference[["p"]])
  expect_identical(finalTerms(results, "Y"), "A")
  expect_identical(stepwiseRows(results, "Y")[[1]][["formula"]], "A + B + C")
  expect_identical(stepwiseRows(results, "Y"), stepwiseRows(resultsMainEffects, "Y"))
  expect_true(any(grepl("removed before the selection because all their columns are aliased", stepwiseNotes(results, "Y"), fixed = TRUE)))
  expect_true(any(grepl("The following terms were removed by the selection: C, B.", stepwiseNotes(results, "Y"), fixed = TRUE)))
  # and the model summary still names them as removed aliased terms
  summaryNotes <- vapply(results[["results"]][["Y"]][["collection"]][["Y_tableSummary"]][["footnotes"]], `[[`, character(1), "text")
  expect_true(any(grepl("The following aliased terms were removed", summaryNotes, fixed = TRUE)))
})

test_that("Backward elimination by p-value keeps the blocks", {
  set.seed(3)
  data       <- expand.grid(A = c(-1, 1), B = c(-1, 1), Block = c("b1", "b2"), rep = 1:2)
  data$Y     <- 10 + 3 * data$A + stats::rnorm(nrow(data), sd = 0.3)
  data$Block <- as.character(data$Block)
  options <- doeOptions("factorial", response = "Y", continuous = c("A", "B"), blocks = "Block", stepwiseMethod = "backwardPValue")
  options$highestOrder <- TRUE
  options$order        <- 2
  results <- doeRun(data[c("A", "B", "Block", "Y")], options, view = FALSE)
  expect_false("Block1" %in% removedTerms(results, "Y"))
  expect_true("Block1" %in% finalTerms(results, "Y"))
  expect_true("A" %in% finalTerms(results, "Y"))
})

test_that("Backward elimination by p-value of a saturated model gives an error", {
  options <- doeOptions("factorial", response = "Result", continuous = c("A", "B"), stepwiseMethod = "backwardPValue")
  options$highestOrder <- FALSE
  options$modelTerms   <- list(list(components = "A"), list(components = "B"), list(components = c("A", "B")))
  results   <- doeRun("datasets/doeAnalysis/2level2facFull.csv", options, view = FALSE)
  errorPlot <- results[["results"]][["errorPlot"]]
  expect_identical(errorPlot[["status"]], "error")
  expect_match(errorPlot[["error"]][["errorMessage"]], "the full model has none (it is saturated)", fixed = TRUE)
})
