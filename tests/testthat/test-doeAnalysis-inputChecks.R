context("[Quality Control] DoE Analysis - input checks")

# What the analysis shows before it has enough input, and the errors for manual factor coding and for custom settings of
# the optimization plot that do not fit the data.

test_that("Without a response or factors, both designs show only the empty default plot", {
  for (options in list(doeOptions("factorial"), doeOptions("responseSurface", response = "Result"))) {
    set.seed(123)
    results <- doeRun("datasets/doeAnalysis/RSM3contCCD.csv", options, view = FALSE)
    expect_identical(setdiff(names(results[["results"]]), c(".meta", "name")), "defaultPlot")
    expect_identical(results[["results"]][["defaultPlot"]][["title"]], "Design of Experiments - Analysis")
  }
})

#### An injection moulding experiment with Material (Formula1, Formula2), injection pressure and temperature ####
mouldingData <- "datasets/doeAnalysis/doe_realDataExample1.csv"

mouldingOptions <- function() {
  options <- doeOptions("factorial", response = "Strength", discrete = "Material", continuous = c("InjPress", "InjTemp"))
  options$highestOrder <- FALSE
  options$modelTerms   <- list(list(components = "Material"), list(components = "InjTemp"), list(components = "InjPress"))
  options
}

manualCodingError <- function(materialLow, materialHigh) {
  options <- mouldingOptions()
  options$codeFactors            <- TRUE
  options$codeFactorsMethod      <- "manual"
  options$codeFactorsManualTable <- list(list(predictors = "Material", lowValue = materialLow, highValue = materialHigh),
                                         list(predictors = "InjPress", lowValue = "75", highValue = "150"),
                                         list(predictors = "InjTemp", lowValue = "85", highValue = "100"))
  set.seed(123)
  results <- doeRun(mouldingData, options, view = FALSE)
  results[["results"]][["errorPlot"]][["error"]][["errorMessage"]]
}

test_that("Manual coding accepts the levels of the data", {
  expect_null(manualCodingError("Formula1", "Formula2"))
})

# Exact matches, because errors of the model fit used to start with a space when no stepwise method was selected.
test_that("Manual coding with the same low and high level gives an error", {
  expect_identical(manualCodingError("Formula1", "Formula1"), "The specified low/high levels for Material are not distinct.")
})

test_that("Manual coding with a level that is not in the data gives an error", {
  expect_identical(manualCodingError("Formula9", "Formula2"),
                   "The specified low/high level(s) Formula9 for Material do not match the levels in the dataset.")
})

customOptimizationPlot <- function(injectionPressure, injectionTemperature, material) {
  options <- mouldingOptions()
  options$responsesResponseOptimizer <- list(list(variable = "Strength", responseOptimizerGoal = "maximize",
                                                  responseOptimizerImportance = 1, responseOptimizerLowerBound = 0,
                                                  responseOptimizerTarget = 0.5, responseOptimizerUpperBound = 1,
                                                  responseOptimizerWeight = 1))
  options$optimizationPlotCustomParameters      <- TRUE
  options$optimizationPlotCustomParameterValues <- list(list(variable = "InjPress", value = injectionPressure),
                                                        list(variable = "InjTemp",  value = injectionTemperature),
                                                        list(variable = "Material", value = material))
  set.seed(123)
  results <- doeRun(mouldingData, options, view = FALSE)
  results[["results"]][["plotRo"]][["collection"]]
}

test_that("Custom settings of the optimization plot that are left empty ask for values", {
  output <- customOptimizationPlot("", "", "")
  expect_named(output, "plotRo_table")
  expect_identical(output[["plotRo_table"]][["title"]], "Response Optimizer Settings")
  expect_contains(vapply(output[["plotRo_table"]][["footnotes"]], function(footnote) footnote[["text"]], character(1)),
                  "Enter values for all predictors to create an optimization Plot with manual input parameters.")
})

test_that("A custom setting of a discrete factor that is not one of its levels gives an error", {
  plot <- customOptimizationPlot("100", "90", "Formula9")[["plotRo_plot"]]
  expect_identical(plot[["status"]], "error")
  expect_identical(plot[["error"]][["errorMessage"]],
                   paste("Enter plausible values for all discrete predictors.",
                         "Value Formula9 is not a level of the discrete predictor Material.",
                         "Allowed values: Formula1, Formula2."))
})

test_that("A custom setting of a continuous factor that is not a number gives an error", {
  plot <- customOptimizationPlot("abc", "90", "Formula1")[["plotRo_plot"]]
  expect_identical(plot[["status"]], "error")
  expect_identical(plot[["error"]][["errorMessage"]],
                   "Enter plausible values for all continuous predictors. Only numeric values are allowed.")
})

#### Contour plots held at custom values or at the stationary point ####
heldContourPlots <- function(holdAt, values = NULL, terms = "fullQuadratic") {
  options <- doeOptions("responseSurface", response = "Result", continuous = c("A", "B", "C"))
  options$rsmPredefinedModel           <- TRUE
  options$rsmPredefinedTerms           <- terms
  options$contourSurfacePlot           <- TRUE
  options$contourSurfacePlotType       <- "contourPlot"
  options$contourSurfacePlotVariables  <- c("A", "B", "C")
  options$contourSurfacePlotHoldAt     <- holdAt
  options$contourSurfacePlotHoldValues <- lapply(c("A", "B", "C"), function(factor) list(variable = factor, value = if (is.null(values[[factor]])) "" else values[[factor]]))
  set.seed(123)
  results <- doeRun("datasets/doeAnalysis/RSM3contCCD.csv", options, view = FALSE)
  plots   <- results[["results"]][["Result"]][["collection"]][["Result_contourSurfacePlot"]][["collection"]]
  plots[grepl("Contour plot of", names(plots), fixed = TRUE)]
}

test_that("Custom values to hold the contour plots at that are not numbers give an error in the plots that need them", {
  plots <- heldContourPlots("custom", list(A = "0", B = "1,5", C = ""))
  expect_length(plots, 3)
  status <- function(pair) plots[[sprintf("Result_contourSurfacePlot_Contour plot of Result vs %s and %s", pair[1], pair[2])]]
  # each plot names only the factors it holds: A vs B holds C, A vs C holds B, and B vs C holds A, which is valid
  expect_identical(status(c("A", "B"))[["error"]][["errorMessage"]],
                   "Enter a number as the value at which to hold C (Hold other continuous factors at: Custom values).")
  expect_identical(status(c("A", "C"))[["error"]][["errorMessage"]],
                   "Enter a number as the value at which to hold B (Hold other continuous factors at: Custom values).")
  expect_identical(status(c("B", "C"))[["status"]], "complete")
})

test_that("Numeric custom values to hold the contour plots at are accepted", {
  for (plot in heldContourPlots("custom", list(A = "0", B = "-1.5", C = "1e-1")))
    expect_identical(plot[["status"]], "complete")
})

test_that("Contour plots cannot be held at the stationary point of a model without squared terms", {
  for (plot in heldContourPlots("optimum", terms = "linearAndInteractions")) {
    expect_identical(plot[["status"]], "error")
    expect_identical(plot[["error"]][["errorMessage"]],
                     "The factors cannot be held at the stationary point, because canonical analysis is not available: the model has no squared terms of continuous factors, so it does not describe a second-order surface.")
  }
})

#### Search region and confirmation runs of the response optimizer ####
mouldingOptimizer <- function(searchRegion = list(), confirmation = NULL) {
  options <- mouldingOptions()
  options$responsesResponseOptimizer <- list(list(variable = "Strength", responseOptimizerGoal = "maximize",
                                                  responseOptimizerImportance = 1, responseOptimizerLowerBound = 0,
                                                  responseOptimizerTarget = 0.5, responseOptimizerUpperBound = 1,
                                                  responseOptimizerWeight = 1))
  options$optimizationSearchRegion <- searchRegion
  if (!is.null(confirmation)) {
    options$confirmationRuns       <- TRUE
    options$confirmationRunsValues <- list(list(variable = "Strength", observedValues = confirmation))
  }
  set.seed(123)
  doeRun(mouldingData, options, view = FALSE)
}
searchRegionError <- function(...) {
  bounds <- list(...)
  region <- lapply(names(bounds), function(factor) list(variable = factor, lowerSearchBound = bounds[[factor]][1], upperSearchBound = bounds[[factor]][2]))
  results <- mouldingOptimizer(region)
  results[["results"]][["tableRoSettings"]][["error"]][["errorMessage"]]
}

test_that("Search bounds that are not numbers give an error on the optimizer output", {
  expect_identical(searchRegionError(InjPress = c("abc", ""), InjTemp = c("", "")),
                   "Search region of InjPress: the lower bound 'abc' is not a number.")
  expect_identical(searchRegionError(InjPress = c("", ""), InjTemp = c("90", "1,000.5")),
                   "Search region of InjTemp: the upper bound '1,000.5' is not a number.")
})

test_that("A search bound that looks like a number with thousands separators gives an error on the optimizer output", {
  expect_identical(searchRegionError(InjPress = c("", "1,000"), InjTemp = c("", "")),
                   paste("Search region of InjPress: the upper bound '1,000' is ambiguous, because its comma can be a decimal mark or a",
                         "thousands separator. Thousands separators are not allowed: enter the number without one (e.g., 1000), or with a",
                         "period as the decimal mark (e.g., 1.000)."))
})

test_that("A lower search bound above the upper bound gives an error on the optimizer output", {
  expect_identical(searchRegionError(InjPress = c("120", "100"), InjTemp = c("", "")),
                   "Search region of InjPress: the lower bound (120) is above the upper bound (100).")
  # an empty upper bound is the observed maximum (150)
  expect_identical(searchRegionError(InjPress = c("160", ""), InjTemp = c("", "")),
                   paste("Search region of InjPress: the lower bound (160) is above the upper bound (150).",
                         "An empty search bound is the observed minimum or maximum of the factor."))
})

test_that("Valid search bounds, with a decimal comma, give no error", {
  results <- mouldingOptimizer(list(list(variable = "InjPress", lowerSearchBound = "80,5", upperSearchBound = "120"),
                                    list(variable = "InjTemp", lowerSearchBound = "", upperSearchBound = "")))
  expect_null(results[["results"]][["tableRoSettings"]][["error"]])
  solution <- results[["results"]][["tableRoSolution"]][["data"]][[1]]
  expect_gte(solution[["InjPress"]], 80.5)
  expect_lte(solution[["InjPress"]], 120)
})

test_that("Observed values of confirmation runs that are not numbers give an error naming the response", {
  results <- mouldingOptimizer(confirmation = "30, 31x")
  table   <- results[["results"]][["tableRoConfirmation"]]
  expect_identical(table[["error"]][["errorMessage"]],
                   "Confirmation runs of Strength: enter numbers separated by commas, or by semicolons when a comma is the decimal mark (e.g., 1.5, 2 or 1,5; 2).")
  results <- mouldingOptimizer(confirmation = "30,5; 31")
  expect_null(results[["results"]][["tableRoConfirmation"]][["error"]])
  expect_equal(results[["results"]][["tableRoConfirmation"]][["data"]][[1]][["observedMean"]], 30.75)
})

test_that("An ambiguous comma in the observed values gives an error", {
  ambiguous <- paste("Confirmation runs of Strength: a comma is ambiguous here. Without a semicolon, commas or spaces separate the runs",
                     "and the decimal mark is a period (e.g., 449.5, 450.2), so a comma between two digits is not allowed. With a comma",
                     "as the decimal mark, separate the runs by semicolons (e.g., 449,5; 450,2, or 449,5; for a single run).",
                     "Thousands separators are not allowed.")
  for (confirmation in c("30,5", "30.5, 31,2", "1,000; 31")) {
    results <- mouldingOptimizer(confirmation = confirmation)
    expect_identical(results[["results"]][["tableRoConfirmation"]][["error"]][["errorMessage"]], ambiguous)
  }
  results <- mouldingOptimizer(confirmation = "30,5;")
  expect_null(results[["results"]][["tableRoConfirmation"]][["error"]])
  expect_equal(results[["results"]][["tableRoConfirmation"]][["data"]][[1]][["observedMean"]], 30.5)
  expect_identical(results[["results"]][["tableRoConfirmation"]][["data"]][[1]][["runs"]], 1L)
})
