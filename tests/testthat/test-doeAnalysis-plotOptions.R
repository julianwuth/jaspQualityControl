context("[Quality Control] DoE Analysis - plot options")

# Plot options that the other DoE tests leave at their defaults, namely the number of bins of the residual histogram,
# the rotation of the surface plot, individual desirabilities in the optimization plot, and a contour plot with only one
# variable selected.

# Plots with several panels are jaspGraphs matrix plots (R6 objects). Their [[ returns a panel, so the tests use $subplots.
plotObject <- function(results, plot) results[["state"]][["figures"]][[plot[["data"]]]][["obj"]]

#### Residual histogram with a manual number of bins ####
histogramResiduals <- stats::resid(stats::lm(Result ~ A + B + C + D + E,
                                             data = read.csv("datasets/doeAnalysis/2level5facFull.csv", fileEncoding = "UTF-8-BOM")))
histogramBins      <- function(plot) {
  withr::local_options(lifecycle_verbosity = "quiet") # jaspGraphs still uses the ..count.. notation that ggplot2 deprecated
  ggplot2::layer_data(plot, 1)[c("xmin", "xmax", "count")]
}
manualBins        <- histogramBins(jaspGraphs::jaspHistogram(histogramResiduals, "Residuals", binWidthType = "manual", numberOfBins = 5))

histogramOptions <- function() {
  options <- doeOptions("factorial", response = "Result", continuous = c("A", "B", "C", "D", "E"))
  options$highestOrder                <- FALSE
  options$modelTerms                  <- lapply(c("A", "B", "C", "D", "E"), function(factor) list(components = factor))
  options$histogramBinWidthType       <- "manual"
  options$histogramManualNumberOfBins <- 5
  options
}

test_that("The residual histogram uses the manual number of bins", {
  # the default bins differ, so this test notices when the option is ignored
  expect_false(isTRUE(all.equal(manualBins, histogramBins(jaspGraphs::jaspHistogram(histogramResiduals, "Residuals")))))
  options <- histogramOptions()
  options$plotHist <- TRUE
  set.seed(123)
  results <- doeRun("datasets/doeAnalysis/2level5facFull.csv", options, view = FALSE)
  plot    <- plotObject(results, results[["results"]][["Result"]][["collection"]][["Result_plotHist"]])
  expect_equal(histogramBins(plot), manualBins)
})

test_that("The histogram in the four-in-one residual plot uses the manual number of bins", {
  options <- histogramOptions()
  options$fourInOneResidualPlot <- TRUE
  set.seed(123)
  results    <- doeRun("datasets/doeAnalysis/2level5facFull.csv", options, view = FALSE)
  plot       <- plotObject(results, results[["results"]][["Result"]][["collection"]][["Result_fourInOneResidualPlot"]])
  histograms <- Filter(function(subplot) inherits(subplot[["layers"]][[1]][["geom"]], "GeomBar"), plot$subplots)
  expect_length(histograms, 1)
  expect_equal(histogramBins(histograms[[1]]), manualBins)
})

#### Surface plot rotation ####
surfaceOptions <- function() {
  options <- doeOptions("responseSurface", response = "Result", continuous = c("A", "B", "C"))
  options$rsmPredefinedModel            <- TRUE
  options$rsmPredefinedTerms            <- "fullQuadratic"
  options$contourSurfacePlot            <- TRUE
  options$contourSurfacePlotType        <- "surfacePlot"
  options$contourSurfacePlotVariables   <- c("A", "B")
  options$surfacePlotVerticalRotation   <- 45
  options$surfacePlotHorizontalRotation <- 120
  options
}
surfacePlot <- function(results) {
  plots <- results[["results"]][["Result"]][["collection"]][["Result_contourSurfacePlot"]][["collection"]]
  plots[["Result_contourSurfacePlot_Surface plot of Result vs A and B"]]
}

test_that("A rotated surface plot is drawn", {
  set.seed(123)
  results <- doeRun("datasets/doeAnalysis/RSM3contCCD.csv", surfaceOptions(), view = FALSE)
  expect_identical(surfacePlot(results)[["status"]], "complete")
})

test_that("The surface plot is drawn with the horizontal rotation as theta and the vertical rotation as phi", {
  angles <- list()
  testthat::local_mocked_bindings(persp.lm = function(x, form, ..., theta, phi) {
    angles[[length(angles) + 1]] <<- c(theta = theta, phi = phi)
    graphics::plot.new() # a plot that draws nothing cannot be stored
    invisible(NULL)
  }, .package = "rsm")
  set.seed(123)
  results <- doeRun("datasets/doeAnalysis/RSM3contCCD.csv", surfaceOptions(), view = FALSE)
  expect_identical(surfacePlot(results)[["status"]], "complete")
  expect_gt(length(angles), 0)
  for (drawn in angles)
    expect_equal(drawn, c(theta = 120, phi = 45))
})

#### Optimization plot with individual desirabilities ####
optimizerStrength <- read.csv("datasets/doeAnalysis/doe_realDataExample1.csv", fileEncoding = "UTF-8-BOM")[["Strength"]]

optimizerOptions <- function(predictionType) {
  options <- doeOptions("factorial", response = "Strength", discrete = "Material", continuous = c("InjPress", "InjTemp"))
  options$highestOrder <- FALSE
  options$modelTerms   <- list(list(components = "Material"), list(components = "InjTemp"), list(components = "InjPress"))
  options$responsesResponseOptimizer <- list(list(variable = "Strength", responseOptimizerGoal = "maximize",
                                                  responseOptimizerImportance = 1, responseOptimizerLowerBound = 0,
                                                  responseOptimizerTarget = 0.5, responseOptimizerUpperBound = 1,
                                                  responseOptimizerWeight = 1))
  options$optimizationPlotPredictionType <- predictionType
  options
}
optimizationPlot <- function(predictionType) {
  set.seed(123)
  results <- doeRun("datasets/doeAnalysis/doe_realDataExample1.csv", optimizerOptions(predictionType), view = FALSE)
  plotObject(results, results[["results"]][["plotRo"]][["collection"]][["plotRo_plot"]])
}
panelY <- function(plot, panel) ggplot2::layer_data(plot$subplots[[panel]], 1)[["y"]]

test_that("The optimization plot can show the individual desirability of each response", {
  responsePlot     <- optimizationPlot("response")
  desirabilityPlot <- optimizationPlot("individualDesirability")
  # The panels run down the columns, one column per factor: the composite desirability on top, Strength below it. To
  # maximize Strength with weight 1, its desirability rises linearly from 0 at the lowest observed Strength to 1 at the
  # highest.
  lowest  <- min(optimizerStrength)
  highest <- max(optimizerStrength)
  for (panel in c(2, 4, 6)) {
    expect_equal(panelY(desirabilityPlot, panel), pmax(0, pmin(1, (panelY(responsePlot, panel) - lowest) / (highest - lowest))),
                 label = paste("panel", panel))
    # with one response, its individual desirability is the composite desirability
    expect_equal(panelY(desirabilityPlot, panel), panelY(desirabilityPlot, panel - 1), label = paste("panel", panel))
    expect_match(ggplot2::get_labs(desirabilityPlot$subplots[[panel]])[["y"]], "^Ind\\. desirability \\(")
  }
})

#### Contour plot with one variable ####
test_that("A contour plot with only one variable selected shows an empty plot without an error", {
  options <- surfaceOptions()
  options$contourSurfacePlotType      <- "contourPlot"
  options$contourSurfacePlotVariables <- "A"
  set.seed(123)
  results <- doeRun("datasets/doeAnalysis/RSM3contCCD.csv", options, view = FALSE)
  plots   <- results[["results"]][["Result"]][["collection"]][["Result_contourSurfacePlot"]][["collection"]]
  expect_named(plots, "Result_contourSurfacePlot_plot")
  expect_identical(plots[[1]][["title"]], "Contour plot")
  expect_identical(plots[[1]][["status"]], "complete")
})

#### Contour plot slice: held values, design points and stationary point ####
boxBehnken <- data.frame(x1 = c(-1, 1, -1, 1, -1, 1, -1, 1, 0, 0, 0, 0, 0),
                         x2 = c(-1, -1, 1, 1, 0, 0, 0, 0, -1, 1, -1, 1, 0),
                         x3 = c(0, 0, 0, 0, -1, -1, 1, 1, -1, -1, 1, 1, 0),
                         y  = c(72, 78, 69, 85, 65, 81, 62, 88, 70, 76, 74, 79, 75))

sliceOptions <- function(variables = c("x1", "x2"), response = "y", factors = c("x1", "x2", "x3")) {
  options <- doeOptions("responseSurface", response = response, continuous = factors)
  options$rsmPredefinedModel                 <- TRUE
  options$rsmPredefinedTerms                 <- "fullQuadratic"
  options$contourSurfacePlot                 <- TRUE
  options$contourSurfacePlotType             <- "contourPlot"
  options$contourSurfacePlotVariables        <- variables
  options$contourSurfacePlotShowDesignPoints <- TRUE
  options$contourSurfacePlotShowOptimum      <- FALSE
  options$contourSurfacePlotHoldAt           <- "mean"
  options$contourSurfacePlotHoldValues       <- lapply(factors, function(factor) list(variable = factor, value = ""))
  options
}
contourOutput <- function(results, dep = "y") results[["results"]][[dep]][["collection"]][[paste0(dep, "_contourSurfacePlot")]][["collection"]]
contourPlot   <- function(results, pair, dep = "y")
  plotObject(results, contourOutput(results, dep)[[sprintf("%s_contourSurfacePlot_Contour plot of %s vs %s and %s", dep, dep, pair[1], pair[2])]])
sliceNote     <- function(results, dep = "y") trimws(gsub("</?p>", "", contourOutput(results, dep)[[paste0(dep, "_contourSurfacePlot_sliceNote")]][["text"]]))
pointLayers   <- function(plot) Filter(function(layer) inherits(layer[["geom"]], "GeomPoint"), plot[["layers"]])
pointData     <- function(plot, shape) {
  layers <- Filter(function(layer) identical(layer[["aes_params"]][["shape"]], shape), pointLayers(plot))
  if (length(layers) == 0) return(NULL)
  data <- layers[[1]][["data"]]
  unname(as.matrix(data[order(data$x, data$y), c("x", "y")]))
}
runsAt <- function(data, x, y) {
  runs <- unique(data.frame(x = data[[x]], y = data[[y]]))
  unname(as.matrix(runs[order(runs$x, runs$y), ]))
}

test_that("Contour plots show the design points that lie in the plotted slice", {
  set.seed(123)
  results <- doeRun(boxBehnken, sliceOptions(c("x1", "x2", "x3")), view = FALSE)
  # x3 is held at its mean 0, x2 at 0 and x1 at 0: each plot shows the runs where the third factor is 0
  for (pair in list(c("x1", "x2"), c("x1", "x3"), c("x2", "x3"))) {
    held <- setdiff(c("x1", "x2", "x3"), pair)
    expect_equal(pointData(contourPlot(results, pair), 21), runsAt(boxBehnken[boxBehnken[[held]] == 0, ], pair[1], pair[2]))
  }
  expect_identical(sliceNote(results),
                   paste("Continuous predictors that are not on the axes of a plot are held at their mean: x1 = 0, x2 = 0, x3 = 0.",
                         "The points are the runs whose held factors are at the held values (within 0.1% of their observed range)."))
  jaspTools::expect_equal_plots(contourPlot(results, c("x1", "x2")), "contour-plot-design-points-in-slice")
})

test_that("Contour plots without design points have no point layers", {
  options <- sliceOptions()
  options$contourSurfacePlotShowDesignPoints <- FALSE
  set.seed(123)
  results <- doeRun(boxBehnken, options, view = FALSE)
  expect_length(pointLayers(contourPlot(results, c("x1", "x2"))), 0)
  expect_identical(sliceNote(results), "Continuous predictors that are not on the axes of a plot are held at their mean: x3 = 0.")
})

test_that("Contour plots held at custom values show that slice and its design points", {
  options <- sliceOptions()
  options$contourSurfacePlotHoldAt     <- "custom"
  options$contourSurfacePlotHoldValues <- list(list(variable = "x1", value = ""), list(variable = "x2", value = ""),
                                               list(variable = "x3", value = " 1 "))
  set.seed(123)
  results  <- doeRun(boxBehnken, options, view = FALSE)
  plot     <- contourPlot(results, c("x1", "x2"))
  fit      <- stats::lm(y ~ (x1 + x2 + x3)^2 + I(x1^2) + I(x2^2) + I(x3^2), data = boxBehnken)
  expected <- stats::predict(fit, newdata = data.frame(x1 = plot$data$x, x2 = plot$data$y, x3 = 1))
  expect_equal(plot$data$z, unname(expected))
  expect_equal(pointData(plot, 21), runsAt(boxBehnken[boxBehnken$x3 == 1, ], "x1", "x2"))
  expect_match(jaspBase::decodeColNames(ggplot2::get_labs(plot)[["x"]]), "Slice at x3 = 1", fixed = TRUE)
  expect_identical(sliceNote(results),
                   paste("Continuous factors that are not on the axes of a plot are held at the entered values: x3 = 1.",
                         "The points are the runs whose held factors are at the held values (within 0.1% of their observed range)."))
})

test_that("Contour plots say which plots have no run in their slice", {
  # x1 vs x2 holds x3 at 0.5, where no run lies; the other plots hold a factor at 0, where runs lie
  options <- sliceOptions(c("x1", "x2", "x3"))
  options$contourSurfacePlotHoldAt     <- "custom"
  options$contourSurfacePlotHoldValues <- list(list(variable = "x1", value = "0"), list(variable = "x2", value = "0"),
                                               list(variable = "x3", value = "0.5"))
  set.seed(123)
  results <- doeRun(boxBehnken, options, view = FALSE)
  expect_null(pointData(contourPlot(results, c("x1", "x2")), 21))
  expect_equal(pointData(contourPlot(results, c("x1", "x3")), 21), runsAt(boxBehnken[boxBehnken$x2 == 0, ], "x1", "x3"))
  expect_identical(sliceNote(results),
                   paste("Continuous factors that are not on the axes of a plot are held at the entered values: x1 = 0, x2 = 0, x3 = 0.5.",
                         "The points are the runs whose held factors are at the held values (within 0.1% of their observed range).",
                         "No run lies in the plotted slice of these plots, so they show no points: x1 and x2."))
})

test_that("Contour plots held outside the range of the runs say that they extrapolate", {
  options <- sliceOptions()
  options$contourSurfacePlotHoldAt     <- "custom"
  options$contourSurfacePlotHoldValues <- list(list(variable = "x1", value = ""), list(variable = "x2", value = ""),
                                               list(variable = "x3", value = "5"))
  set.seed(123)
  results <- doeRun(boxBehnken, options, view = FALSE)
  expect_null(pointData(contourPlot(results, c("x1", "x2")), 21))
  expect_identical(sliceNote(results),
                   paste("Continuous factors that are not on the axes of a plot are held at the entered values: x3 = 5.",
                         "These held values lie outside the range of the runs, so the plots extrapolate there: x3 = 5.",
                         "No run lies in the plotted slice, so no points are shown."))
})

test_that("Contour plots of a two-level design held at the mean show that no run lies in the slice", {
  cube   <- expand.grid(x1 = c(-1, 1), x2 = c(-1, 1), x3 = c(-1, 1))
  cube$y <- with(cube, 40 + 3 * x1 - 2 * x2 + 1.5 * x3 + 2.5 * x1 * x3) + c(0.4, -0.3, 0.2, -0.5, 0.1, 0.6, -0.2, -0.3)
  options <- sliceOptions()
  options$rsmPredefinedTerms <- "linearAndInteractions"
  set.seed(123)
  results <- doeRun(cube, options, view = FALSE)
  expect_null(pointData(contourPlot(results, c("x1", "x2")), 21))
  expect_identical(sliceNote(results),
                   paste("Continuous predictors that are not on the axes of a plot are held at their mean: x3 = 0.",
                         "No run lies in the plotted slice, so no points are shown."))
})

# a surface with its maximum inside the region, with the factors in physical units (coded = (value - center) / half range)
centredData <- local({
  set.seed(7)
  coded <- expand.grid(x1 = -1:1, x2 = -1:1, x3 = -1:1)
  coded <- rbind(coded, coded[coded$x1 == 0 & coded$x2 == 0 & coded$x3 == 0, ])
  y     <- with(coded, 80 - 10 * (x1 - 0.2)^2 - 8 * (x2 + 0.3)^2 - 6 * (x3 - 0.4)^2 + 2 * x1 * x2) + stats::rnorm(nrow(coded), sd = 0.5)
  data.frame(Temp = 150 + 25 * coded$x1, Pressure = 20 + 5 * coded$x2, Speed = 1 + 0.5 * coded$x3, y = y)
})
centredFactors <- c("Temp", "Pressure", "Speed")

test_that("Contour plots held at the stationary point show that slice and mark the stationary point", {
  options <- sliceOptions(c("Temp", "Pressure"), factors = centredFactors)
  options$contourSurfacePlotHoldAt      <- "optimum"
  options$contourSurfacePlotShowOptimum <- TRUE
  set.seed(123)
  results <- doeRun(centredData, options, view = FALSE)
  plot    <- contourPlot(results, c("Temp", "Pressure"))

  # stationary point by rsm in coded units, then in physical units
  coded  <- data.frame(x1 = (centredData$Temp - 150) / 25, x2 = (centredData$Pressure - 20) / 5, x3 = (centredData$Speed - 1) / 0.5,
                       y = centredData$y)
  x0     <- rsm::canonical(rsm::rsm(y ~ SO(x1, x2, x3), data = coded), threshold = 0)[["xs"]]
  x0     <- c(Temp = 150 + 25 * x0[["x1"]], Pressure = 20 + 5 * x0[["x2"]], Speed = 1 + 0.5 * x0[["x3"]])
  fit    <- stats::lm(y ~ (Temp + Pressure + Speed)^2 + I(Temp^2) + I(Pressure^2) + I(Speed^2), data = centredData)
  expect_equal(plot$data$z, unname(stats::predict(fit, newdata = data.frame(Temp = plot$data$x, Pressure = plot$data$y, Speed = x0[["Speed"]]))))
  expect_equal(drop(pointData(plot, 23)), unname(x0[c("Temp", "Pressure")]), tolerance = 1e-8)
  expect_null(pointData(plot, 21)) # no run has Speed at the stationary point
  expect_identical(sliceNote(results),
                   paste0("Continuous factors that are not on the axes of a plot are held at the stationary point of the fitted surface: Speed = ",
                          .doeFormatOptimizerValue(x0[["Speed"]]), ". ",
                          "No run lies in the plotted slice, so no points are shown. ",
                          "The diamond marks the stationary point of the fitted surface where it lies within the plotted range. ",
                          "It lies on the plotted slice only when the other continuous factors are held at the stationary point."))
  jaspTools::expect_equal_plots(plot, "contour-plot-held-at-stationary-point")
})

test_that("Without a stationary point, the contour plot says why it is not marked", {
  options <- sliceOptions(c("x1", "x2"))
  options$rsmPredefinedTerms            <- "linearAndInteractions"
  options$contourSurfacePlotShowOptimum <- TRUE
  set.seed(123)
  results <- doeRun(boxBehnken, options, view = FALSE)
  expect_null(pointData(contourPlot(results, c("x1", "x2")), 23))
  expect_match(sliceNote(results),
               "The stationary point is not marked, because canonical analysis is not available: the model has no squared terms of continuous factors, so it does not describe a second-order surface.",
               fixed = TRUE)
})

test_that("A surface plot held at custom values passes them to rsm", {
  held <- list()
  testthat::local_mocked_bindings(persp.lm = function(x, form, at, ...) {
    held[[length(held) + 1]] <<- at
    graphics::plot.new()
    invisible(NULL)
  }, .package = "rsm")
  options <- sliceOptions()
  options$contourSurfacePlotType       <- "surfacePlot"
  options$contourSurfacePlotHoldAt     <- "custom"
  options$contourSurfacePlotHoldValues <- list(list(variable = "x1", value = "abc"), list(variable = "x2", value = ""),
                                               list(variable = "x3", value = "-0.5"))
  set.seed(123)
  results <- doeRun(boxBehnken, options, view = FALSE)
  plot    <- contourOutput(results)[["y_contourSurfacePlot_Surface plot of y vs x1 and x2"]]
  expect_identical(plot[["status"]], "complete") # x1 and x2 are on the axes, so their values are not needed
  expect_gt(length(held), 0)
  for (at in held)
    expect_equal(stats::setNames(at, jaspBase::decodeColNames(names(at))), list(x3 = -0.5))
})

#### Bar chart of effects ####
# 2^(3-1) design (x3 = x1 * x2), saturated main effects model: coefficients 28.75, 5.25, -2.75 and -1.25, so the
# effects (2 x coefficient) are 10.5, -5.5 and -2.5.
halfFraction <- data.frame(x1 = c(-1, 1, -1, 1), x2 = c(-1, 1, 1, -1), x3 = c(1, 1, -1, -1), y = c(25, 30, 22, 38))

test_that("2^(3-1) design: the bar chart shows the signed effects, largest on top", {
  options <- doeOptions("factorial", response = "y", continuous = c("x1", "x2", "x3"))
  options$highestOrder   <- TRUE
  options$order          <- 1
  options$tableAlias     <- FALSE
  options$effectsBarPlot <- TRUE
  set.seed(123)
  results      <- doeRun(halfFraction, options, view = FALSE)
  coefficients <- results[["results"]][["y"]][["collection"]][["y_tableCoefficients"]][["data"]]
  expect_equal(vapply(coefficients, function(row) row[["coef"]], numeric(1)), c(28.75, 5.25, -2.75, -1.25))
  expect_equal(unname(stats::coef(stats::lm(y ~ x1 + x2 + x3, halfFraction))), c(28.75, 5.25, -2.75, -1.25))

  plotElement <- results[["results"]][["y"]][["collection"]][["y_effectsBarPlot"]]
  expect_identical(plotElement[["status"]], "complete")
  plot <- plotObject(results, plotElement)
  bars <- ggplot2::layer_data(plot, 1)
  # coord_flip: bar position on x (1 = bottom), effect on y
  expect_equal(bars[order(bars$x), "y"], c(-2.5, -5.5, 10.5))
  expect_identical(ggplot2::layer_scales(plot)$x$labels, c("x3", "x2", "x1"))
  jaspTools::expect_equal_plots(plot, "half-fraction-effects-bar-chart")
})

test_that("The bar chart of effects gives an error for a model without effects", {
  # a discrete factor with three levels has no effect (no -1/+1 setting)
  data    <- data.frame(M = rep(c("a", "b", "c"), each = 3), Y = c(10, 11, 12, 14, 15, 13, 9, 8, 10))
  options <- doeOptions("factorial", response = "Y", discrete = "M")
  options$highestOrder   <- TRUE
  options$order          <- 1
  options$effectsBarPlot <- TRUE
  results     <- doeRun(data, options, view = FALSE)
  plotElement <- results[["results"]][["Y"]][["collection"]][["Y_effectsBarPlot"]]
  expect_identical(plotElement[["status"]], "error")
  expect_match(plotElement[["error"]][["errorMessage"]], "There are no effects to plot", fixed = TRUE)
})

#### Main effects and interaction plots ####
screeningData <- data.frame(
  x1 = c(-1, 1, -1, 1, 1, 1, 1, -1, 1, 1, -1, -1, -1, -1, 1, -1),
  x2 = c(1, 1, 1, -1, -1, -1, -1, -1, 1, 1, 1, -1, 1, -1, 1, -1),
  x3 = c(1, 1, -1, 1, -1, -1, 1, 1, -1, -1, 1, -1, -1, 1, 1, -1),
  x4 = c(1, 1, -1, 1, 1, -1, -1, -1, -1, 1, -1, -1, 1, 1, -1, 1),
  x5 = c(-1, 1, 1, -1, 1, 1, -1, 1, -1, -1, -1, -1, 1, 1, 1, -1),
  x6 = c(-1, 1, 1, -1, -1, 1, 1, -1, -1, 1, 1, -1, -1, 1, -1, 1),
  y  = c(268.6630, 353.6722, 301.0794, 401.2023, 430.3320, 428.3325, 405.3607, 321.4936, 374.1001, 382.1041,
         268.5816, 346.7965, 299.3461, 316.9220, 347.8133, 348.1249)
)
screeningOptions <- function() {
  options <- doeOptions("factorial", response = "y", continuous = paste0("x", 1:6))
  options$highestOrder    <- TRUE
  options$order           <- 1
  options$mainEffectsPlot <- TRUE
  options$interactionPlot <- TRUE
  options
}
set.seed(123)
screeningResults <- doeRun(screeningData, screeningOptions(), view = FALSE)

test_that("2^(6-2) screening design: the main effects plot shows the mean response per factor level", {
  plotElement <- screeningResults[["results"]][["y"]][["collection"]][["y_mainEffectsPlot"]]
  expect_identical(plotElement[["status"]], "complete")
  plot   <- plotObject(screeningResults, plotElement)
  points <- plot$data
  for (factor in paste0("x", 1:6)) {
    shown <- points[points$factor == factor, ]
    expect_equal(shown$mean, unname(as.vector(tapply(screeningData$y, screeningData[[factor]], mean))), label = factor)
  }
  # the difference of the two means of a factor is its effect (2 x coefficient) in this orthogonal design
  x1 <- points[points$factor == "x1", "mean"]
  expect_equal(diff(x1), 2 * 40.7443813, tolerance = 1e-8)
  expect_equal(unique(ggplot2::layer_data(plot, 1)$yintercept), mean(screeningData$y))
  jaspTools::expect_equal_plots(plot, "screening-main-effects")
})

test_that("2^(6-2) screening design: one interaction plot per pair of factors with the cell means", {
  container <- screeningResults[["results"]][["y"]][["collection"]][["y_interactionPlot"]][["collection"]]
  expect_length(container, choose(6, 2))
  plotElement <- container[["y_interactionPlot_x1_x2"]]
  expect_identical(plotElement[["title"]], "x1 \u273B x2")
  plot  <- plotObject(screeningResults, plotElement)
  cells <- stats::aggregate(y ~ x1 + x2, screeningData, mean)
  shown <- plot$data
  expect_equal(shown$mean, cells$y[order(cells$x1, cells$x2)])
  expect_identical(as.character(shown$x), c("-1", "-1", "1", "1"))
  expect_identical(as.character(shown$by), c("-1", "1", "-1", "1"))
  jaspTools::expect_equal_plots(plot, "screening-interaction-x1-x2")
})

test_that("Interaction plots need two factors", {
  options <- doeSet(screeningOptions(), continuous = "x1")
  results <- doeRun(screeningData, options, view = FALSE)
  plots   <- results[["results"]][["y"]][["collection"]][["y_interactionPlot"]][["collection"]]
  expect_length(plots, 1)
  expect_identical(plots[[1]][["status"]], "error")
  expect_match(plots[[1]][["error"]][["errorMessage"]], "need at least two factors", fixed = TRUE)
})

test_that("Means plots keep close continuous levels apart", {
  # 101325 and 101330 agree in 4 significant digits; they must stay two levels with their own means
  data    <- expand.grid(P = c(101325, 101330), Temp = c(20, 30), rep = 1:2)
  data$Y  <- c(10, 14, 11, 16, 10.4, 13.6, 11.2, 15.8)
  options <- doeOptions("factorial", response = "Y", continuous = c("P", "Temp"))
  options$highestOrder    <- TRUE
  options$order           <- 2
  options$mainEffectsPlot <- TRUE
  options$interactionPlot <- TRUE
  results <- doeRun(data[c("P", "Temp", "Y")], options, view = FALSE)

  mainEffects <- plotObject(results, results[["results"]][["Y"]][["collection"]][["Y_mainEffectsPlot"]])$data
  shownP      <- mainEffects[mainEffects$factor == "P", ]
  expect_identical(sub("^[0-9]+\r", "", as.character(shownP$key)), c("101325", "101330"))
  expect_equal(shownP$mean, unname(as.vector(tapply(data$Y, data$P, mean))))

  interaction <- plotObject(results, results[["results"]][["Y"]][["collection"]][["Y_interactionPlot"]][["collection"]][["Y_interactionPlot_P_Temp"]])$data
  expect_identical(levels(interaction$x), c("101325", "101330"))
  cells <- stats::aggregate(Y ~ P + Temp, data, mean)
  expect_equal(interaction$mean, cells$Y[order(cells$P, cells$Temp)])

  means <- jaspQualityControl:::.doeLevelMeans(c(1, 2, 3, 4), c(1.00001, 1.00002, 1.00001, 1.00002))
  expect_identical(as.character(means$x), c("1.00001", "1.00002"))
  expect_equal(means$mean, c(2, 3))
})

test_that("The main effects plot rotates the level labels only when they would overlap", {
  # three-factor central composite design (axial distance 1.682) with natural units
  coded <- rbind(as.matrix(expand.grid(A = c(-1, 1), B = c(-1, 1), C = c(-1, 1))),
                 rbind(diag(3), -diag(3)) * 1.682, matrix(0, 4, 3))
  data  <- data.frame(Temp = 60 + 10 * coded[, 1], Time = 30 + 5 * coded[, 2], Conc = 1 + 0.2 * coded[, 3])
  set.seed(7)
  data$Y <- 75 - 0.02 * (data$Temp - 60)^2 + 0.3 * data$Time + stats::rnorm(nrow(data))
  options <- doeOptions("responseSurface", response = "Y", continuous = c("Temp", "Time", "Conc"))
  options$rsmPredefinedModel <- TRUE
  options$rsmPredefinedTerms <- "fullQuadratic"
  options$mainEffectsPlot    <- TRUE
  results <- doeRun(data, options, view = FALSE)
  plot    <- plotObject(results, results[["results"]][["Y"]][["collection"]][["Y_mainEffectsPlot"]])
  expect_identical(levels(droplevels(plot$data$key[plot$data$factor == "Temp"])), paste0("1\r", c(43.18, 50, 60, 70, 76.82)))
  expect_identical(plot$theme$axis.text.x$angle, 45)

  # the two levels of each factor of the screening design fit on one row
  screening <- plotObject(screeningResults, screeningResults[["results"]][["y"]][["collection"]][["y_mainEffectsPlot"]])
  expect_null(screening$theme$axis.text.x$angle)
})

#### Interaction plots with more than six factors ####
# full 2^7 factorial: with more than six factors only the pairs whose interaction is in the model are drawn
sevenFactors <- expand.grid(rep(list(c(-1, 1)), 7))
names(sevenFactors) <- paste0("x", 1:7)
set.seed(4)
sevenFactors$y <- 50 + 3 * sevenFactors$x1 + 2 * sevenFactors$x1 * sevenFactors$x2 + stats::rnorm(nrow(sevenFactors))
sevenFactorOptions <- function(interactions) {
  options <- doeOptions("factorial", response = "y", continuous = paste0("x", 1:7))
  options$highestOrder    <- FALSE
  options$modelTerms      <- c(lapply(paste0("x", 1:7), function(factor) list(components = factor)),
                               lapply(interactions, function(pair) list(components = pair)))
  options$interactionPlot <- TRUE
  options
}

test_that("Seven factors: interaction plots only for the two-factor interactions in the model", {
  results   <- doeRun(sevenFactors, sevenFactorOptions(list(c("x1", "x2"), c("x3", "x5"))), view = FALSE)
  container <- results[["results"]][["y"]][["collection"]][["y_interactionPlot"]][["collection"]]
  plots     <- Filter(function(element) !is.null(element[["title"]]) && grepl("\u273B", element[["title"]], fixed = TRUE), container)
  expect_setequal(names(plots), c("y_interactionPlot_x1_x2", "y_interactionPlot_x3_x5"))
  expect_match(container[["y_interactionPlot_note"]][["text"]], "only the pairs of factors whose two-factor interaction is in the model", fixed = TRUE)
  expect_identical(container[["y_interactionPlot_x1_x2"]][["status"]], "complete")
})

test_that("Seven factors without interactions in the model: a message instead of interaction plots", {
  results   <- doeRun(sevenFactors, sevenFactorOptions(list()), view = FALSE)
  container <- results[["results"]][["y"]][["collection"]][["y_interactionPlot"]][["collection"]]
  expect_length(container, 1)
  expect_identical(container[[1]][["status"]], "error")
  expect_match(container[[1]][["error"]][["errorMessage"]], "the model has no two-factor interactions", fixed = TRUE)
})
