context("[Quality Control] DoE Analysis - response optimizer: search region, individual desirabilities, heatmap, confirmation runs")

# The response optimizer can search a restricted region of the continuous factors (factors with equal bounds are held fixed),
# shows the individual desirability of each response next to the composite desirability, draws a heatmap of the composite
# desirability over two factors, and compares confirmation runs with the prediction interval for their mean. The references
# are lm() fits, the desirability functions of the desirability package, grid searches and interval formulas computed here.

# The optimizer result kept in the state; its settings have the encoded column names, in the order of the predictors
optimizerOutcome <- function(results, predictors = ccdFactors) {
  outcome <- Filter(function(state) is.list(state) && "searchRegion" %in% names(state), results[["state"]][["other"]])
  expect_length(outcome, 1L)
  outcome <- outcome[[1L]]
  names(outcome[["parameters"]]) <- predictors
  outcome
}
solutionTable   <- function(results) results[["results"]][["tableRoSolution"]]
tableNotes      <- function(table) vapply(table[["footnotes"]], function(note) note[["text"]], character(1))
tableRows       <- function(table) do.call(rbind, lapply(table[["data"]], as.data.frame))
heatmapPlot     <- function(results) {
  plot <- results[["results"]][["plotRoHeatmap"]][["collection"]][["plotRoHeatmap_plot"]]
  results[["state"]][["figures"]][[plot[["data"]]]][["obj"]]
}
heatmapError    <- function(results) results[["results"]][["plotRoHeatmap"]][["collection"]][["plotRoHeatmap_plot"]][["error"]][["errorMessage"]]
optimizerError  <- function(results) results[["results"]][["tableRoSettings"]][["error"]][["errorMessage"]]

responseSettings <- function(variable, goal, lower, target, upper, weight = 1, importance = 1) {
  list(responseOptimizerGoal = goal, responseOptimizerImportance = importance, responseOptimizerLowerBound = lower,
       responseOptimizerTarget = target, responseOptimizerUpperBound = upper, responseOptimizerWeight = weight, variable = variable)
}
searchRegion <- function(factors, lower = "", upper = "") {
  lower <- rep_len(lower, length(factors))
  upper <- rep_len(upper, length(factors))
  lapply(seq_along(factors), function(i) list(variable = factors[i], lowerSearchBound = lower[i], upperSearchBound = upper[i]))
}

# Independent individual and composite desirabilities, with the desirability package
referenceDesirability <- function(value, settings) {
  object <- switch(settings$responseOptimizerGoal,
    maximize = desirability::dMax(settings$responseOptimizerLowerBound, settings$responseOptimizerTarget, scale = settings$responseOptimizerWeight),
    minimize = desirability::dMin(settings$responseOptimizerTarget, settings$responseOptimizerUpperBound, scale = settings$responseOptimizerWeight),
    target   = desirability::dTarget(settings$responseOptimizerLowerBound, settings$responseOptimizerTarget, settings$responseOptimizerUpperBound,
                                     lowScale = settings$responseOptimizerWeight, highScale = settings$responseOptimizerWeight))
  stats::predict(object, value)
}
referenceComposite <- function(desirabilities, importances) prod(desirabilities^(importances / sum(importances)))

#### Face-centred central composite design (3 factors; 8 factorial, 6 axial and 12 center runs) with two responses ####
faceCentredCcd <- data.frame(
  x1 = c(-1, 1, -1, 1, -1, 1, -1, 1, 0, 0, 0, 0, 0, 0, -1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
  x2 = c(-1, -1, 1, 1, -1, -1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, -1, 1, 0, 0, 0, 0, 0, 0, 0, 0),
  x3 = c(-1, -1, -1, -1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1, 1, 0, 0, 0, 0, 0, 0),
  Fatigue = c(374.6266, 503.6756, 366.3067, 399.7237, 350.5076, 472.8529, 335.4099, 373.7903, 451.7563, 451.6432,
              451.3773, 451.1078, 449.8762, 449.3881, 374.2391, 453.6106, 459.5842, 401.4692, 469.3379, 437.4159,
              447.7538, 449.1942, 449.0667, 451.5599, 449.8333, 450.5066),
  Throughput = c(2.985727, 12.978565, 27.684301, 36.887115, 15.758235, 24.225624, 39.292307, 49.061927, 30.107971,
                 30.189820, 29.748838, 29.833396, 29.490712, 29.464104, 23.151764, 33.224105, 16.026502, 40.461134,
                 25.025042, 35.754484, 28.845416, 30.502869, 29.645400, 29.655996, 30.512786, 29.857613))
ccdFactors   <- c("x1", "x2", "x3")
ccdFormula   <- ~ x1 + x2 + x3 + x1:x2 + x1:x3 + x2:x3 + I(x1^2) + I(x2^2) + I(x3^2)
ccdFits      <- list(Fatigue    = stats::lm(stats::update(ccdFormula, Fatigue ~ .), faceCentredCcd),
                     Throughput = stats::lm(stats::update(ccdFormula, Throughput ~ .), faceCentredCcd))
# both responses maximized with linear desirabilities, equal importance
ccdResponses <- list(responseSettings("Fatigue", "maximize", 350, 480, 1000), responseSettings("Throughput", "maximize", 15, 45, 1000))

ccdOptions <- function(responses = ccdResponses, region = searchRegion(ccdFactors, c("", "", "0"), c("", "", "0"))) {
  options <- doeOptions("responseSurface", response = c("Fatigue", "Throughput"), continuous = ccdFactors)
  options$rsmPredefinedModel            <- TRUE
  options$rsmPredefinedTerms            <- "fullQuadratic"
  options$responseOptimizerManualBounds <- TRUE
  options$responseOptimizerManualTarget <- TRUE
  options$responsesResponseOptimizer    <- responses
  options$optimizationSearchRegion      <- region
  options$optimizationPlot              <- FALSE
  options
}

ccdDesirability <- function(settings, responses = ccdResponses) {
  newdata <- as.data.frame(as.list(settings))
  d <- vapply(responses, function(response) referenceDesirability(stats::predict(ccdFits[[response$variable]], newdata), response), numeric(1))
  referenceComposite(d, vapply(responses, `[[`, numeric(1), "responseOptimizerImportance"))
}

set.seed(1)
ccdResults <- doeRun(faceCentredCcd, ccdOptions(), view = FALSE)

test_that("Face-centred CCD with x3 held fixed at 0: optimum of two maximized responses", {
  outcome  <- optimizerOutcome(ccdResults)
  solution <- unlist(outcome[["parameters"]][ccdFactors])
  # the held factor is returned exactly at its value
  expect_identical(unname(solution[["x3"]]), 0)
  # best point of a 40 x 40 grid of x1, x2 in [-1, 1]; the composite desirability is nearly flat along a ridge there, so the
  # continuous search ends at a slightly better point close to it
  expect_equal(ccdDesirability(c(x1 = 0.6410256, x2 = 0.2820513, x3 = 0)), 0.714319, tolerance = 1e-4)
  expect_gte(outcome[["desirability"]], 0.714319)
  expect_equal(outcome[["desirability"]], ccdDesirability(solution), tolerance = 1e-8)
  expect_lt(max(abs(solution[c("x1", "x2")] - c(0.6410256, 0.2820513))), 0.05)
  row <- solutionTable(ccdResults)[["data"]][[1]]
  expect_equal(row[["desi"]], outcome[["desirability"]])
  expect_equal(row[["x3"]], 0)
})

test_that("Face-centred CCD with x3 held fixed: the solution table states the search region", {
  notes <- tableNotes(solutionTable(ccdResults))
  expect_true("The search was restricted to this region of the continuous factors (empty bounds are the observed range): x1 from -1 to 1; x2 from -1 to 1; x3 fixed at 0." %in% notes)
  expect_false(any(grepl("Search bounds use each factor's observed range", notes, fixed = TRUE)))
  # with several continuous factors a combination within the region can still be one the design did not sample
  expect_true("Combinations of factor levels within the search region may lie outside the sampled design region." %in% notes)
  expect_false(any(grepl("extrapolation", notes, fixed = TRUE)))
})

test_that("Face-centred CCD: individual desirabilities of the best solution", {
  outcome  <- optimizerOutcome(ccdResults)
  settings <- as.data.frame(as.list(unlist(outcome[["parameters"]][ccdFactors])))
  row      <- solutionTable(ccdResults)[["data"]][[1]]
  for (response in ccdResponses)
    expect_equal(row[[paste0(response$variable, "_desirability")]],
                 referenceDesirability(stats::predict(ccdFits[[response$variable]], settings), response), tolerance = 1e-8)
  expect_equal(row[["desi"]], sqrt(row[["Fatigue_desirability"]] * row[["Throughput_desirability"]]), tolerance = 1e-8)
  fields <- vapply(solutionTable(ccdResults)[["schema"]][["fields"]], `[[`, character(1), "name")
  # the individual desirabilities follow the composite desirability; the other columns keep their order
  expect_identical(fields, c("desi", "Fatigue_desirability", "Throughput_desirability", "x1", "x2", "x3", "Fatigue_fit", "Throughput_fit"))
})

test_that("Individual and composite desirabilities with minimize and target goals, weights and importances", {
  responses <- list(responseSettings("Fatigue", "target", 400, 450, 500, weight = 2, importance = 1),
                    responseSettings("Throughput", "minimize", 0, 10, 40, weight = 0.5, importance = 3))
  set.seed(1)
  results  <- doeRun(faceCentredCcd, ccdOptions(responses, region = list()), view = FALSE)
  outcome  <- optimizerOutcome(results)
  settings <- as.data.frame(as.list(unlist(outcome[["parameters"]][ccdFactors])))
  row      <- solutionTable(results)[["data"]][[1]]
  d <- vapply(responses, function(response) referenceDesirability(stats::predict(ccdFits[[response$variable]], settings), response), numeric(1))
  expect_equal(c(row[["Fatigue_desirability"]], row[["Throughput_desirability"]]), d, tolerance = 1e-8)
  expect_equal(row[["desi"]], referenceComposite(d, c(1, 3)), tolerance = 1e-8)
  # the helpers on predictions of several settings at once
  roOptionsDf <- do.call(rbind, lapply(responses, as.data.frame))
  values <- cbind(Fatigue = c(390, 400, 425, 450, 470, 510), Throughput = c(5, 10, 12, 25, 40, 41))
  individual <- jaspQualityControl:::.doeIndividualDesirabilities(values, roOptionsDf)
  expected   <- cbind(Fatigue = referenceDesirability(values[, "Fatigue"], responses[[1]]),
                      Throughput = referenceDesirability(values[, "Throughput"], responses[[2]]))
  expect_equal(individual, expected)
  expect_equal(jaspQualityControl:::.doeCompositeDesirabilities(individual, roOptionsDf),
               apply(expected, 1, referenceComposite, importances = c(1, 3)))
})

test_that("Empty search bounds give the same result as the unrestricted search", {
  set.seed(1)
  unrestricted <- doeRun(faceCentredCcd, ccdOptions(region = list()), view = FALSE)
  set.seed(1)
  emptyBounds  <- doeRun(faceCentredCcd, ccdOptions(region = searchRegion(ccdFactors)), view = FALSE)
  expect_identical(solutionTable(emptyBounds)[["data"]], solutionTable(unrestricted)[["data"]])
  expect_identical(tableNotes(solutionTable(emptyBounds)), tableNotes(solutionTable(unrestricted)))
  expect_identical(optimizerOutcome(emptyBounds)[["parameters"]], optimizerOutcome(unrestricted)[["parameters"]])
  expect_true("Search bounds use each factor's observed range; combinations may lie outside the sampled design region." %in%
                tableNotes(solutionTable(unrestricted)))
})

test_that("Search bounds outside the observed range are allowed and flagged as extrapolation; decimal commas are read", {
  set.seed(1)
  results <- doeRun(faceCentredCcd, ccdOptions(region = searchRegion(ccdFactors, c("-0,5", "", "1.5"), c("", "", "1.5"))), view = FALSE)
  outcome <- optimizerOutcome(results)
  expect_identical(unname(unlist(outcome[["parameters"]]["x3"])), 1.5)
  expect_gte(outcome[["parameters"]][["x1"]], -0.5)
  notes <- tableNotes(solutionTable(results))
  expect_true("The search was restricted to this region of the continuous factors (empty bounds are the observed range): x1 from -0.5 to 1; x2 from -1 to 1; x3 fixed at 1.5." %in% notes)
  expect_true("The search region extends beyond the observed range of x3, so the solution can involve extrapolation." %in% notes)
})

#### Simulated three-factor experiment in natural units with two responses ####
set.seed(20261217)
simulatedDesign <- expand.grid(Temperature = c(150, 175, 200), Time = c(10, 20, 30), Concentration = c(1, 2, 3))
simulatedDesign <- simulatedDesign[c(seq_len(nrow(simulatedDesign)), 14, 14, 14), ] # three extra centre runs
codedDesign     <- data.frame(a = (simulatedDesign$Temperature - 175) / 25, b = (simulatedDesign$Time - 20) / 10,
                              c = simulatedDesign$Concentration - 2)
simulatedDesign$Yield  <- with(codedDesign, 70 + 6 * a + 4 * b - 2 * c - 5 * a^2 - 3 * b^2 - 2 * c^2 + 2 * a * b) +
  stats::rnorm(nrow(simulatedDesign), sd = 1)
simulatedDesign$Purity <- with(codedDesign, 90 - 3 * a + 2 * c - 2 * a^2 - c^2 + 1.5 * b * c) + stats::rnorm(nrow(simulatedDesign), sd = 0.5)
rownames(simulatedDesign) <- NULL
simulatedFactors   <- c("Temperature", "Time", "Concentration")
simulatedResponses <- list(responseSettings("Yield", "maximize", 55, 75, 100),
                           responseSettings("Purity", "target", 84, 89, 94, weight = 1.5, importance = 2))
simulatedFormula   <- ~ Temperature + Time + Concentration + Temperature:Time + Temperature:Concentration + Time:Concentration +
  I(Temperature^2) + I(Time^2) + I(Concentration^2)
simulatedFits <- list(Yield  = stats::lm(stats::update(simulatedFormula, Yield ~ .), simulatedDesign),
                      Purity = stats::lm(stats::update(simulatedFormula, Purity ~ .), simulatedDesign))

simulatedOptions <- function(region) {
  options <- doeOptions("responseSurface", response = c("Yield", "Purity"), continuous = simulatedFactors)
  options$rsmPredefinedModel            <- TRUE
  options$rsmPredefinedTerms            <- "fullQuadratic"
  options$responseOptimizerManualBounds <- TRUE
  options$responseOptimizerManualTarget <- TRUE
  options$responsesResponseOptimizer    <- simulatedResponses
  options$optimizationSearchRegion      <- region
  options$optimizationPlot              <- FALSE
  options
}

# Composite desirability on a grid over the region, from the lm() fits
simulatedGridMaximum <- function(lower, upper, nPoints = 21) {
  axes <- Map(function(lo, up) if (lo == up) lo else seq(lo, up, length.out = nPoints), lower, upper)
  grid <- expand.grid(stats::setNames(axes, simulatedFactors))
  d    <- vapply(simulatedResponses, function(response) referenceDesirability(stats::predict(simulatedFits[[response$variable]], grid), response),
                 numeric(nrow(grid)))
  max(apply(d, 1, referenceComposite, importances = c(1, 2)))
}

test_that("Restricted search regions: the solution lies inside and is at least as good as a grid search over the region", {
  set.seed(7)
  observedLower <- c(150, 10, 1)
  observedUpper <- c(200, 30, 3)
  for (i in 1:3) {
    lower <- observedLower + stats::runif(3, 0, 0.5) * (observedUpper - observedLower)
    upper <- lower + stats::runif(3, 0.1, 0.5) * (observedUpper - observedLower)
    if (i == 3) # Time held fixed
      upper[2] <- lower[2]
    lower <- signif(lower, 4)
    upper <- signif(upper, 4)
    set.seed(1)
    results  <- doeRun(simulatedDesign, simulatedOptions(searchRegion(simulatedFactors, as.character(lower), as.character(upper))), view = FALSE)
    outcome  <- optimizerOutcome(results, simulatedFactors)
    solution <- unlist(outcome[["parameters"]][simulatedFactors])
    expect_true(all(solution >= lower & solution <= upper), info = paste("region", i))
    expect_gte(outcome[["desirability"]], simulatedGridMaximum(lower, upper) - 1e-3)
    if (i == 3)
      expect_identical(unname(solution[["Time"]]), upper[2])
    # the composite desirability of the reported solution, recomputed from the fits
    d <- vapply(simulatedResponses, function(response)
      referenceDesirability(stats::predict(simulatedFits[[response$variable]], as.data.frame(as.list(solution))), response), numeric(1))
    expect_equal(outcome[["desirability"]], referenceComposite(d, c(1, 2)), tolerance = 1e-8)
  }
})

test_that("All continuous factors held fixed: the solution is the fixed setting", {
  set.seed(1)
  results <- doeRun(simulatedDesign, simulatedOptions(searchRegion(simulatedFactors, c("160", "25", "2,5"), c("160", "25", "2,5"))), view = FALSE)
  outcome <- optimizerOutcome(results, simulatedFactors)
  expect_identical(unname(unlist(outcome[["parameters"]][simulatedFactors])), c(160, 25, 2.5))
  d <- vapply(simulatedResponses, function(response)
    referenceDesirability(stats::predict(simulatedFits[[response$variable]], data.frame(Temperature = 160, Time = 25, Concentration = 2.5)), response),
    numeric(1))
  expect_equal(outcome[["desirability"]], referenceComposite(d, c(1, 2)), tolerance = 1e-8)
})

#### Desirability heatmap ####
ccdHeatmapOptions <- function(horizontal = "x1", vertical = "x2", gridPoints = 40, region = searchRegion(ccdFactors, c("", "", "0"), c("", "", "0"))) {
  options <- ccdOptions(region = region)
  options$optimizationDesirabilityHeatmap      <- TRUE
  options$optimizationHeatmapHorizontalFactor  <- horizontal
  options$optimizationHeatmapVerticalFactor    <- vertical
  options$optimizationHeatmapGridPoints        <- gridPoints
  options
}

set.seed(1)
heatmapResults <- doeRun(faceCentredCcd, ccdHeatmapOptions(), view = FALSE)

test_that("Desirability heatmap: grid values equal the composite desirability of the fits at each point", {
  plot <- heatmapPlot(heatmapResults)
  grid <- plot[["data"]]
  expect_identical(nrow(grid), 1600L)
  expect_equal(sort(unique(grid[["x"]])), seq(-1, 1, length.out = 40))
  expect_equal(sort(unique(grid[["y"]])), seq(-1, 1, length.out = 40))
  set.seed(3)
  for (i in sample(nrow(grid), 25))
    expect_equal(grid[["desirability"]][i], ccdDesirability(c(x1 = grid[["x"]][i], x2 = grid[["y"]][i], x3 = 0)), tolerance = 1e-8)
  # the best grid point of a 40 x 40 grid
  best <- which.max(grid[["desirability"]])
  expect_equal(c(grid[["x"]][best], grid[["y"]][best]), c(0.6410256, 0.2820513), tolerance = 1e-6)
  expect_equal(grid[["desirability"]][best], 0.714319, tolerance = 1e-5)
  # one opaque raster layer and the marker
  geoms <- vapply(plot[["layers"]], function(layer) class(layer[["geom"]])[1], character(1))
  expect_identical(unname(geoms[1:2]), c("GeomRaster", "GeomPoint"))
  expect_identical(sum(geoms %in% c("GeomRaster", "GeomTile", "GeomRect")), 1L)
})

test_that("Desirability heatmap: the marker is at the best solution found and the note states the held values", {
  plot    <- heatmapPlot(heatmapResults)
  outcome <- optimizerOutcome(heatmapResults)
  marker  <- ggplot2::layer_data(plot, 2)
  expect_equal(c(marker[["x"]], marker[["y"]]), c(outcome[["parameters"]][["x1"]], outcome[["parameters"]][["x2"]]))
  note <- heatmapResults[["results"]][["plotRoHeatmap"]][["collection"]][["plotRoHeatmap_note"]][["text"]]
  expect_match(note, "The other continuous factors are held at the best solution found: x3 = 0.", fixed = TRUE)
  expect_match(note, "The red point marks the best solution found.", fixed = TRUE)
})

test_that("Desirability heatmap and optimization plot: axis breaks inside the plotted range whose labels fit", {
  plot   <- heatmapPlot(heatmapResults)
  scales <- ggplot2::ggplot_build(plot)[["layout"]][["panel_params"]][[1]]
  expect_equal(scales[["x"]][["breaks"]][!is.na(scales[["x"]][["breaks"]])], c(-1, -0.5, 0, 0.5, 1))
  # the colour bar has no label at its ends
  fill <- plot[["scales"]][["get_scales"]]("fill")
  expect_equal(fill[["get_breaks"]](), c(0.2, 0.4, 0.6, 0.8))

  breaks <- jaspQualityControl:::.doeFittingAxisBreaks
  # breaks beyond the range would widen the axis of the interactive plot
  expect_equal(breaks(c(116.36, 183.64), width = 220), c(120, 140, 160, 180))
  expect_equal(breaks(c(129.36, 170.64), width = 220), c(130, 140, 150, 160, 170))
  # four-digit labels: fewer breaks
  expect_equal(breaks(c(1000, 2000), width = 220), c(1000, 1500, 2000))
  expect_equal(breaks(c(900, 1500), width = 260), c(1000, 1200, 1400))
})

test_that("Desirability heatmap: other axis pair and the held value of the third factor", {
  set.seed(1)
  results <- doeRun(faceCentredCcd, ccdHeatmapOptions(horizontal = "x2", vertical = "x1", gridPoints = 10, region = list()), view = FALSE)
  outcome <- optimizerOutcome(results)
  grid    <- heatmapPlot(results)[["data"]]
  expect_identical(nrow(grid), 100L)
  held <- outcome[["parameters"]][["x3"]]
  for (i in c(1, 37, 100))
    expect_equal(grid[["desirability"]][i], ccdDesirability(c(x1 = grid[["y"]][i], x2 = grid[["x"]][i], x3 = held)), tolerance = 1e-8)
  note <- results[["results"]][["plotRoHeatmap"]][["collection"]][["plotRoHeatmap_note"]][["text"]]
  expect_match(note, sprintf("x3 = %s.", jaspQualityControl:::.doeFormatOptimizerValue(held)), fixed = TRUE)
})

test_that("Desirability heatmap: messages for unusable axes", {
  set.seed(1)
  same <- doeRun(faceCentredCcd, ccdHeatmapOptions(horizontal = "x1", vertical = "x1", gridPoints = 10), view = FALSE)
  expect_identical(heatmapError(same), "Select two different continuous factors for the axes of the desirability heatmap.")
  set.seed(1)
  fixedAxis <- doeRun(faceCentredCcd, ccdHeatmapOptions(horizontal = "x1", vertical = "x3", gridPoints = 10), view = FALSE)
  expect_identical(heatmapError(fixedAxis), "x3 is held fixed in the search region, so it cannot be an axis of the desirability heatmap.")

  options <- doeOptions("responseSurface", response = "Fatigue", continuous = "x1")
  options$rsmPredefinedModel              <- TRUE
  options$rsmPredefinedTerms              <- "fullQuadratic"
  options$responsesResponseOptimizer      <- list(responseSettings("Fatigue", "maximize", 0, 0.5, 1))
  options$optimizationPlot                <- FALSE
  options$optimizationDesirabilityHeatmap <- TRUE
  options$optimizationHeatmapHorizontalFactor <- "x1"
  options$optimizationHeatmapVerticalFactor   <- ""
  set.seed(1)
  oneFactor <- doeRun(faceCentredCcd, options, view = FALSE)
  expect_identical(heatmapError(oneFactor), "The desirability heatmap needs at least two continuous factors.")
})

test_that("Batch predictions equal predictions one setting at a time, with a discrete factor and blocks", {
  set.seed(11)
  data <- expand.grid(A = c(-1, 0, 1), B = c(-1, 0, 1), F = factor(c("p", "q", "r")))
  data$Block <- factor(rep(1:3, length.out = nrow(data)))
  data$y <- with(data, 5 + A - 2 * B + A * B + A^2 + as.numeric(F)) + stats::rnorm(nrow(data), sd = 0.3)
  data$z <- with(data, 1 + 0.5 * A + B^2) + stats::rnorm(nrow(data), sd = 0.3)
  contrasts(data$F)     <- "contr.sum"
  contrasts(data$Block) <- "contr.sum"
  models <- list(fits = list(y = stats::lm(y ~ Block + A * B + F + I(A^2), data), z = stats::lm(z ~ Block + A + I(B^2), data)),
                 dataset = data, blocks = "Block", covariates = "")
  settings <- data.frame(F = factor(c("p", "r", "q", "q"), levels = c("p", "q", "r")), A = c(-1, 0.3, 0.9, 1.4), B = c(0.2, -0.7, 1, 0))
  batch    <- jaspQualityControl:::.doePredictResponsesBatch(settings, models, c("y", "z"))
  single   <- t(vapply(seq_len(nrow(settings)), function(i)
    jaspQualityControl:::.doePredictResponses(c(A = settings$A[i], B = settings$B[i]), c("A", "B"), "F", settings$F[i], models, c("y", "z")),
    numeric(2)))
  expect_equal(unname(batch), unname(single), tolerance = 1e-10)
  expect_identical(colnames(batch), c("y", "z"))
  # fast enough for a 50 x 50 heatmap with two responses
  grid <- data.frame(F = factor("q", levels = c("p", "q", "r")), expand.grid(A = seq(-1, 1, length.out = 50), B = seq(-1, 1, length.out = 50)))
  expect_lt(system.time(jaspQualityControl:::.doePredictResponsesBatch(grid, models, c("y", "z")))[["elapsed"]], 2)
})

#### Confirmation runs ####
ccdConfirmationOptions <- function(observed, level = 0.95) {
  options <- ccdOptions()
  options$confirmationRuns           <- TRUE
  options$optimizationIntervalsLevel <- level
  options$confirmationRunsValues     <- list(list(variable = "Fatigue", observedValues = observed[["Fatigue"]]),
                                             list(variable = "Throughput", observedValues = observed[["Throughput"]]))
  options
}

# prediction interval for the mean of m new runs from predict.lm()
referenceInterval <- function(fit, newdata, m, level) {
  prediction <- stats::predict(fit, newdata, se.fit = TRUE)
  halfWidth  <- stats::qt((1 + level) / 2, fit$df.residual) * sqrt(prediction$se.fit^2 + prediction$residual.scale^2 / m)
  c(fit = unname(prediction$fit), lower = unname(prediction$fit - halfWidth), upper = unname(prediction$fit + halfWidth))
}

test_that("Confirmation runs at the best solution: interval for the mean of m runs, observed mean and classification", {
  set.seed(1)
  results  <- doeRun(faceCentredCcd, ccdConfirmationOptions(list(Fatigue = "449.5; 450,2; 448", Throughput = "34.1")), view = FALSE)
  table    <- results[["results"]][["tableRoConfirmation"]]
  rows     <- tableRows(table)
  settings <- as.data.frame(as.list(unlist(optimizerOutcome(results)[["parameters"]][ccdFactors])))
  expect_identical(table[["title"]], "Confirmation Runs (Best Solution Found)")
  expect_identical(rows[["response"]], c("Fatigue", "Throughput"))
  expect_identical(rows[["runs"]], c(3L, 1L))
  expect_equal(rows[["observedMean"]], c(mean(c(449.5, 450.2, 448)), 34.1))
  for (i in 1:2) {
    reference <- referenceInterval(ccdFits[[i]], settings, rows[["runs"]][i], 0.95)
    expect_equal(c(rows[["fit"]][i], rows[["piLower"]][i], rows[["piUpper"]][i]), unname(reference), tolerance = 1e-8)
    expect_equal(rows[["difference"]][i], rows[["observedMean"]][i] - reference[["fit"]], tolerance = 1e-8)
    expected <- if (rows[["observedMean"]][i] >= reference[["lower"]] && rows[["observedMean"]][i] <= reference[["upper"]]) "Yes" else "No"
    expect_identical(rows[["withinInterval"]][i], expected)
  }
  expect_true(any(grepl("PI for the mean: prediction interval for the mean of the m confirmation runs", tableNotes(table), fixed = TRUE)))
})

test_that("Confirmation runs: observed means inside and outside the interval, and a response without values", {
  set.seed(1)
  results  <- doeRun(faceCentredCcd, ccdConfirmationOptions(list(Fatigue = "", Throughput = "20, 21, 22"), level = 0.9), view = FALSE)
  table    <- results[["results"]][["tableRoConfirmation"]]
  rows     <- table[["data"]]
  settings <- as.data.frame(as.list(unlist(optimizerOutcome(results)[["parameters"]][ccdFactors])))
  # without observed values: the interval for a single run, no observed mean
  expect_equal(c(rows[[1]][["fit"]], rows[[1]][["piLower"]], rows[[1]][["piUpper"]]),
               unname(referenceInterval(ccdFits[["Fatigue"]], settings, 1, 0.9)), tolerance = 1e-8)
  expect_identical(rows[[1]][["observedMean"]], "")
  expect_identical(rows[[1]][["withinInterval"]], "")
  expect_true("Responses without observed values: the interval is for a single run (m = 1)." %in% tableNotes(table))
  # far below the prediction (about 35)
  reference <- referenceInterval(ccdFits[["Throughput"]], settings, 3, 0.9)
  expect_equal(c(rows[[2]][["piLower"]], rows[[2]][["piUpper"]]), unname(reference[c("lower", "upper")]), tolerance = 1e-8)
  expect_identical(rows[[2]][["withinInterval"]], "No")
  expect_identical(table[["schema"]][["fields"]][[3]][["overTitle"]], "90% PI for the mean")
})

test_that("Confirmation runs at manually set factor levels", {
  options <- ccdConfirmationOptions(list(Fatigue = "455", Throughput = "33; 34"))
  options$optimizationPlot                     <- TRUE
  options$optimizationPlotCustomParameters     <- TRUE
  options$optimizationPlotCustomParameterValues <- list(list(variable = "x1", value = "0.5"), list(variable = "x2", value = "0.25"),
                                                        list(variable = "x3", value = "0"))
  set.seed(1)
  results <- doeRun(faceCentredCcd, options, view = FALSE)
  table   <- results[["results"]][["plotRo"]][["collection"]][["plotRo_confirmationTable"]]
  expect_identical(table[["title"]], "Confirmation Runs (Manual Predictor Values)")
  rows     <- tableRows(table)
  settings <- data.frame(x1 = 0.5, x2 = 0.25, x3 = 0)
  reference <- rbind(referenceInterval(ccdFits[["Fatigue"]], settings, 1, 0.95), referenceInterval(ccdFits[["Throughput"]], settings, 2, 0.95))
  expect_equal(unname(as.matrix(rows[c("fit", "piLower", "piUpper")])), unname(reference), tolerance = 1e-8)
  expect_identical(rows[["withinInterval"]], c(if (455 >= reference[1, "lower"] && 455 <= reference[1, "upper"]) "Yes" else "No",
                                               if (33.5 >= reference[2, "lower"] && 33.5 <= reference[2, "upper"]) "Yes" else "No"))
  # the best-solution table is shown as well
  expect_identical(results[["results"]][["tableRoConfirmation"]][["title"]], "Confirmation Runs (Best Solution Found)")
})

test_that("Predictions and confirmation runs at a best solution outside the observed range carry the extrapolation note", {
  extrapolation <- "One or more settings are outside the observed factor ranges. Predictions involve extrapolation."
  options <- ccdConfirmationOptions(list(Fatigue = "450", Throughput = ""))
  options$optimizationIntervals    <- TRUE
  options$optimizationSearchRegion <- searchRegion(ccdFactors, c("", "", "1.5"), c("", "", "1.5"))
  set.seed(1)
  results <- doeRun(faceCentredCcd, options, view = FALSE)
  expect_true(extrapolation %in% tableNotes(results[["results"]][["tableRoConfirmation"]]))
  expect_true(extrapolation %in% tableNotes(results[["results"]][["tableRoPrediction"]]))
  # inside the observed range: no such note
  options$optimizationSearchRegion <- searchRegion(ccdFactors, c("", "", "0"), c("", "", "0"))
  set.seed(1)
  results <- doeRun(faceCentredCcd, options, view = FALSE)
  expect_false(extrapolation %in% tableNotes(results[["results"]][["tableRoConfirmation"]]))
  expect_false(extrapolation %in% tableNotes(results[["results"]][["tableRoPrediction"]]))
})

test_that("Lists of observed values: separators and decimal marks", {
  parse <- jaspQualityControl:::.doeParseNumberList
  expect_identical(parse("1.5, 2"), c(1.5, 2))
  expect_identical(parse("1,5; 2"), c(1.5, 2))
  expect_identical(parse(" 3 4  5 "), c(3, 4, 5))
  expect_identical(parse("1e2;-0,25;"), c(100, -0.25))
  expect_identical(parse(""), numeric(0))
  expect_identical(parse("   "), numeric(0))
  expect_null(parse("1, a"))
  expect_identical(parse("1,5, 2,5"), c(1, 5, 2, 5)) # without a semicolon, every comma separates values
  # the confirmation runs reject a comma between digits without a period or semicolon: decimal mark or separator?
  # the confirmation runs reject a comma that can be read in two ways: without a semicolon a comma between two digits (decimal
  # mark or separator?), with semicolons a value that looks like one with thousands separators
  entries <- c(a = "449,5", b = "30,31", c = "449,5;", d = "1.5,2", e = "30, 31", f = "3x", g = "449.5, 450,2",
               h = "1,000; 2", i = "0,125; 1,25", j = "449.5 450.2")
  values <- jaspQualityControl:::.doeConfirmationRunValues(
    lapply(names(entries), function(response) list(variable = response, observedValues = entries[[response]])), names(entries))
  expect_identical(attr(values, "ambiguous"), c("a", "b", "d", "g", "h"))
  expect_identical(attr(values, "errors"), "f")
  expect_identical(values[["c"]], 449.5)
  expect_identical(values[["e"]], c(30, 31))
  expect_identical(values[["i"]], c(0.125, 1.25))
  expect_identical(values[["j"]], c(449.5, 450.2))
  thousands <- jaspQualityControl:::.doeThousandsLike
  expect_identical(thousands(c("1,000", "-12,500", "1,000,000", "0,125", "1,25", "1000", "1.000", "12,5000")),
                   c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE))
  number <- jaspQualityControl:::.doeParseNumber
  expect_identical(number("0,5"), 0.5)
  expect_identical(number("-1.25"), -1.25)
  expect_true(is.na(number("1,000.5,")))
  expect_true(is.na(number("abc")))
  expect_true(is.na(number("")))
})
