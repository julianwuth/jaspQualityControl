context("[Quality Control] DoE Screening Design")

# The R wrapper of the analysis is generated from the Internal function; calling the Internal function directly
# needs no generated files.
screeningAnalysis <- "doeScreeningDesignInternal"

screeningFactorTable <- function(names, level1, level2) {
  n <- length(names)
  if (n == 0)
    return(list(list(levels = list(), name = "data 1", values = list()),
                list(levels = list(), name = "data 2", values = list()),
                list(levels = list(), name = "data 3", values = list())))
  rows <- paste("Row", seq_len(n) - 1)
  list(list(levels = rows, name = "data 1", values = names),
       list(levels = rows, name = "data 2", values = level1),
       list(levels = rows, name = "data 3", values = level2))
}

screeningOptions <- function(type = "plackettBurman", nContinuous = 6L, nCategorical = 0L, runs = NULL,
                             codedOutput = TRUE, runOrder = "runOrderStandard", centerpoints = 0L, replications = 1L,
                             low = -1, high = 1) {
  options <- analysisOptions(screeningAnalysis)
  # as in the form, the run size list holds the multiples of 4 from 12 to 48 that exceed the number of factors
  if (is.null(runs))
    runs <- as.character(max(12, 4 * ((nContinuous + nCategorical) %/% 4 + 1)))
  continuousNames  <- if (nContinuous > 0) paste0("X", seq_len(nContinuous)) else character(0)
  categoricalNames <- if (nCategorical > 0) paste0("Z", seq_len(nCategorical)) else character(0)
  options$screeningDesignType     <- type
  options$numberOfFactors         <- nContinuous
  options$numberOfTwoLevelFactors <- nCategorical
  options$plackettBurmanRuns      <- runs
  options$continuousFactors       <- screeningFactorTable(continuousNames, rep(low, nContinuous), rep(high, nContinuous))
  options$categoricalFactors      <- screeningFactorTable(categoricalNames, rep("old", nCategorical), rep("new", nCategorical))
  options$centerpoints            <- centerpoints
  options$replications            <- replications
  options$codedOutput             <- codedOutput
  options$runOrder                <- runOrder
  options$displayDesign           <- TRUE
  options$actualExporter          <- FALSE
  options$exportDesignFile        <- ""
  options$setSeed                 <- TRUE
  options$seed                    <- 1L
  options$randomSeed              <- 4321L
  options$correlationMapPlot      <- FALSE
  options$designSelectionGuide    <- FALSE
  options$responseComplexity      <- "linear"
  options$experimentEnvironment   <- "physicalSafeExtremes"
  options
}

runScreening <- function(options) {
  set.seed(1)
  runAnalysis(screeningAnalysis, NULL, options, view = FALSE, quiet = TRUE)
}

designFrame <- function(results) {
  rows <- results[["results"]][["doeScreeningDesignTable"]][["data"]]
  fields <- names(rows[[1]])
  out <- as.data.frame(lapply(stats::setNames(fields, fields), function(f) unlist(lapply(rows, `[[`, f))), stringsAsFactors = FALSE)
  out
}

codedMatrix <- function(results, factorNames) {
  as.matrix(designFrame(results)[factorNames])
}

summaryRow <- function(results) {
  results[["results"]][["doeScreeningSummaryTable"]][["data"]][[1]]
}

modelColumns <- function(X, squared = TRUE) {
  pairs <- utils::combn(ncol(X), 2)
  list(main        = X,
       interaction = X[, pairs[1, ], drop = FALSE] * X[, pairs[2, ], drop = FALSE],
       squared     = if (squared) X^2 else NULL)
}

test_that("all options of the form are listed with their defaults", {
  options <- analysisOptions(screeningAnalysis)
  expected <- c("actualExporter", "categoricalFactors", "centerpoints", "codedOutput", "continuousFactors",
                "correlationMapPlot", "designSelectionGuide", "displayDesign", "experimentEnvironment", "exportDesignFile",
                "numberOfFactors", "numberOfTwoLevelFactors", "plackettBurmanRuns", "randomSeed", "replications",
                "responseComplexity", "runOrder", "screeningDesignType", "seed", "setSeed")
  expect_true(all(expected %in% names(options)))
  expect_identical(options$screeningDesignType, "plackettBurman")
  expect_identical(options$plackettBurmanRuns, "12")
  expect_equal(options$numberOfFactors, 6)
  expect_equal(options$numberOfTwoLevelFactors, 0)
  expect_equal(options$centerpoints, 0)
  expect_equal(options$replications, 1)
  expect_identical(options$responseComplexity, "linear")
  expect_identical(options$experimentEnvironment, "physicalSafeExtremes")
  expect_false(options$correlationMapPlot)
  expect_false(options$designSelectionGuide)
})

# Plackett-Burman designs ####

test_that("12-run Plackett-Burman design with 11 factors is orthogonal and balanced", {
  results <- runScreening(screeningOptions(nContinuous = 11L, runs = "12"))
  expect_identical(results$status, "complete")
  X <- codedMatrix(results, paste0("X", 1:11))
  expect_equal(dim(X), c(12, 11))
  expect_equal(unname(crossprod(X)), 12 * diag(11))
  expect_true(all(colSums(X == 1) == 6 & colSums(X == -1) == 6))
  reference <- DoE.base::desnum(suppressWarnings(FrF2::pb(nruns = 12, nfactors = 11, randomize = FALSE)))
  expect_equal(unname(X), unname(reference))
  row <- summaryRow(results)
  expect_equal(row$baseRuns, 12)
  expect_equal(row$totalRuns, 12)
  expect_equal(row$corMain, 0)
  # every main effect is partially aliased with the interactions not containing it, with weight 1/3
  expect_equal(row$corInteraction, 1 / 3)
  expect_identical(row$projectivity, "3")
})

test_that("Plackett-Burman run size must be larger than the number of factors", {
  baseDesign <- jaspQualityControl:::.doeScreeningBaseDesign
  expect_error(baseDesign("plackettBurman", 12L, 0L, 12L), "at most 11 factors")
  expect_error(baseDesign("plackettBurman", 10L, 5L, 12L), "at most 11 factors")
  expect_error(baseDesign("plackettBurman", 5L, 0L, NA_integer_), "number of runs")
  expect_equal(dim(baseDesign("plackettBurman", 12L, 0L, 16L)$coded), c(16, 12))
  # an empty run size (no run size fits the number of factors) gives a clear error, not a crash
  options <- screeningOptions(nContinuous = 5L)
  options$plackettBurmanRuns <- ""
  expect_error(jaspQualityControl:::.doeScreeningGenerateDesign(options), "number of runs")
})

test_that("16- and 32-run Plackett-Burman designs are orthogonal and their aliasing is reported", {
  for (spec in list(c(16, 10), c(32, 20))) {
    results <- runScreening(screeningOptions(nContinuous = spec[2], runs = as.character(spec[1])))
    X <- codedMatrix(results, paste0("X", seq_len(spec[2])))
    expect_equal(unname(crossprod(X)), spec[1] * diag(spec[2]))
    expect_true(all(colSums(X) == 0))
    reference <- DoE.base::desnum(suppressWarnings(FrF2::pb(nruns = spec[1], nfactors = spec[2], randomize = FALSE)))
    expect_equal(unname(X), unname(reference))
    row <- summaryRow(results)
    expect_true(row$corInteraction > 0 && row$corInteraction < 1)
    expect_identical(row$projectivity, "3")
  }
})

test_that("15 factors in 16 runs: complete aliasing and projectivity 2 are reported", {
  results <- runScreening(screeningOptions(nContinuous = 15L, runs = "16"))
  row <- summaryRow(results)
  expect_equal(row$corInteraction, 1)
  expect_identical(row$projectivity, "2")
  footnotes <- vapply(results[["results"]][["doeScreeningSummaryTable"]][["footnotes"]], `[[`, character(1), "text")
  expect_true(any(grepl("completely aliased", footnotes)))
  # the projectivity, checked directly: some set of three factors misses a level combination
  X <- codedMatrix(results, paste0("X", 1:15))
  triples <- utils::combn(15, 3)
  complete <- apply(triples, 2, function(t) nrow(unique(X[, t])) == 8)
  expect_false(all(complete))
})

test_that("20- and 24-run Plackett-Burman designs have orthogonal main effects", {
  for (spec in list(c(20, 15), c(24, 20))) {
    results <- runScreening(screeningOptions(nContinuous = spec[2], runs = as.character(spec[1])))
    X <- codedMatrix(results, paste0("X", seq_len(spec[2])))
    expect_equal(nrow(X), spec[1])
    expect_equal(unname(crossprod(X)), spec[1] * diag(spec[2]))
    expect_true(all(colSums(X) == 0))
    reference <- DoE.base::desnum(suppressWarnings(FrF2::pb(nruns = spec[1], nfactors = spec[2], randomize = FALSE)))
    expect_equal(unname(X), unname(reference))
  }
})

test_that("Plackett-Burman main effects from sum(x * y) / N equal the least-squares coefficients", {
  results <- runScreening(screeningOptions(nContinuous = 7L, runs = "12"))
  X <- codedMatrix(results, paste0("X", 1:7))
  # self-made response with three active factors and a small deterministic disturbance
  y <- 50 + 4 * X[, 1] - 2.5 * X[, 3] + 1.5 * X[, 6] + 0.3 * sin(seq_len(nrow(X)))
  byFormula <- colSums(X * y) / nrow(X)
  fit <- stats::lm(y ~ X)
  expect_equal(unname(byFormula), unname(stats::coef(fit)[-1]))
  expect_equal(unname(byFormula[c(1, 3, 6)]), c(4, -2.5, 1.5), tolerance = 0.2)
})

test_that("Plackett-Burman design with categorical factors shows their levels and gets no centre points", {
  options <- screeningOptions(nContinuous = 3L, nCategorical = 2L, runs = "12", codedOutput = FALSE, centerpoints = 2L,
                              low = 10, high = 20)
  results <- runScreening(options)
  design <- designFrame(results)
  expect_equal(nrow(design), 12)
  expect_setequal(unique(design$Z1), c("old", "new"))
  expect_setequal(unique(design$X1), c(10, 20))
  expect_equal(summaryRow(results)$centerpoints, 0)
  # coded version: level 1 is -1, level 2 is +1
  options$codedOutput <- TRUE
  coded <- designFrame(runScreening(options))
  expect_true(all((coded$Z1 == -1) == (design$Z1 == "old")))
})

# Definitive screening designs ####

checkDefinitiveScreening <- function(X, nRuns) {
  expect_equal(nrow(X), nRuns)
  # exactly one centre run
  expect_equal(sum(rowSums(X != 0) == 0), 1)
  # three levels per factor
  expect_true(all(apply(X, 2, function(x) setequal(unique(x), c(-1, 0, 1)))))
  # fold-over: the mirror image of every run is in the design
  keys <- apply(X, 1, paste, collapse = ",")
  expect_true(all(apply(-X, 1, paste, collapse = ",") %in% keys))
  # main effects orthogonal to each other, to the two-factor interactions and to the squared terms
  columns <- modelColumns(X)
  expect_equal(crossprod(X)[upper.tri(diag(ncol(X)))], rep(0, choose(ncol(X), 2)))
  expect_true(all(abs(crossprod(X, columns$interaction)) < 1e-12))
  expect_true(all(abs(stats::cor(X, columns$squared)) < 1e-12))
}

test_that("definitive screening designs with 4 to 12 factors: fold-over, one centre run, uncorrelated main effects", {
  for (k in 4:12) {
    results <- runScreening(screeningOptions(type = "definitiveScreening", nContinuous = k))
    X <- codedMatrix(results, paste0("X", seq_len(k)))
    nRuns <- if (k %% 2 == 0) 2 * k + 1 else 2 * k + 3
    checkDefinitiveScreening(X, nRuns)
    row <- summaryRow(results)
    expect_equal(row$baseRuns, nRuns)
    expect_equal(c(row$corMain, row$corInteraction, row$corSquared), c(0, 0, 0))
    if (k %% 2 == 0 && k <= 10)
      expect_equal(unname(X), unname(as.matrix(daewr::DefScreen(m = k))))
  }
})

test_that("the 12-factor definitive screening design comes from a conference matrix", {
  C <- jaspQualityControl:::.doeScreeningConferenceMatrix12()
  expect_equal(diag(C), rep(0, 12))
  expect_true(all(abs(C[row(C) != col(C)]) == 1))
  expect_equal(crossprod(C), 11 * diag(12))
  results <- runScreening(screeningOptions(type = "definitiveScreening", nContinuous = 12L))
  X <- codedMatrix(results, paste0("X", 1:12))
  expect_equal(unname(X), rbind(do.call(rbind, lapply(1:12, function(i) rbind(C[i, ], -C[i, ]))), 0))
})

test_that("definitive screening design rejects factor counts it cannot build", {
  baseDesign <- jaspQualityControl:::.doeScreeningBaseDesign
  expect_error(baseDesign("definitiveScreening", 13L, 0L, NA_integer_), "4 to 12 continuous factors")
  expect_error(baseDesign("definitiveScreening", 3L, 0L, NA_integer_), "4 to 12 continuous factors")
  expect_error(baseDesign("definitiveScreening", 6L, 5L, NA_integer_), "at most 4 categorical factors")
})

test_that("definitive screening designs with an odd number of factors have 2k + 3 runs", {
  for (k in c(5L, 7L, 9L, 11L)) {
    results <- runScreening(screeningOptions(type = "definitiveScreening", nContinuous = k))
    X <- codedMatrix(results, paste0("X", seq_len(k)))
    checkDefinitiveScreening(X, 2 * k + 3)
    if (k < 11)
      expect_equal(unname(X), unname(as.matrix(daewr::DefScreen(m = k + 1))[, seq_len(k)]))
    footnotes <- vapply(results[["results"]][["doeScreeningSummaryTable"]][["footnotes"]], `[[`, character(1), "text")
    expect_true(any(grepl("odd number of factors", footnotes)))
  }
})

test_that("definitive screening design with two-level categorical factors", {
  options <- screeningOptions(type = "definitiveScreening", nContinuous = 4L, nCategorical = 2L, centerpoints = 3L)
  results <- runScreening(options)
  X <- codedMatrix(results, c(paste0("X", 1:4), "Z1", "Z2"))
  expect_equal(unname(X), unname(as.matrix(daewr::DefScreen(m = 4, c = 2))))
  expect_true(all(X[, 5:6] != 0))
  # centre points cannot be added with categorical factors
  expect_equal(summaryRow(results)$centerpoints, 0)
  expect_equal(summaryRow(results)$totalRuns, 14)
})

# Centre points, replications, seed and run order ####

test_that("centre points and replications are added and every replicate is randomized on its own", {
  options <- screeningOptions(nContinuous = 5L, runs = "12", centerpoints = 2L, replications = 2L, runOrder = "runOrderRandom")
  results <- runScreening(options)
  design <- designFrame(results)
  expect_equal(nrow(design), 28)
  expect_equal(design$ro, 1:28)
  expect_setequal(design$sro, 1:28)
  expect_equal(design$Replication, rep(1:2, each = 14))
  expect_true(all(design$sro[1:14] <= 14) && all(design$sro[15:28] > 14))
  centre <- rowSums(design[paste0("X", 1:5)] != 0) == 0
  expect_equal(sum(centre), 4)
  expect_equal(sort(design$sro[centre]), c(13, 14, 27, 28))
  row <- summaryRow(results)
  expect_equal(c(row$baseRuns, row$centerpoints, row$replications, row$totalRuns), c(12, 2, 2, 28))

  # standard order: the runs of the first replicate, then those of the second
  options$runOrder <- "runOrderStandard"
  standard <- designFrame(runScreening(options))
  expect_equal(standard$sro, 1:28)
  expect_equal(unname(as.matrix(standard[1:14, paste0("X", 1:5)])), unname(as.matrix(standard[15:28, paste0("X", 1:5)])))
})

test_that("the seed determines the run order", {
  options <- screeningOptions(nContinuous = 6L, runs = "12", runOrder = "runOrderRandom")
  first  <- designFrame(runScreening(options))
  second <- designFrame(runScreening(options))
  expect_identical(first$sro, second$sro)
  options$seed <- 2L
  expect_false(identical(designFrame(runScreening(options))$sro, first$sro))
  # without 'Set seed' the seed drawn by the form is used and reported
  options$setSeed <- FALSE
  results <- runScreening(options)
  footnotes <- vapply(results[["results"]][["doeScreeningDesignTable"]][["footnotes"]], `[[`, character(1), "text")
  expect_true(any(grepl("seed 4321", footnotes)))
  options$seed <- 99L
  expect_identical(designFrame(runScreening(options))$sro, designFrame(results)$sro)
})

test_that("uncoded output maps -1, 0 and 1 to the low, centre and high level", {
  options <- screeningOptions(type = "definitiveScreening", nContinuous = 4L, codedOutput = FALSE, low = 100, high = 200)
  uncoded <- designFrame(runScreening(options))
  options$codedOutput <- TRUE
  coded <- designFrame(runScreening(options))
  expect_equal(as.matrix(uncoded[paste0("X", 1:4)]), 150 + 50 * as.matrix(coded[paste0("X", 1:4)]), ignore_attr = TRUE)
})

test_that("exported worksheet carries the entered factor names", {
  options <- screeningOptions(nContinuous = 4L, nCategorical = 1L, runs = "12", replications = 2L)
  options$continuousFactors <- screeningFactorTable(c("Temperature", "Pressure", "Time", "Speed"), rep(1, 4), rep(2, 4))
  options$categoricalFactors <- screeningFactorTable("Supplier", "S1", "S2")
  options$actualExporter <- TRUE
  options$exportDesignFile <- tempfile(fileext = ".csv")
  on.exit(unlink(options$exportDesignFile))
  runScreening(options)
  exported <- utils::read.csv(options$exportDesignFile, check.names = FALSE)
  expect_identical(names(exported), c("RunOrder", "StandardOrder", "Temperature", "Pressure", "Time", "Speed", "Supplier", "Replication", "Response"))
  expect_equal(nrow(exported), 24)
  footnotes <- vapply(runScreening(options)[["results"]][["doeScreeningSummaryTable"]][["footnotes"]], `[[`, character(1), "text")
  expect_true(any(grepl("is exported as", footnotes)))
  # a folder that does not exist: nothing is written and the summary says so
  options$exportDesignFile <- file.path(tempfile(), "design.csv")
  footnotes <- vapply(runScreening(options)[["results"]][["doeScreeningSummaryTable"]][["footnotes"]], `[[`, character(1), "text")
  expect_false(file.exists(options$exportDesignFile))
  expect_true(any(grepl("could not be written", footnotes)))
})

test_that("an export that cannot be written does not stop the analysis", {
  options <- screeningOptions(nContinuous = 4L, nCategorical = 0L, runs = "12")
  # a directory cannot be written as a file: the analysis completes and the summary says that nothing was written
  options$exportDesignFile <- tempdir()
  options$actualExporter   <- TRUE
  results <- runScreening(options)
  expect_identical(results[["status"]], "complete")
  footnotes <- vapply(results[["results"]][["doeScreeningSummaryTable"]][["footnotes"]], `[[`, character(1), "text")
  expect_true(any(grepl("could not be written", footnotes)))
  expect_false(any(grepl("is exported as", footnotes)))
})

test_that("invalid factor tables give an error", {
  options <- screeningOptions(nContinuous = 3L, runs = "12")
  options$continuousFactors <- screeningFactorTable(c("A", "B", "A"), rep(-1, 3), rep(1, 3))
  results <- runScreening(options)
  expect_match(results[["results"]][["doeScreeningErrorTable"]]$error$errorMessage, "Duplicate factor names")
  options$continuousFactors <- screeningFactorTable(c("A", "B", "C"), c(-1, 5, -1), c(1, 5, 1))
  results <- runScreening(options)
  expect_match(results[["results"]][["doeScreeningErrorTable"]]$error$errorMessage, "must differ")
  options$continuousFactors <- screeningFactorTable(c("A", "", "C"), rep(-1, 3), rep(1, 3))
  results <- runScreening(options)
  expect_match(results[["results"]][["doeScreeningErrorTable"]]$error$errorMessage, "needs a name")
  options <- screeningOptions(nContinuous = 3L, nCategorical = 1L, runs = "12")
  options$categoricalFactors <- screeningFactorTable("Z1", "same", "same")
  results <- runScreening(options)
  expect_match(results[["results"]][["doeScreeningErrorTable"]]$error$errorMessage, "two different level names")
})

# Design selection guide ####

test_that("design selection guide recommends a design for the number of factors and the expected response", {
  recommend <- jaspQualityControl:::.doeScreeningRecommendDesign
  expect_identical(recommend(8, 0, "linear", "physicalSafeExtremes")$design[1], "Plackett-Burman design")
  expect_identical(recommend(8, 0, "curvature", "physicalSafeExtremes")$design[1], "Definitive screening design")
  # more factors than the definitive screening worksheet takes
  expect_identical(recommend(14, 0, "curvature", "physicalSafeExtremes")$design[1], "Plackett-Burman design")
  expect_identical(recommend(6, 5, "curvature", "physicalSafeExtremes")$design[1], "Plackett-Burman design")
  expect_identical(recommend(2, 6, "curvature", "physicalSafeExtremes")$design[1], "Plackett-Burman design")
  expect_identical(recommend(4, 0, "curvature", "physicalSafeExtremes")$design[1], "Central composite design")
  expect_identical(recommend(4, 0, "curvature", "physicalUnsafeExtremes")$design[1], "Box-Behnken design")
  expect_identical(recommend(2, 0, "curvature", "physicalUnsafeExtremes")$design[1], "Face-centred central composite design")
  expect_identical(recommend(3, 0, "linear", "physicalSafeExtremes")$design[1], "Full or fractional factorial design with centre points")
  expect_identical(recommend(5, 0, "curvature", "physicalHighNoise")$design[1], "Taguchi orthogonal array (robust parameter design)")
  expect_identical(recommend(10, 0, "highlyNonlinear", "computerSimulation")$design[1], "Latin hypercube (space-filling) design")
  # a deterministic simulator gets no recommendation with centre points or replication
  for (k in 2:15) for (complexity in c("linear", "curvature", "highlyNonlinear")) {
    designs <- recommend(k, 0, complexity, "computerSimulation")$design
    expect_false(any(grepl("centre points", designs)))
  }
  expect_identical(recommend(3, 0, "curvature", "computerSimulation")$design[1], "Latin hypercube (space-filling) design")

  options <- screeningOptions(nContinuous = 9L, runs = "12")
  options$designSelectionGuide <- TRUE
  options$responseComplexity <- "curvature"
  options$experimentEnvironment <- "physicalUnsafeExtremes"
  table <- runScreening(options)[["results"]][["designSelectionGuide"]]
  designs <- vapply(table$data, `[[`, character(1), "design")
  expect_identical(designs, c("Definitive screening design", "Box-Behnken design on the active factors"))
})

# Snapshots ####

test_that("Plackett-Burman tables match", {
  options <- screeningOptions(nContinuous = 5L, runs = "12", centerpoints = 1L, codedOutput = FALSE, low = 10, high = 30)
  options$correlationMapPlot <- TRUE
  results <- runScreening(options)
  jaspTools::expect_snapshot_table(results[["results"]][["doeScreeningSummaryTable"]], "plackett-burman-design-summary")
  jaspTools::expect_snapshot_table(results[["results"]][["doeScreeningDesignTable"]], "plackett-burman-design")
  plotName <- results[["results"]][["correlationMapPlot"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "plackett-burman-correlation-map")
})

test_that("definitive screening tables match", {
  options <- screeningOptions(type = "definitiveScreening", nContinuous = 6L, centerpoints = 2L)
  options$correlationMapPlot <- TRUE
  results <- runScreening(options)
  jaspTools::expect_snapshot_table(results[["results"]][["doeScreeningSummaryTable"]], "definitive-screening-design-summary")
  jaspTools::expect_snapshot_table(results[["results"]][["doeScreeningDesignTable"]], "definitive-screening-design")
  plotName <- results[["results"]][["correlationMapPlot"]][["data"]]
  testPlot <- results[["state"]][["figures"]][[plotName]][["obj"]]
  jaspTools::expect_equal_plots(testPlot, "definitive-screening-correlation-map")
})
