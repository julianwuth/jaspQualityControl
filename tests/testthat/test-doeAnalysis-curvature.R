context("[Quality Control] DoE Analysis - center-point curvature test")

# The curvature test adds an indicator of the center runs (all continuous factors at the middle of their low and high
# levels) to the model and tests its extra sum of squares. The reference is anova() of lm() fits with and without such
# an indicator, on the factors in coded units. For a full factorial model with balanced runs, the sum of squares is also
# the single-df contrast nF * nC * (mean of factorial runs - mean of center runs)^2 / (nF + nC).

curvatureTable <- function(results, dep) results[["results"]][[dep]][["collection"]][[paste0(dep, "_tableCurvature")]]
curvatureRow   <- function(results, dep) curvatureTable(results, dep)[["data"]][[1]]
tableNotes     <- function(table) vapply(table[["footnotes"]], function(note) note[["text"]], character(1))
anovaNotes     <- function(results, dep) tableNotes(results[["results"]][[dep]][["collection"]][[paste0(dep, "_tableAnova")]])
curvatureNote  <- "Center-point curvature is not modeled automatically."

curvatureReference <- function(formula, data) {
  data$center <- as.numeric(apply(data[c("x1", "x2", "x3")] == 0, 1, all))
  stats::anova(stats::lm(formula, data), stats::lm(stats::update(formula, . ~ . + center), data))
}

#### 2^3 factorial with six center runs, two responses ####
cubeCenter <- data.frame(
  x1         = c(-1, 1, -1, 1, -1, 1, -1, 1, 0, 0, 0, 0, 0, 0),
  x2         = c(-1, -1, 1, 1, -1, -1, 1, 1, 0, 0, 0, 0, 0, 0),
  x3         = c(-1, -1, -1, -1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0),
  Fatigue    = c(374.6266, 503.6756, 366.3067, 399.7237, 350.5076, 472.8529, 335.4099, 373.7903,
                 451.7563, 451.6432, 451.3773, 451.1078, 449.8762, 449.3881),
  Throughput = c(2.985727, 12.978565, 27.684301, 36.887115, 15.758235, 24.225624, 39.292307, 49.061927,
                 30.107971, 30.189820, 29.748838, 29.833396, 29.490712, 29.464104)
)

cubeCenterOptions <- function(order = 3) {
  options <- doeOptions("factorial", response = c("Fatigue", "Throughput"), continuous = c("x1", "x2", "x3"))
  options$highestOrder  <- TRUE
  options$order         <- order
  options$curvatureTest <- TRUE
  options
}
set.seed(123)
cubeCenterResults <- doeRun(cubeCenter, cubeCenterOptions(), view = FALSE)

test_that("2^3 design with center runs: curvature test of both responses", {
  fatigue <- curvatureRow(cubeCenterResults, "Fatigue")
  expect_equal(fatigue[c("nFactorial", "nCenter", "df")], list(nFactorial = 8L, nCenter = 6L, df = 1L))
  expect_equal(fatigue[["meanFactorial"]], 397.1116625, tolerance = 1e-9)
  expect_equal(fatigue[["meanCenter"]], 450.85815, tolerance = 1e-9)
  expect_equal(fatigue[["ss"]], 9904.1, tolerance = 1e-5)
  expect_equal(fatigue[["f"]], 10147, tolerance = 1e-4)
  expect_equal(fatigue[["p"]], 1.828e-09, tolerance = 1e-3)

  throughput <- curvatureRow(cubeCenterResults, "Throughput")
  expect_equal(throughput[["ss"]], 46.850, tolerance = 1e-4)
  expect_equal(throughput[["f"]], 510.55, tolerance = 1e-4)
  expect_equal(throughput[["p"]], 3.156e-06, tolerance = 1e-3)

  for (dep in c("Fatigue", "Throughput")) {
    row       <- curvatureRow(cubeCenterResults, dep)
    reference <- curvatureReference(stats::as.formula(paste(dep, "~ x1 * x2 * x3")), cubeCenter)
    expect_equal(row[["ss"]], reference[["Sum of Sq"]][2], label = dep)
    expect_equal(row[["f"]], reference[["F"]][2], label = dep)
    expect_equal(row[["p"]], reference[["Pr(>F)"]][2], label = dep)
    # the full factorial model fits the factorial runs exactly, so the error is the pure error of the center runs
    isCenter <- cubeCenter$x1 == 0
    y        <- cubeCenter[[dep]]
    expect_equal(row[["ss"]], 8 * 6 * (mean(y[!isCenter]) - mean(y[isCenter]))^2 / 14, label = dep)
    expect_equal(row[["meanFactorial"]], mean(y[!isCenter]), label = dep)
    expect_equal(row[["meanCenter"]], mean(y[isCenter]), label = dep)
    expect_equal(reference[["Res.Df"]][2], 5)
    expect_equal(reference[["RSS"]][2], sum((y[isCenter] - mean(y[isCenter]))^2), label = dep)
  }
})

test_that("2^3 design with center runs: curvature table matches snapshot", {
  jaspTools::expect_snapshot_table(curvatureTable(cubeCenterResults, "Fatigue"), "cube-center-fatigue-curvature")
})

test_that("The ANOVA table says that curvature is not modeled only when the curvature test is not shown", {
  expect_false(curvatureNote %in% anovaNotes(cubeCenterResults, "Fatigue"))
  options <- cubeCenterOptions()
  options$curvatureTest <- FALSE
  results <- doeRun(cubeCenter, options, view = FALSE)
  expect_true(curvatureNote %in% anovaNotes(results, "Fatigue"))
  expect_null(curvatureTable(results, "Fatigue"))
})

test_that("With a main effects model the curvature test uses the error of the model with the center indicator", {
  results   <- doeRun(cubeCenter, cubeCenterOptions(order = 1), view = FALSE)
  row       <- curvatureRow(results, "Throughput")
  reference <- curvatureReference(Throughput ~ x1 + x2 + x3, cubeCenter)
  expect_equal(row[["ss"]], reference[["Sum of Sq"]][2])
  expect_equal(row[["f"]], reference[["F"]][2])
  expect_equal(row[["p"]], reference[["Pr(>F)"]][2])
  expect_match(tableNotes(curvatureTable(results, "Throughput"))[1], "(9 df)", fixed = TRUE)
})

#### Designs the test does not apply to ####
test_that("Without center runs the curvature table gives an error", {
  options <- cubeCenterOptions()
  results <- doeRun(cubeCenter[1:8, ], options, view = FALSE)
  table   <- curvatureTable(results, "Fatigue")
  expect_identical(table[["status"]], "error")
  expect_match(table[["error"]][["errorMessage"]], "no center runs", fixed = TRUE)
})

test_that("With runs at other settings than low, high and center the curvature table gives an error", {
  axial    <- data.frame(x1 = c(-1.5, 1.5), x2 = c(0, 0), x3 = c(0, 0), Fatigue = c(380, 440), Throughput = c(25, 35))
  results  <- doeRun(rbind(cubeCenter, axial), cubeCenterOptions(), view = FALSE)
  table    <- curvatureTable(results, "Fatigue")
  expect_identical(table[["status"]], "error")
  expect_match(table[["error"]][["errorMessage"]], "applies to two-level designs with center runs", fixed = TRUE)
  # the ANOVA table then still says that curvature is not modeled
  expect_true(curvatureNote %in% anovaNotes(results, "Fatigue"))
})

test_that("Without continuous factors the curvature table gives an error", {
  data    <- expand.grid(A = c("low", "high"), B = c("low", "high"), rep = 1:2)
  data$Y  <- c(10, 12, 11, 15, 10.5, 12.5, 11.5, 14.5)
  options <- doeOptions("factorial", response = "Y", discrete = c("A", "B"))
  options$curvatureTest <- TRUE
  results <- doeRun(data[c("A", "B", "Y")], options, view = FALSE)
  table   <- curvatureTable(results, "Y")
  expect_identical(table[["status"]], "error")
  expect_match(table[["error"]][["errorMessage"]], "needs continuous factors", fixed = TRUE)
})

test_that("Center runs that are the only runs of a block give an error", {
  data       <- cubeCenter
  data$Block <- factor(ifelse(data$x1 == 0, "b2", "b1"))
  options    <- doeSet(cubeCenterOptions(order = 1), blocks = "Block")
  results    <- doeRun(data, options, view = FALSE)
  table      <- curvatureTable(results, "Fatigue")
  expect_identical(table[["status"]], "error")
  expect_match(table[["error"]][["errorMessage"]], "cannot be separated from the terms of the model", fixed = TRUE)
})

test_that("A model without error degrees of freedom shows the sum of squares without an F-test", {
  data    <- data.frame(A = c(-1, 1, -1, 1, 0), B = c(-1, -1, 1, 1, 0), Y = c(10, 14, 12, 19, 15))
  options <- doeOptions("factorial", response = "Y", continuous = c("A", "B"))
  options$curvatureTest <- TRUE
  results <- doeRun(data, options, view = FALSE)
  row     <- curvatureRow(results, "Y")
  expect_equal(row[["ss"]], 4 * 1 * (mean(data$Y[1:4]) - 15)^2 / 5)
  expect_identical(row[["f"]], "")
  expect_identical(row[["p"]], "")
  expect_match(tableNotes(curvatureTable(results, "Y")), "There is no F-test", all = FALSE)
})

test_that("The curvature table is not shown for response surface designs", {
  options <- doeOptions("responseSurface", response = "Fatigue", continuous = c("x1", "x2", "x3"))
  options$rsmPredefinedModel <- TRUE
  options$rsmPredefinedTerms <- "linear"
  options$curvatureTest      <- TRUE
  results <- doeRun(cubeCenter, options, view = FALSE)
  expect_null(curvatureTable(results, "Fatigue"))
})

#### Discrete factor and blocks ####
# Center runs are taken at both levels of the discrete factor and in both blocks; the second block has one center run
# less, so the sum of squares is adjusted for the blocks and differs from the contrast between the two means.
set.seed(1)
mixed          <- expand.grid(A = c(-1, 1), B = c(-1, 1), M = c("m1", "m2"), Block = c("b1", "b2"))
mixed          <- rbind(mixed, data.frame(A = 0, B = 0, M = c("m1", "m2", "m1", "m2", "m1"), Block = c("b1", "b1", "b1", "b2", "b2")))
mixed$Y        <- with(mixed, 20 + 3 * A - 2 * B + ifelse(M == "m2", 1, -1) + ifelse(Block == "b2", 0.5, -0.5) -
                         4 * (A == 0) + stats::rnorm(nrow(mixed), sd = 0.5))
mixed$M        <- as.character(mixed$M)
mixed$Block    <- as.character(mixed$Block)

test_that("With a discrete factor and blocks the curvature test is adjusted for the model terms", {
  options <- doeOptions("factorial", response = "Y", continuous = c("A", "B"), discrete = "M", blocks = "Block")
  options$highestOrder  <- TRUE
  options$order         <- 2
  options$curvatureTest <- TRUE
  results <- doeRun(mixed, options, view = FALSE)
  row     <- curvatureRow(results, "Y")

  reference       <- mixed
  reference$M     <- factor(reference$M)
  reference$Block <- factor(reference$Block)
  reference$center <- as.numeric(reference$A == 0 & reference$B == 0)
  comparison <- stats::anova(stats::lm(Y ~ (A + B + M)^2 + Block, reference),
                             stats::lm(Y ~ (A + B + M)^2 + Block + center, reference))
  expect_equal(row[c("nFactorial", "nCenter")], list(nFactorial = 16L, nCenter = 5L))
  expect_equal(row[["ss"]], comparison[["Sum of Sq"]][2])
  expect_equal(row[["f"]], comparison[["F"]][2])
  expect_equal(row[["p"]], comparison[["Pr(>F)"]][2])
  expect_match(tableNotes(curvatureTable(results, "Y")), "adjusted for the terms of the model", all = FALSE)
})
