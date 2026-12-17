context("[Quality Control] DoE Analysis - canonical and ridge analysis")

# Stationary point, eigenanalysis and ridge analysis of a fitted second-order surface. The references are rsm::canonical()
# (without its threshold, which sets small eigenvalues to zero), rsm::steepest() and a direct constrained optimization,
# all computed here. Eigenvectors are unique only up to their sign.

canonicalTables <- function(results, dep) {
  tables <- results[["results"]][[dep]][["collection"]][[paste0(dep, "_canonicalAnalysis")]][["collection"]]
  names(tables) <- sub(paste0("^", dep, "_canonicalAnalysis_"), "", names(tables))
  tables
}
tableRows   <- function(table) do.call(rbind, lapply(table[["data"]], as.data.frame))
footnotes   <- function(table) vapply(table[["footnotes"]], function(note) note[["text"]], character(1))
plainTerms  <- function(x) gsub("\u2009", " ", gsub("\u273B", "*", x, fixed = TRUE), fixed = TRUE) # interaction symbol, thin spaces
factorCols  <- function(rows, prefix, k) unname(as.matrix(rows[paste0(prefix, seq_len(k))]))
sameUpToSign <- function(actual, expected) { # columns of eigenvectors
  signs <- sign(colSums(actual * expected))
  expect_equal(sweep(actual, 2, signs, `*`), expected, tolerance = 1e-6)
}

canonicalOptions <- function(responses, factors, model = "fullQuadratic") {
  options <- doeOptions("responseSurface", response = responses, continuous = factors)
  options$rsmPredefinedModel <- TRUE
  options$rsmPredefinedTerms <- model
  options$canonicalAnalysis  <- TRUE
  options$ridgeAnalysis      <- TRUE
  options$ridgeAnalysisMaxRadius <- 2
  options$ridgeAnalysisStep      <- 0.25
  options$ridgeAnalysisGoal      <- "maximize"
  options
}

# canonical analysis by rsm in coded units
rsmCanonical <- function(data, response, factors) {
  fit <- rsm::rsm(stats::as.formula(sprintf("%s ~ SO(%s)", response, paste(factors, collapse = ", "))), data = data)
  list(fit = fit, canonical = rsm::canonical(fit, threshold = 0))
}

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
ccdFactors <- c("x1", "x2", "x3")

set.seed(1)
ccdResults <- doeRun(faceCentredCcd, canonicalOptions(c("Fatigue", "Throughput"), ccdFactors), view = FALSE)

test_that("Face-centred CCD: one set of canonical analysis tables per response", {
  for (dep in c("Fatigue", "Throughput"))
    expect_setequal(names(canonicalTables(ccdResults, dep)), c("stationaryPoint", "eigenanalysis", "ridgeAnalysis"))
})

test_that("Face-centred CCD: stationary points and eigenvalues of both responses (saddle points outside the region)", {
  expected <- list(
    Fatigue    = list(x0 = c(0.935399, -1.262862, 2.339012), eigenvalues = c(3.052129, -14.139185, -42.060942)),
    Throughput = list(x0 = c(1.64935, 3.25744, -13.60325),   eigenvalues = c(0.2060747, -1.9277417, -2.0131133)))
  for (dep in names(expected)) {
    tables     <- canonicalTables(ccdResults, dep)
    stationary <- tableRows(tables[["stationaryPoint"]])
    eigen      <- tableRows(tables[["eigenanalysis"]])
    # the reference values come from the responses as given here, with fewer digits
    expect_equal(drop(factorCols(stationary, "coded", 3)), expected[[dep]][["x0"]], tolerance = 1e-4)
    expect_equal(eigen[["eigenvalue"]], expected[[dep]][["eigenvalues"]], tolerance = 1e-5)
    expect_identical(stationary[["type"]], "Saddle point")
    expect_true(any(grepl("lies outside the range of the runs", footnotes(tables[["stationaryPoint"]]), fixed = TRUE)))
    # coded and uncoded units are the same: the factors are already coded
    expect_equal(factorCols(stationary, "uncoded", 3), factorCols(stationary, "coded", 3))
  }
})

test_that("Face-centred CCD: canonical analysis equals rsm::canonical() and the fitted response at the stationary point", {
  for (dep in c("Fatigue", "Throughput")) {
    reference  <- rsmCanonical(faceCentredCcd, dep, ccdFactors)
    tables     <- canonicalTables(ccdResults, dep)
    stationary <- tableRows(tables[["stationaryPoint"]])
    eigen      <- tableRows(tables[["eigenanalysis"]])
    expect_equal(drop(factorCols(stationary, "coded", 3)), unname(reference[["canonical"]][["xs"]]), tolerance = 1e-8)
    expect_equal(eigen[["eigenvalue"]], reference[["canonical"]][["eigen"]][["values"]], tolerance = 1e-8)
    sameUpToSign(t(factorCols(eigen, "vector", 3)), unname(reference[["canonical"]][["eigen"]][["vectors"]]))
    x0         <- as.data.frame(as.list(reference[["canonical"]][["xs"]]))
    prediction <- stats::predict(reference[["fit"]], newdata = x0, se.fit = TRUE)
    expect_equal(stationary[["fit"]], unname(prediction[["fit"]]), tolerance = 1e-8)
    expect_equal(stationary[["se"]], unname(prediction[["se.fit"]]), tolerance = 1e-8)
  }
})

test_that("Face-centred CCD: canonical analysis tables match snapshots", {
  tables <- canonicalTables(ccdResults, "Fatigue")
  jaspTools::expect_snapshot_table(tables[["stationaryPoint"]], "canonical-face-centred-ccd-stationary-point")
  jaspTools::expect_snapshot_table(tables[["eigenanalysis"]], "canonical-face-centred-ccd-eigenanalysis")
  jaspTools::expect_snapshot_table(tables[["ridgeAnalysis"]], "canonical-face-centred-ccd-ridge-analysis")
})

#### Ridge analysis ####
# the highest (lowest) fitted response on the sphere of radius r, by a direct search over the sphere
directRidgeOptimum <- function(fit, factors, radius, goal) {
  sign    <- if (goal == "maximize") 1 else -1
  surface <- function(x) unname(stats::predict(fit, newdata = as.data.frame(as.list(stats::setNames(x, factors)))))
  onSphere <- function(u) radius * u / sqrt(sum(u^2))
  set.seed(1)
  starts <- c(lapply(seq_along(factors), function(i) replace(numeric(length(factors)), i, 1)),
              lapply(seq_along(factors), function(i) replace(numeric(length(factors)), i, -1)),
              lapply(1:20, function(i) stats::rnorm(length(factors))))
  fits <- lapply(starts, function(start) stats::optim(start, function(u) -sign * surface(onSphere(u)), method = "BFGS",
                                                     control = list(reltol = 1e-14, maxit = 1000)))
  best <- fits[[which.min(vapply(fits, `[[`, numeric(1), "value"))]]
  list(x = onSphere(best[["par"]]), fit = surface(onSphere(best[["par"]])))
}

test_that("Face-centred CCD: the ridge path lies on the spheres and equals a direct constrained optimization", {
  for (dep in c("Fatigue", "Throughput")) {
    reference <- rsmCanonical(faceCentredCcd, dep, ccdFactors)[["fit"]]
    rows      <- tableRows(canonicalTables(ccdResults, dep)[["ridgeAnalysis"]])
    x         <- factorCols(rows, "coded", 3)
    expect_equal(rows[["radius"]], seq(0, 2, by = 0.25))
    expect_equal(sqrt(rowSums(x^2)), rows[["radius"]], tolerance = 1e-8)
    for (i in which(rows[["radius"]] > 0)) {
      direct <- directRidgeOptimum(reference, ccdFactors, rows[["radius"]][i], "maximize")
      expect_equal(rows[["fit"]][i], direct[["fit"]], tolerance = 1e-8)
      expect_equal(x[i, ], direct[["x"]], tolerance = 1e-4)
    }
    expect_equal(rows[["fit"]], unname(stats::predict(reference, newdata = stats::setNames(as.data.frame(x), ccdFactors))),
                 tolerance = 1e-8)
  }
})

test_that("Face-centred CCD: the ridge path equals rsm::steepest() (which rounds to 3 decimals), also when minimizing", {
  for (goal in c("maximize", "minimize")) {
    options <- canonicalOptions("Fatigue", ccdFactors)
    options$ridgeAnalysisGoal      <- goal
    options$ridgeAnalysisMaxRadius <- 1.7
    options$ridgeAnalysisStep      <- 0.5 # the maximum radius is added as the last row
    set.seed(1)
    results   <- doeRun(faceCentredCcd, options, view = FALSE)
    rows      <- tableRows(canonicalTables(results, "Fatigue")[["ridgeAnalysis"]])
    expect_equal(rows[["radius"]], c(0, 0.5, 1, 1.5, 1.7))
    reference <- utils::capture.output(path <- rsm::steepest(rsmCanonical(faceCentredCcd, "Fatigue", ccdFactors)[["fit"]],
                                                             dist = rows[["radius"]], descent = goal == "minimize"))
    expect_equal(factorCols(rows, "coded", 3), unname(as.matrix(path[ccdFactors])), tolerance = 1e-3)
    expect_equal(rows[["fit"]], path[["yhat"]], tolerance = 1e-3)
    expect_match(footnotes(canonicalTables(results, "Fatigue")[["ridgeAnalysis"]])[1],
                 if (goal == "maximize") "highest predicted response" else "lowest predicted response")
  }
})

#### Uncoded units: the same design with the factors in physical units ####
test_that("Face-centred CCD in physical units: coded results unchanged, uncoded coordinates transform back", {
  centers    <- c(x1 = 150, x2 = 20, x3 = 1)
  halfRanges <- c(x1 = 25, x2 = 5, x3 = 0.5)
  physical   <- faceCentredCcd
  for (factor in ccdFactors)
    physical[[factor]] <- centers[[factor]] + halfRanges[[factor]] * faceCentredCcd[[factor]]
  for (codeFactors in c(TRUE, FALSE)) { # the analysis is in coded units whatever the display units
    options <- canonicalOptions("Fatigue", ccdFactors)
    options$codeFactors <- codeFactors
    set.seed(1)
    results <- doeRun(physical, options, view = FALSE)
    tables  <- canonicalTables(results, "Fatigue")
    coded   <- canonicalTables(ccdResults, "Fatigue")
    for (name in c("stationaryPoint", "ridgeAnalysis")) {
      rows      <- tableRows(tables[[name]])
      codedRows <- tableRows(coded[[name]])
      expect_equal(factorCols(rows, "coded", 3), factorCols(codedRows, "coded", 3), tolerance = 1e-8)
      expect_equal(factorCols(rows, "uncoded", 3),
                   sweep(sweep(factorCols(rows, "coded", 3), 2, halfRanges, `*`), 2, centers, `+`), tolerance = 1e-8)
      expect_equal(rows[["fit"]], codedRows[["fit"]], tolerance = 1e-8)
    }
    expect_equal(tableRows(tables[["eigenanalysis"]]), tableRows(coded[["eigenanalysis"]]), tolerance = 1e-8)
  }
})

#### Box-Behnken design (3 factors, 1 center run) ####
test_that("Box-Behnken design: saddle point far outside the region, with an eigenvalue close to zero", {
  boxBehnken <- data.frame(x1 = c(-1, 1, -1, 1, -1, 1, -1, 1, 0, 0, 0, 0, 0),
                           x2 = c(-1, -1, 1, 1, 0, 0, 0, 0, -1, 1, -1, 1, 0),
                           x3 = c(0, 0, 0, 0, -1, -1, 1, 1, -1, -1, 1, 1, 0),
                           y  = c(72, 78, 69, 85, 65, 81, 62, 88, 70, 76, 74, 79, 75))
  set.seed(1)
  results    <- doeRun(boxBehnken, canonicalOptions("y", ccdFactors), view = FALSE)
  tables     <- canonicalTables(results, "y")
  stationary <- tableRows(tables[["stationaryPoint"]])
  eigen      <- tableRows(tables[["eigenanalysis"]])
  expect_equal(drop(factorCols(stationary, "coded", 3)), c(-29.5, 35.90625, -36.15625), tolerance = 1e-8)
  expect_equal(eigen[["eigenvalue"]], c(1.96146352, 0.03010902, -2.11657254), tolerance = 1e-7)
  sameUpToSign(t(factorCols(eigen, "vector", 3)),
               matrix(c(-0.6509797, -0.7219978, -0.2344025, 0.4890419, -0.6350641, 0.5979395, 0.5805717, -0.2746138, -0.7665010), 3))
  expect_identical(stationary[["type"]], "Saddle point")
  expect_true(any(grepl("lies outside the range of the runs", footnotes(tables[["stationaryPoint"]]), fixed = TRUE)))
  expect_true(any(grepl("The eigenvalue of w2 is close to zero", footnotes(tables[["eigenanalysis"]]), fixed = TRUE)))
  reference <- rsmCanonical(boxBehnken, "y", ccdFactors)[["canonical"]]
  expect_equal(drop(factorCols(stationary, "coded", 3)), unname(reference[["xs"]]), tolerance = 1e-8)
})

#### Rotatable central composite design (2 factors, axial runs at 1.414214) ####
test_that("Rotatable CCD with the cube at -1/1: the stationary point is a minimum inside the region", {
  rotatableCcd <- data.frame(x1 = c(-1, 1, -1, 1, 0, -1.414214, 1.414214, 0, 0, 0),
                             x2 = c(-1, -1, 1, 1, 0, 0, 0, -1.414214, 1.414214, 0),
                             y  = c(54, 62, 50, 68, 48, 74, 52, 64, 58, 49))
  options <- canonicalOptions("y", c("x1", "x2"))
  options$codeFactorsMethod      <- "manual"
  options$codeFactorsManualTable <- list(list(predictors = "x1", lowValue = "-1", highValue = "1"),
                                         list(predictors = "x2", lowValue = "-1", highValue = "1"))
  set.seed(1)
  results    <- doeRun(rotatableCcd, options, view = FALSE)
  tables     <- canonicalTables(results, "y")
  stationary <- tableRows(tables[["stationaryPoint"]])
  eigen      <- tableRows(tables[["eigenanalysis"]])
  expect_equal(drop(factorCols(stationary, "coded", 2)), c(0.03702657, 0.06679942), tolerance = 1e-6)
  expect_equal(eigen[["eigenvalue"]], c(7.221291, 4.528709), tolerance = 1e-6)
  sameUpToSign(t(factorCols(eigen, "vector", 2)), matrix(c(-0.8280672, -0.5606288, 0.5606288, -0.8280672), 2))
  expect_identical(stationary[["type"]], "Minimum")
  expect_false(any(grepl("outside the range of the runs", footnotes(tables[["stationaryPoint"]]), fixed = TRUE)))
  # the runs reach 1.414214 from the center, so the radii above that extrapolate
  expect_true(any(grepl("Radii larger than 1.41421", footnotes(tables[["ridgeAnalysis"]]), fixed = TRUE)))
})

#### Models without a unique stationary point or second-order surface ####
# A 3 x 3 factorial with two center runs whose responses differ by +-0.1: that difference is orthogonal to all model
# columns, so the coefficients are those of the noiseless surface, and the fit is not exact.
ridgeData <- function(surface) {
  data   <- rbind(expand.grid(x1 = -1:1, x2 = -1:1), data.frame(x1 = 0, x2 = 0))
  data$y <- with(data, surface(x1, x2)) + c(rep(0, 4), -0.1, rep(0, 4), 0.1)
  data
}

test_that("A surface with a line of stationary points is a stationary ridge; the point closest to the center is shown", {
  data <- ridgeData(function(x1, x2) 5 - (x1 - x2)^2) # stationary along x1 = x2
  set.seed(1)
  results    <- doeRun(data, canonicalOptions("y", c("x1", "x2")), view = FALSE)
  tables     <- canonicalTables(results, "y")
  stationary <- tableRows(tables[["stationaryPoint"]])
  expect_identical(stationary[["type"]], "Stationary ridge")
  expect_equal(drop(factorCols(stationary, "coded", 2)), c(0, 0), tolerance = 1e-8)
  expect_equal(stationary[["fit"]], 5, tolerance = 1e-8)
  expect_equal(tableRows(tables[["eigenanalysis"]])[["eigenvalue"]], c(0, -2), tolerance = 1e-8)
  expect_true(any(grepl("stationary points form a line or plane", footnotes(tables[["stationaryPoint"]]), fixed = TRUE)))
  # on each sphere, the highest response is on the ridge line, and either direction along it is optimal
  ridge <- tableRows(tables[["ridgeAnalysis"]])
  x     <- factorCols(ridge, "coded", 2)
  expect_equal(x[, 1], x[, 2], tolerance = 1e-8)
  expect_equal(ridge[["fit"]], rep(5, nrow(ridge)), tolerance = 1e-8)
  expect_true(any(grepl("the optimum is not unique", footnotes(tables[["ridgeAnalysis"]]), fixed = TRUE)))
})

test_that("A surface without a stationary point is a rising ridge and has no stationary point", {
  data <- ridgeData(function(x1, x2) 5 + 2 * x1 + x2 - x1^2) # rises along x2 forever
  set.seed(1)
  results    <- doeRun(data, canonicalOptions("y", c("x1", "x2")), view = FALSE)
  tables     <- canonicalTables(results, "y")
  stationary <- tableRows(tables[["stationaryPoint"]])
  expect_identical(stationary[["type"]], "Rising or falling ridge")
  expect_true(all(unlist(stationary[c("coded1", "coded2", "uncoded1", "uncoded2", "fit", "se")]) == "")) # empty cells
  expect_true(any(grepl("has no stationary point", footnotes(tables[["stationaryPoint"]]), fixed = TRUE)))
  # the ridge path heads for x1 = 1 and then along x2
  ridge <- tableRows(tables[["ridgeAnalysis"]])
  expect_equal(sqrt(rowSums(factorCols(ridge, "coded", 2)^2)), ridge[["radius"]], tolerance = 1e-8)
})

test_that("Canonical analysis is not available without squared terms", {
  set.seed(1)
  results <- doeRun(faceCentredCcd, canonicalOptions("Fatigue", ccdFactors, model = "linearAndInteractions"), view = FALSE)
  tables  <- canonicalTables(results, "Fatigue")
  expect_named(tables, "stationaryPoint")
  expect_identical(tables[["stationaryPoint"]][["error"]][["errorMessage"]],
                   "Canonical analysis is not available: the model has no squared terms of continuous factors, so it does not describe a second-order surface.")
})

test_that("Canonical analysis is not available with terms of higher than second order", {
  options <- canonicalOptions("Fatigue", ccdFactors)
  options$rsmPredefinedModel <- FALSE
  options$modelTerms   <- c(lapply(ccdFactors, function(factor) list(components = factor)), list(list(components = ccdFactors)),
                            lapply(utils::combn(ccdFactors, 2, simplify = FALSE), function(pair) list(components = pair)))
  options$squaredTerms <- ccdFactors
  set.seed(1)
  results <- doeRun(faceCentredCcd, options, view = FALSE)
  expect_identical(plainTerms(canonicalTables(results, "Fatigue")[["stationaryPoint"]][["error"]][["errorMessage"]]),
                   "Canonical analysis is not available: the model has terms of higher than second order in the continuous factors (x1 * x2 * x3).")
})

test_that("Without interactions, the analysis describes the fitted surface with these terms at zero", {
  set.seed(1)
  results    <- doeRun(faceCentredCcd, canonicalOptions("Fatigue", ccdFactors, model = "linearAndSquared"), view = FALSE)
  tables     <- canonicalTables(results, "Fatigue")
  fit        <- stats::lm(Fatigue ~ x1 + x2 + x3 + I(x1^2) + I(x2^2) + I(x3^2), data = faceCentredCcd)
  b          <- stats::coef(fit)[c("x1", "x2", "x3")]
  bSquared   <- stats::coef(fit)[c("I(x1^2)", "I(x2^2)", "I(x3^2)")]
  stationary <- tableRows(tables[["stationaryPoint"]])
  expect_equal(drop(factorCols(stationary, "coded", 3)), unname(-b / (2 * bSquared)), tolerance = 1e-8)
  expect_equal(sort(tableRows(tables[["eigenanalysis"]])[["eigenvalue"]]), sort(unname(bSquared)), tolerance = 1e-8)
  expect_true(any(grepl("in which these terms are zero: x1 * x2, x1 * x3, x2 * x3",
                        plainTerms(footnotes(tables[["stationaryPoint"]])), fixed = TRUE)))
})

#### A discrete factor: the analysis is of the response averaged over its levels ####
test_that("With a discrete factor, the analysis is of the surface averaged over its levels", {
  set.seed(42)
  design <- faceCentredCcd[ccdFactors]
  data   <- rbind(cbind(design, D = "a"), cbind(design, D = "b"), cbind(design, D = "c"))
  data$y <- with(data, 50 + 3 * x1 - 2 * x2 + x3 - 4 * x1^2 - 3 * x2^2 - 2 * x3^2 + x1 * x2 +
                   ifelse(D == "a", 2 * x1, ifelse(D == "b", -x2, 0)) + stats::rnorm(nrow(data), sd = 0.5))
  options <- canonicalOptions("y", ccdFactors)
  options <- doeSet(options, discrete = "D")
  set.seed(1)
  results <- doeRun(data, options, view = FALSE)
  tables  <- canonicalTables(results, "y")

  # sum-to-zero contrasts: the contrasts of D average to zero over its levels, so the averaged surface has the coefficients
  # of the continuous terms
  reference <- stats::lm(y ~ (x1 + x2 + x3 + D)^2 + I(x1^2) + I(x2^2) + I(x3^2), data = transform(data, D = factor(D)),
                         contrasts = list(D = "contr.sum"))
  coefs <- stats::coef(reference)
  b     <- coefs[ccdFactors]
  B     <- diag(coefs[sprintf("I(%s^2)", ccdFactors)])
  B[1, 2] <- B[2, 1] <- coefs[["x1:x2"]] / 2
  B[1, 3] <- B[3, 1] <- coefs[["x1:x3"]] / 2
  B[2, 3] <- B[3, 2] <- coefs[["x2:x3"]] / 2
  stationary <- tableRows(tables[["stationaryPoint"]])
  expect_equal(drop(factorCols(stationary, "coded", 3)), unname(drop(-0.5 * solve(B, b))), tolerance = 1e-8)
  expect_equal(tableRows(tables[["eigenanalysis"]])[["eigenvalue"]], eigen(B, symmetric = TRUE)[["values"]], tolerance = 1e-8)
  expect_identical(stationary[["type"]], "Maximum")
  expect_true(any(grepl("averaged over the levels of the discrete factors and blocks (D).",
                        footnotes(tables[["stationaryPoint"]]), fixed = TRUE)))
  # the predicted response is the average of the predictions at the levels of D
  x0       <- stats::setNames(as.list(drop(factorCols(stationary, "coded", 3))), ccdFactors)
  atLevels <- stats::predict(reference, newdata = data.frame(x0, D = factor(c("a", "b", "c"))))
  expect_equal(stationary[["fit"]], mean(atLevels), tolerance = 1e-8)
})

test_that("Canonical analysis is only shown for response surface designs", {
  options <- doeOptions("factorial", response = "Fatigue", continuous = ccdFactors)
  options$canonicalAnalysis <- TRUE
  set.seed(1)
  results <- doeRun(faceCentredCcd, options, view = FALSE)
  expect_null(results[["results"]][["Fatigue"]][["collection"]][["Fatigue_canonicalAnalysis"]])
})
