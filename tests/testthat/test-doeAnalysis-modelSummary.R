context("[Quality Control] DoE Analysis - model summary")

# Adjusted R² can be negative (the model explains less than its terms cost) and is shown as it is. Predictive R² is
# still shown as 0 when 1 - PRESS / total sum of squares is negative.

summaryRow <- function(results, dep) results[["results"]][[dep]][["collection"]][[paste0(dep, "_tableSummary")]][["data"]][[1]]
pressRsq   <- function(fit) 1 - sum((stats::residuals(fit) / (1 - stats::hatvalues(fit)))^2) / sum((fit$model[[1]] - mean(fit$model[[1]]))^2)

fullQuadraticOptions <- function(factors) {
  options <- doeOptions("responseSurface", response = "y", continuous = factors)
  options$rsmPredefinedModel <- TRUE
  options$rsmPredefinedTerms <- "fullQuadratic"
  options
}

test_that("Rotatable central composite design, two factors: negative adjusted R² is shown", {
  data <- data.frame(x1 = c(-1, 1, -1, 1, 0, -1.414214, 1.414214, 0, 0, 0),
                     x2 = c(-1, -1, 1, 1, 0, 0, 0, -1.414214, 1.414214, 0),
                     y  = c(54, 62, 50, 68, 48, 74, 52, 64, 58, 49))
  results   <- doeRun(data, fullQuadraticOptions(c("x1", "x2")), view = FALSE)
  row       <- summaryRow(results, "y")
  reference <- stats::lm(y ~ x1 + x2 + x1:x2 + I(x1^2) + I(x2^2), data)
  expect_equal(row[["rsq"]], 0.3666, tolerance = 1e-3)
  expect_equal(row[["adjrsq"]], -0.4251, tolerance = 1e-3)
  expect_equal(row[["adjrsq"]], summary(reference)[["adj.r.squared"]])
  expect_lt(pressRsq(reference), 0)
  expect_equal(row[["predrsq"]], 0)
})

test_that("Box-Behnken design, three factors: R² and adjusted R² of the full quadratic model", {
  data <- data.frame(x1 = c(-1, 1, -1, 1, -1, 1, -1, 1, 0, 0, 0, 0, 0),
                     x2 = c(-1, -1, 1, 1, 0, 0, 0, 0, -1, 1, -1, 1, 0),
                     x3 = c(0, 0, 0, 0, -1, -1, 1, 1, -1, -1, 1, 1, 0),
                     y  = c(72, 78, 69, 85, 65, 81, 62, 88, 70, 76, 74, 79, 75))
  results   <- doeRun(data, fullQuadraticOptions(c("x1", "x2", "x3")), view = FALSE)
  row       <- summaryRow(results, "y")
  reference <- stats::lm(y ~ (x1 + x2 + x3)^2 + I(x1^2) + I(x2^2) + I(x3^2), data)
  expect_equal(row[["rsq"]], 0.9147, tolerance = 1e-3)
  expect_equal(row[["adjrsq"]], 0.6587, tolerance = 1e-3)
  expect_equal(row[["adjrsq"]], summary(reference)[["adj.r.squared"]])
  expect_equal(row[["predrsq"]], max(0, pressRsq(reference)))
})
