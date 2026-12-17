#
# Copyright (C) 2013-2026 University of Amsterdam
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 2 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.
#

# Kriging (Gaussian process) surrogate of a response and Bayesian optimization: the analysis fits the surrogate to the
# runs in the data and suggests the next run(s) by maximizing an acquisition function. The user runs the suggestions,
# appends the results to the data, and the analysis updates. Inputs are scaled to [0, 1] over the search region.

.doeSurrogateModelDependencies <- c("response", "inputs", "covarianceType", "nuggetEstimate", "trendType", "searchBounds",
                                    "setSeed", "seed", "randomSeed")
.doeSurrogateAcquisitionDependencies <- c(.doeSurrogateModelDependencies, "linearConstraints", "acquisitionFunction", "goal",
                                          "eiExploration", "ucbBeta", "numberOfSuggestions", "candidatePoints")
.doeSurrogatePlotSettings <- c("plotHorizontalInput", "plotVerticalInput", "plotOtherInputsAt", "plotGridPoints")

#' @export
doeSurrogateOptimizationInternal <- function(jaspResults, dataset = NULL, options, ...) {

  ready <- options[["response"]] != "" && length(options[["inputs"]]) >= 1

  if (ready) {
    dataset  <- .doeSurrogateReadData(dataset, options)
    .doeSurrogateCheckErrors(dataset, options)
    settings <- .doeSurrogateSettings(dataset, options)
    .doeSurrogateFitState(jaspResults, dataset, options, settings)
    .doeSurrogateAcquisitionState(jaspResults, options, settings)
  }

  .doeSurrogateModelSummaryTable(jaspResults, options, ready)
  .doeSurrogateSuggestionsTable(jaspResults, options, ready)
  .doeSurrogateHyperparameterTable(jaspResults, options, ready)
  .doeSurrogateLeaveOneOutTable(jaspResults, options, ready)
  .doeSurrogatePlots(jaspResults, options, ready)
}

#### Data and settings ####

.doeSurrogateReadData <- function(dataset, options) {
  columns <- c(options[["response"]], unlist(options[["inputs"]]))
  if (is.null(dataset))
    dataset <- .readDataSetToEnd(columns.as.numeric = columns)
  dataset  <- dataset[, columns, drop = FALSE]
  complete <- stats::complete.cases(dataset)
  # runs keep their row number in the data, which the infill-path and convergence plots show
  rowNumbers <- which(complete)
  dataset    <- dataset[complete, , drop = FALSE]
  attr(dataset, "rowNumbers")  <- rowNumbers
  attr(dataset, "rowsDropped") <- sum(!complete)
  return(dataset)
}

# number of parameters of the Kriging model: trend coefficients, one range per input, process variance, nugget
.doeSurrogateNumberOfParameters <- function(numberOfInputs, trendType, nuggetEstimate) {
  nTrend <- if (trendType == "linear") 1 + numberOfInputs else 1
  nTrend + numberOfInputs + 1 + nuggetEstimate
}

.doeSurrogateCheckErrors <- function(dataset, options) {
  inputs <- unlist(options[["inputs"]])
  .hasErrors(
    dataset              = dataset,
    type                 = c("infinity", "variance"),
    infinity.target      = c(options[["response"]], inputs),
    variance.target      = c(options[["response"]], inputs),
    variance.equalTo     = 0,
    exitAnalysisIfErrors = TRUE
  )

  nParameters <- .doeSurrogateNumberOfParameters(length(inputs), options[["trendType"]], options[["nuggetEstimate"]])
  if (nrow(dataset) <= nParameters)
    .quitAnalysis(gettextf("The Kriging model has %1$i parameters (trend, ranges, process variance and nugget, if estimated), so it needs at least %2$i complete runs; the data have %3$i. Add runs, or simplify the model (constant trend, no nugget).",
                           as.integer(nParameters), as.integer(nParameters + 1), nrow(dataset)))

  if (!options[["nuggetEstimate"]] && anyDuplicated(dataset[, inputs, drop = FALSE]) > 0)
    .quitAnalysis(gettext("Some runs have identical input settings. A Kriging model without a nugget interpolates the data and cannot fit repeated runs. Select 'Estimate nugget (noisy response)' to model the variation between repeated runs, or remove the duplicated runs."))
}

# Search bounds, linear constraints and the seed; the text fields are validated here
.doeSurrogateSettings <- function(dataset, options) {
  inputs  <- unlist(options[["inputs"]])
  decoded <- jaspBase::decodeColNames(inputs)
  bounds  <- .doeSurrogateSearchBounds(dataset, options, inputs, decoded)
  constraints <- try(.doeParseLinearConstraints(options[["linearConstraints"]], decoded), silent = TRUE)
  if (isTryError(constraints))
    .quitAnalysis(.extractErrorMessage(constraints))
  list(
    inputs      = inputs,
    inputNames  = decoded,
    lower       = bounds[["lower"]],
    upper       = bounds[["upper"]],
    constraints = constraints,
    seed        = .doeGetSeed(options)
  )
}

.doeSurrogateSearchBounds <- function(dataset, options, inputs, decoded) {
  boundRows <- options[["searchBounds"]]
  boundVars <- vapply(boundRows, function(row) row[["variable"]], character(1))
  lower <- upper <- numeric(length(inputs))
  for (i in seq_along(inputs)) {
    row <- boundRows[[match(inputs[i], boundVars)]]
    observed <- range(dataset[[inputs[i]]])
    lower[i] <- .doeSurrogateParseBound(row[["lowerSearchBound"]], observed[1], decoded[i], lowerBound = TRUE)
    upper[i] <- .doeSurrogateParseBound(row[["upperSearchBound"]], observed[2], decoded[i], lowerBound = FALSE)
    if (lower[i] >= upper[i])
      .quitAnalysis(gettextf("The lower search bound of %1$s (%2$s) must be smaller than its upper search bound (%3$s).",
                             decoded[i], format(lower[i]), format(upper[i])))
  }
  list(lower = lower, upper = upper)
}

# an empty field means the observed minimum or maximum; otherwise a decimal number (no hexadecimal, Inf or NaN)
.doeSurrogateParseBound <- function(text, observed, inputName, lowerBound) {
  text <- trimws(gsub("\u2212", "-", text))
  if (text == "")
    return(observed)
  value <- if (grepl("^[-+]?([0-9]+\\.?[0-9]*|\\.[0-9]+)([eE][-+]?[0-9]+)?$", text)) as.numeric(text) else NA
  if (is.na(value) || !is.finite(value)) {
    if (lowerBound)
      .quitAnalysis(gettextf("The lower search bound of %1$s ('%2$s') is not a finite number. Enter a number such as 0 or 2.5, or leave the field empty for the smallest observed value.", inputName, text))
    .quitAnalysis(gettextf("The upper search bound of %1$s ('%2$s') is not a finite number. Enter a number such as 10 or 2.5, or leave the field empty for the largest observed value.", inputName, text))
  }
  return(value)
}

#### Linear constraints ####

# Parses linear inequality constraints such as "x1 + 2*x2 <= 5; x1 - x2 >= -1" into A %*% x <= b (original units).
# A small tokenizer reads numbers, input names, + - * / and one comparison per constraint; the text is never evaluated.
# Names with spaces or symbols can be written as they are or between backticks. Returns NULL for an empty text.
.doeParseLinearConstraints <- function(text, inputNames) {
  pieces <- trimws(strsplit(text, "[;\n]")[[1]])
  pieces <- pieces[pieces != ""]
  if (length(pieces) == 0)
    return(NULL)

  A <- matrix(0, nrow = length(pieces), ncol = length(inputNames))
  b <- numeric(length(pieces))
  for (i in seq_along(pieces)) {
    parsed <- .doeParseOneConstraint(pieces[i], inputNames)
    A[i, ] <- parsed[["coefficients"]]
    b[i]   <- parsed[["bound"]]
  }
  list(A = A, b = b, labels = pieces)
}

# apply f to the parts of text that are not between backticks (input names between backticks are kept as they are)
.doeOutsideBackticks <- function(text, f) {
  quoted <- gregexpr("`[^`]*`", text)
  regmatches(text, quoted, invert = TRUE) <- list(f(regmatches(text, quoted, invert = TRUE)[[1]]))
  text
}

.doeParseOneConstraint <- function(constraint, inputNames) {
  normalized <- .doeOutsideBackticks(constraint, function(x) gsub("\u2212", "-", gsub("\u2264", "<=", gsub("\u2265", ">=", x))))
  # the same text with the names between backticks blanked out, to find commas and the comparison outside the names
  masked <- normalized
  quoted <- gregexpr("`[^`]*`", masked)
  regmatches(masked, quoted) <- list(vapply(regmatches(masked, quoted)[[1]], function(name) strrep("_", nchar(name)), character(1)))
  if (grepl(",", masked, fixed = TRUE))
    stop(gettextf("The constraint '%s' contains a comma. Separate several constraints by semicolons and use a point as decimal separator, e.g. x1 + x2 <= 2.5; x1 - x2 >= -1.", constraint), call. = FALSE)
  comparison <- gregexpr("<=|>=|==|=<|=>|<|>|=", masked)[[1]]
  if (comparison[1] == -1 || length(comparison) != 1)
    stop(gettextf("The constraint '%s' needs exactly one comparison, <= or >=, e.g. x1 + x2 <= 5.", constraint), call. = FALSE)
  operator <- regmatches(normalized, list(comparison))[[1]]
  if (operator %in% c("=", "=="))
    stop(gettextf("The constraint '%s' is an equality. Only inequalities (<= or >=) are possible; to fix an input, set its lower and upper search bound close together.", constraint), call. = FALSE)

  start <- as.integer(comparison)
  lhs   <- .doeParseLinearExpression(substr(normalized, 1, start - 1), inputNames, constraint)
  rhs   <- .doeParseLinearExpression(substr(normalized, start + attr(comparison, "match.length"), nchar(normalized)), inputNames, constraint)

  # lhs - rhs <= 0 for "<", ">= 0" for ">"; strict and non-strict inequalities are treated alike
  coefficients <- lhs[["coefficients"]] - rhs[["coefficients"]]
  constant     <- lhs[["constant"]] - rhs[["constant"]]
  if (all(coefficients == 0))
    stop(gettextf("The constraint '%s' does not contain any input.", constraint), call. = FALSE)
  if (operator %in% c(">=", "=>", ">"))
    return(list(coefficients = -coefficients, bound = constant))
  return(list(coefficients = coefficients, bound = -constant))
}

.doeTokenizeLinearExpression <- function(text, inputNames, constraint) {
  tokens <- list()
  # longest names first, so that an input called "x10" is not read as "x1" followed by "0"; a name that is a number is
  # read as that number, so such an input must be written between backticks
  isNumber      <- grepl("^([0-9]+\\.?[0-9]*|\\.[0-9]+)([eE][-+]?[0-9]+)?$", inputNames)
  namesByLength <- inputNames[!isNumber][order(nchar(inputNames[!isNumber]), decreasing = TRUE)]
  isNameChar    <- function(ch) grepl("^[[:alnum:]_.]$", ch)
  position      <- 1
  n             <- nchar(text)
  while (position <= n) {
    rest <- substr(text, position, n)
    ch   <- substr(rest, 1, 1)
    if (grepl("^[[:space:]]$", ch)) {
      position <- position + 1
      next
    }
    if (ch %in% c("+", "-", "*", "/")) {
      tokens[[length(tokens) + 1]] <- list(type = "operator", value = ch)
      position <- position + 1
      next
    }
    if (ch == "`") {
      closing <- regexpr("`", substr(rest, 2, nchar(rest)), fixed = TRUE)
      if (closing == -1)
        stop(gettextf("The constraint '%s' has an opening backtick without a closing one.", constraint), call. = FALSE)
      name <- substr(rest, 2, closing)
      if (!name %in% inputNames)
        stop(gettextf("The constraint '%1$s' contains '%2$s', which is not one of the inputs (%3$s).",
                      constraint, name, paste(inputNames, collapse = ", ")), call. = FALSE)
      tokens[[length(tokens) + 1]] <- list(type = "name", value = match(name, inputNames))
      position <- position + closing + 1
      next
    }
    matched <- FALSE
    for (name in namesByLength) {
      len <- nchar(name)
      if (substr(rest, 1, len) == name) {
        following <- substr(rest, len + 1, len + 1)
        if (following != "" && isNameChar(substr(name, len, len)) && isNameChar(following))
          next # only a prefix of a longer word
        tokens[[length(tokens) + 1]] <- list(type = "name", value = match(name, inputNames))
        position <- position + len
        matched  <- TRUE
        break
      }
    }
    if (matched)
      next
    number <- regmatches(rest, regexpr("^([0-9]+\\.?[0-9]*|\\.[0-9]+)([eE][-+]?[0-9]+)?", rest))
    if (length(number) == 1) {
      tokens[[length(tokens) + 1]] <- list(type = "number", value = as.numeric(number))
      position <- position + nchar(number)
      next
    }
    word <- regmatches(rest, regexpr("^[[:alnum:]_.]+", rest))
    if (length(word) == 1 && grepl("[[:alpha:]]", word))
      stop(gettextf("The constraint '%1$s' contains '%2$s', which is not one of the inputs (%3$s).",
                    constraint, word, paste(inputNames, collapse = ", ")), call. = FALSE)
    stop(gettextf("The constraint '%1$s' contains '%2$s', which cannot be read. Use numbers, input names, +, -, * and /, e.g. 2*x1 - x2 <= 3.",
                  constraint, if (length(word) == 1) word else ch), call. = FALSE)
  }
  tokens
}

# expression := [sign] term {sign term}; term := product of numbers and at most one input name, divided by numbers
.doeParseLinearExpression <- function(text, inputNames, constraint) {
  syntaxError <- function()
    stop(gettextf("The constraint '%s' is not a linear inequality. Write it as a sum of terms such as 2*x1, x2/4 or 3, with one comparison, e.g. 2*x1 - x2 <= 3.", constraint), call. = FALSE)

  tokens       <- .doeTokenizeLinearExpression(text, inputNames, constraint)
  coefficients <- numeric(length(inputNames))
  constant     <- 0
  if (length(tokens) == 0)
    syntaxError()

  i <- 1
  while (i <= length(tokens)) {
    sign <- 1
    while (i <= length(tokens) && tokens[[i]][["type"]] == "operator" && tokens[[i]][["value"]] %in% c("+", "-")) {
      if (tokens[[i]][["value"]] == "-")
        sign <- -sign
      i <- i + 1
    }
    # one term
    factor   <- sign
    variable <- NA_integer_
    expectOperand <- TRUE
    division      <- FALSE
    while (i <= length(tokens)) {
      token <- tokens[[i]]
      if (expectOperand && token[["type"]] == "operator" && token[["value"]] %in% c("+", "-")) {
        # sign of a factor, e.g. 2 * -1
        if (token[["value"]] == "-")
          factor <- -factor
        i <- i + 1
      } else if (expectOperand) {
        if (token[["type"]] == "number") {
          if (division) {
            if (token[["value"]] == 0)
              stop(gettextf("The constraint '%s' divides by zero.", constraint), call. = FALSE)
            factor <- factor / token[["value"]]
          } else {
            factor <- factor * token[["value"]]
          }
        } else if (token[["type"]] == "name") {
          if (division || !is.na(variable))
            syntaxError() # division by an input or a product of inputs is not linear
          variable <- token[["value"]]
        } else {
          syntaxError()
        }
        expectOperand <- FALSE
        division      <- FALSE
        i <- i + 1
      } else if (token[["type"]] == "operator" && token[["value"]] %in% c("*", "/")) {
        division      <- token[["value"]] == "/"
        expectOperand <- TRUE
        i <- i + 1
      } else if (token[["type"]] == "name" && is.na(variable)) {
        expectOperand <- TRUE # implicit multiplication, e.g. "2 x1"
      } else {
        break
      }
    }
    if (expectOperand)
      syntaxError()
    if (is.na(variable))
      constant <- constant + factor
    else
      coefficients[variable] <- coefficients[variable] + factor
    if (i <= length(tokens) && !(tokens[[i]][["type"]] == "operator" && tokens[[i]][["value"]] %in% c("+", "-")))
      syntaxError()
  }
  list(coefficients = coefficients, constant = constant)
}

# amount by which each row of x (original units) violates the constraints (0 = feasible)
.doeConstraintViolation <- function(x, constraints) {
  if (is.null(constraints))
    return(numeric(nrow(x)))
  excess <- sweep(x %*% t(constraints[["A"]]), 2, constraints[["b"]])
  apply(pmax(excess, 0), 1, max)
}

# feasible up to rounding, relative to the size of the constraint terms
.doeConstraintTolerance <- function(constraints, lower, upper) {
  if (is.null(constraints))
    return(0)
  1e-8 * max(1, abs(constraints[["b"]]), abs(constraints[["A"]]) %*% pmax(abs(lower), abs(upper)))
}

#### Kriging model ####

.doeSurrogateScale <- function(x, lower, upper) {
  sweep(sweep(as.matrix(x), 2, lower), 2, upper - lower, "/")
}

.doeSurrogateUnscale <- function(u, lower, upper) {
  sweep(sweep(as.matrix(u), 2, upper - lower, "*"), 2, lower, "+")
}

.doeSurrogateDesignFrame <- function(u) {
  u <- as.data.frame(u)
  colnames(u) <- paste0("x", seq_len(ncol(u)))
  u
}

# Seeds of the starts of the likelihood optimization: the seed itself and further seeds drawn from it
.doeSurrogateStartSeeds <- function(seed, numberOfStarts = 5L) {
  set.seed(seed)
  c(seed, sample.int(999999L, numberOfStarts - 1L))
}

# Maximum likelihood fit. km() optimizes the likelihood with BFGS from one start (the best of a few random parameter
# values), which can end in a local optimum; so the fit is repeated from several random starts and the fit with the
# highest likelihood is kept. A start that fails (e.g. a numerically singular covariance matrix) is skipped.
.doeSurrogateKm <- function(u, y, options, seed, covariance = NULL) {
  formula <- if (options[["trendType"]] == "linear") ~. else ~1
  design  <- .doeSurrogateDesignFrame(u)
  if (is.null(covariance)) {
    best      <- NULL
    lastError <- NULL
    for (startSeed in .doeSurrogateStartSeeds(seed)) {
      set.seed(startSeed)
      model <- try(DiceKriging::km(formula = formula, design = design, response = y, covtype = options[["covarianceType"]],
                                   nugget.estim = options[["nuggetEstimate"]], control = list(trace = FALSE)), silent = TRUE)
      if (isTryError(model))
        lastError <- model
      else if (is.null(best) || model@logLik > best@logLik)
        best <- model
    }
    if (is.null(best))
      stop(.extractErrorMessage(lastError), call. = FALSE)
    return(best)
  }
  # covariance parameters fixed (kriging believer update): no likelihood optimization, trend coefficients by GLS
  DiceKriging::km(formula = formula, design = design, response = y, covtype = options[["covarianceType"]],
                  coef.cov = covariance[["range"]], coef.var = covariance[["variance"]],
                  nugget = if (covariance[["nugget"]] > 0) covariance[["nugget"]], control = list(trace = FALSE))
}

.doeSurrogateCovariance <- function(model) {
  list(range    = model@covariance@range.val,
       variance = model@covariance@sd2,
       nugget   = if (model@covariance@nugget.flag) model@covariance@nugget else 0)
}

# Predicted mean response (universal kriging) and its standard deviation at u (scaled inputs). Without a nugget this
# is predict.km(). With a nugget, predict.km() treats the nugget as noise of the run itself and reproduces a noisy
# observation exactly at a run; the mean response is smooth there as well, so the covariance between the runs and u
# is taken without the nugget, and the noise variance is not part of the standard deviation.
.doeSurrogatePredict <- function(model, u) {
  newdata <- .doeSurrogateDesignFrame(u)
  if (!model@covariance@nugget.flag) {
    prediction <- DiceKriging::predict.km(model, newdata = newdata, type = "UK", checkNames = FALSE)
    return(list(mean = prediction[["mean"]], sd = prediction[["sd"]]))
  }
  # model@T: Cholesky factor of the covariance matrix of the runs (with nugget), model@z = T'^-1 (y - F beta),
  # model@M = T'^-1 F
  covariance <- DiceKriging::covMat1Mat2(model@covariance, X1 = model@X, X2 = as.matrix(newdata), nugget.flag = FALSE)
  scaledCov  <- backsolve(model@T, covariance, transpose = TRUE)
  trend      <- stats::model.matrix(model@trend.formula, data = newdata)
  mean       <- as.numeric(trend %*% model@trend.coef + crossprod(scaledCov, model@z))
  # variance of the simple kriging predictor plus the part due to estimating the trend coefficients
  trendPart  <- t(trend) - crossprod(model@M, scaledCov)
  trendVar   <- colSums(backsolve(chol(crossprod(model@M)), trendPart, transpose = TRUE)^2)
  variance   <- model@covariance@sd2 - colSums(scaledCov^2) + trendVar
  list(mean = mean, sd = sqrt(pmax(variance, 0)))
}

.doeSurrogateFitState <- function(jaspResults, dataset, options, settings) {
  if (!is.null(jaspResults[["fitState"]]))
    return()

  fitState <- createJaspState()
  fitState$dependOn(.doeSurrogateModelDependencies)
  jaspResults[["fitState"]] <- fitState

  x <- as.matrix(dataset[, settings[["inputs"]], drop = FALSE])
  y <- dataset[[options[["response"]]]]
  u <- .doeSurrogateScale(x, settings[["lower"]], settings[["upper"]])
  model <- try(.doeSurrogateKm(u, y, options, settings[["seed"]]), silent = TRUE)
  if (isTryError(model)) {
    fitState$object <- list(error = .doeSurrogateFitErrorMessage(.extractErrorMessage(model)))
    return()
  }

  fit <- list(model = model, x = x, y = y, u = u, lower = settings[["lower"]], upper = settings[["upper"]],
              inputNames = settings[["inputNames"]], rowNumbers = attr(dataset, "rowNumbers"),
              rowsDropped = attr(dataset, "rowsDropped"))
  loo <- try(DiceKriging::leaveOneOut.km(model, type = "UK", trend.reestim = TRUE), silent = TRUE)
  fit[["leaveOneOut"]] <- if (isTryError(loo)) NULL else list(mean = as.numeric(loo[["mean"]]), sd = as.numeric(loo[["sd"]]))
  fitState$object <- fit
}

# A failed Cholesky decomposition ("the leading minor of order ... is not positive") means a numerically singular
# covariance matrix of the runs: runs (nearly) at the same settings without nugget, or a very smooth covariance
.doeSurrogateFitErrorMessage <- function(message) {
  if (grepl("leading minor|not positive|chol", message))
    return(gettext("The Kriging model could not be fitted: the covariance matrix of the runs is numerically singular. This happens when runs lie very close to each other, or with the Gaussian covariance function and many runs. Select 'Estimate nugget (noisy response)', or choose another covariance function, e.g. Mat\u00e9rn 5/2."))
  gettextf("The Kriging model could not be fitted: %s", message)
}

#### Acquisition ####

# expected improvement over the best value `best` by more than `xi` (Jones, Schonlau & Welch, 1998); 0 where sd = 0
.doeExpectedImprovement <- function(mean, sd, best, xi, goal) {
  improvement <- if (goal == "maximize") mean - best - xi else best - mean - xi
  ei <- numeric(length(mean))
  positive <- sd > 0
  z <- improvement[positive] / sd[positive]
  ei[positive] <- improvement[positive] * stats::pnorm(z) + sd[positive] * stats::dnorm(z)
  ei
}

# upper confidence bound mean + beta * sd for maximization; lower confidence bound mean - beta * sd for minimization
.doeUpperConfidenceBound <- function(mean, sd, beta, goal) {
  if (goal == "maximize") mean + beta * sd else mean - beta * sd
}

# acquisition value and the score that is maximized (the lower confidence bound is minimized)
.doeSurrogateAcquisitionValues <- function(prediction, best, options) {
  if (options[["acquisitionFunction"]] == "expectedImprovement") {
    value <- .doeExpectedImprovement(prediction[["mean"]], prediction[["sd"]], best, options[["eiExploration"]], options[["goal"]])
    return(list(value = value, score = value))
  }
  value <- .doeUpperConfidenceBound(prediction[["mean"]], prediction[["sd"]], options[["ucbBeta"]], options[["goal"]])
  list(value = value, score = if (options[["goal"]] == "maximize") value else -value)
}

# Runs that can be the best run so far: inside the search region and satisfying the linear constraints. A run outside
# them cannot be suggested again, so it must not be the reference value of the improvement either.
.doeSurrogateAllowedRuns <- function(fit, constraints) {
  x      <- fit[["x"]]
  inside <- rowSums(sweep(x, 2, fit[["lower"]], ">=") & sweep(x, 2, fit[["upper"]], "<=")) == ncol(x)
  inside & .doeConstraintViolation(x, constraints) <= .doeConstraintTolerance(constraints, fit[["lower"]], fit[["upper"]])
}

# Reference value of the improvement: the best response among the allowed runs. With a nugget the observations are
# noisy, so the best predicted mean at these runs is used instead. NULL when no run is allowed.
.doeSurrogateBestValue <- function(model, u, y, goal, allowed) {
  if (!any(allowed))
    return(NULL)
  values <- if (model@covariance@nugget.flag) .doeSurrogatePredict(model, u[allowed, , drop = FALSE])[["mean"]] else y[allowed]
  if (goal == "maximize") max(values) else min(values)
}

# Suggestions keep at least this Euclidean distance, in scaled inputs (the search region is [0, 1] in every input),
# from the runs and from each other: otherwise a confidence bound, or an expected improvement that is zero everywhere,
# can suggest the same setting again, and the kriging believer update then fails
.doeSurrogateMinimumDistance <- 0.02

# distance of each row of u to the nearest row of points (scaled inputs)
.doeSurrogateDistance <- function(u, points) {
  distance <- rep(Inf, nrow(u))
  for (i in seq_len(nrow(points)))
    distance <- pmin(distance, sqrt(colSums((t(u) - points[i, ])^2)))
  distance
}

# Candidate points: a random Latin hypercube in the search region (scaled inputs), of which the points that satisfy the
# constraints are kept. When the constraints leave only a small part of the search region, further random points are
# drawn until at least 100 candidates (or the requested number, if smaller) satisfy them, up to a million points.
.doeSurrogateCandidates <- function(numberOfCandidates, k, constraints, lower, upper, maximumDraws = 1e6) {
  tolerance  <- .doeConstraintTolerance(constraints, lower, upper)
  isFeasible <- function(u) .doeConstraintViolation(.doeSurrogateUnscale(u, lower, upper), constraints) <= tolerance
  candidates <- .doeLhsRandom(numberOfCandidates, k)
  candidates <- candidates[isFeasible(candidates), , drop = FALSE]
  drawn      <- numberOfCandidates
  target     <- min(numberOfCandidates, 100)
  batchSize  <- max(numberOfCandidates, 10000)
  while (nrow(candidates) < target && drawn < maximumDraws) {
    batch      <- .doeLhsRandom(batchSize, k)
    candidates <- rbind(candidates, batch[isFeasible(batch), , drop = FALSE])
    drawn      <- drawn + batchSize
  }
  if (nrow(candidates) == 0)
    stop(gettextf("None of %s random points in the search region satisfies the linear constraints. Check that the constraints and the search bounds leave a feasible region, and narrow the search bounds to it.",
                  format(drawn, big.mark = ",", scientific = FALSE)), call. = FALSE)
  list(u = candidates, drawn = drawn)
}

# Maximize the acquisition over the feasible part of the search region: evaluate the candidates, then polish the best
# few with L-BFGS-B inside the box; constraint violations are penalized, and a polished point is only used when it is
# feasible, keeps the minimum distance from `points` (runs and earlier suggestions) and is better than its start.
.doeSurrogateMaximizeAcquisition <- function(model, best, candidates, fit, constraints, options, points, numberOfStarts = 3) {
  lower     <- fit[["lower"]]
  upper     <- fit[["upper"]]
  tolerance <- .doeConstraintTolerance(constraints, lower, upper)
  score     <- function(u) .doeSurrogateAcquisitionValues(.doeSurrogatePredict(model, u), best, options)[["score"]]

  candidateScores <- score(candidates)
  order           <- order(candidateScores, decreasing = TRUE)
  starts          <- candidates[order[seq_len(min(numberOfStarts, length(order)))], , drop = FALSE]
  bestU           <- starts[1, ]
  bestScore       <- candidateScores[order[1]]
  penaltyWeight   <- 1e3 * max(1e-8, abs(candidateScores[order[1]]))

  objective <- function(u) {
    u <- matrix(u, nrow = 1)
    violation <- .doeConstraintViolation(.doeSurrogateUnscale(u, lower, upper), constraints)
    -score(u) + penaltyWeight * (violation / max(upper - lower))^2
  }
  for (s in seq_len(nrow(starts))) {
    polished <- try(stats::optim(starts[s, ], objective, method = "L-BFGS-B", lower = 0, upper = 1, control = list(maxit = 50)), silent = TRUE)
    if (isTryError(polished))
      next
    u <- matrix(polished[["par"]], nrow = 1)
    if (.doeConstraintViolation(.doeSurrogateUnscale(u, lower, upper), constraints) > tolerance ||
        .doeSurrogateDistance(u, points) < .doeSurrogateMinimumDistance)
      next
    polishedScore <- score(u)
    if (polishedScore > bestScore) {
      bestScore <- polishedScore
      bestU     <- polished[["par"]]
    }
  }
  bestU <- matrix(bestU, nrow = 1)
  list(u = bestU, value = .doeSurrogateAcquisitionValues(.doeSurrogatePredict(model, bestU), best, options)[["value"]])
}

# One or more suggestions; further suggestions by the kriging believer: the previous suggestion is added to the data
# with its predicted mean as response, the model is updated with the same covariance parameters, and the acquisition
# is maximized again (Ginsbourger, Le Riche & Carraro, 2010). Candidates closer than the minimum distance to a run or
# an earlier suggestion are left out.
.doeSurrogateSuggest <- function(fit, constraints, options, seed, allowed) {
  model <- fit[["model"]]
  k     <- ncol(fit[["u"]])

  set.seed(seed)
  candidateSet <- .doeSurrogateCandidates(options[["candidatePoints"]], k, constraints, fit[["lower"]], fit[["upper"]])
  candidates   <- candidateSet[["u"]]
  admissible   <- .doeSurrogateDistance(candidates, fit[["u"]]) >= .doeSurrogateMinimumDistance
  if (!any(admissible))
    stop(gettextf("All candidate points lie within a scaled distance of %s of the runs. Widen the search region or the feasible region.",
                  format(.doeSurrogateMinimumDistance)), call. = FALSE)

  # without allowed runs, the reference value is the best predicted mean in the feasible part of the search region
  best          <- .doeSurrogateBestValue(model, fit[["u"]], fit[["y"]], options[["goal"]], allowed)
  bestReference <- if (is.null(best)) "feasibleRegion" else if (model@covariance@nugget.flag) "predictedAtRuns" else "observed"
  if (is.null(best)) {
    candidateMeans <- .doeSurrogatePredict(model, candidates)[["mean"]]
    best <- if (options[["goal"]] == "maximize") max(candidateMeans) else min(candidateMeans)
  }

  covariance   <- .doeSurrogateCovariance(model)
  currentModel <- model
  u            <- fit[["u"]]
  y            <- fit[["y"]]
  firstBest    <- best
  suggestions  <- matrix(NA_real_, nrow = 0, ncol = k)
  values       <- numeric(0)
  stopReason   <- NULL
  for (j in seq_len(options[["numberOfSuggestions"]])) {
    if (j > 1) {
      newU  <- suggestions[j - 1, , drop = FALSE]
      u     <- rbind(u, newU)
      y     <- c(y, .doeSurrogatePredict(currentModel, newU)[["mean"]])
      allowed <- c(allowed, TRUE)
      admissible <- admissible & .doeSurrogateDistance(candidates, newU) >= .doeSurrogateMinimumDistance
      if (!any(admissible)) {
        stopReason <- "noCandidate"
        break
      }
      updated <- try(.doeSurrogateKm(u, y, options, seed, covariance), silent = TRUE)
      if (isTryError(updated)) {
        stopReason <- "believer"
        break
      }
      currentModel <- updated
      best         <- .doeSurrogateBestValue(currentModel, u, y, options[["goal"]], allowed)
      # without allowed runs, the reference stays at least the best predicted mean in the feasible region
      if (bestReference == "feasibleRegion")
        best <- if (options[["goal"]] == "maximize") max(best, firstBest) else min(best, firstBest)
    }
    step        <- .doeSurrogateMaximizeAcquisition(currentModel, best, candidates[admissible, , drop = FALSE], fit, constraints, options, points = u)
    suggestions <- rbind(suggestions, step[["u"]])
    values      <- c(values, step[["value"]])
  }

  prediction <- .doeSurrogatePredict(model, suggestions)
  list(
    u                 = suggestions,
    x                 = .doeSurrogateUnscale(suggestions, fit[["lower"]], fit[["upper"]]),
    mean              = prediction[["mean"]],
    sd                = prediction[["sd"]],
    acquisition       = values,
    best              = firstBest,
    bestReference     = bestReference,
    numberOfFeasible  = nrow(candidates),
    numberDrawn       = candidateSet[["drawn"]],
    stopReason        = stopReason
  )
}

.doeSurrogateAcquisitionState <- function(jaspResults, options, settings) {
  if (!is.null(jaspResults[["acquisitionState"]]))
    return()
  fit <- jaspResults[["fitState"]]$object
  if (!is.null(fit[["error"]]))
    return()

  acquisitionState <- createJaspState()
  acquisitionState$dependOn(.doeSurrogateAcquisitionDependencies)
  jaspResults[["acquisitionState"]] <- acquisitionState

  allowed <- .doeSurrogateAllowedRuns(fit, settings[["constraints"]])
  result  <- try(.doeSurrogateSuggest(fit, settings[["constraints"]], options, settings[["seed"]], allowed), silent = TRUE)
  if (isTryError(result))
    result <- list(error = .extractErrorMessage(result))
  # the plots and tables that do not show suggestions use the constraints and the allowed runs also after an error
  result[["constraints"]] <- settings[["constraints"]]
  result[["allowed"]]     <- allowed
  result[["seed"]]        <- settings[["seed"]]
  acquisitionState$object <- result
}

#### Tables ####

.doeSurrogateCovarianceLabel <- function(covarianceType) {
  switch(covarianceType,
         matern5_2 = gettext("Mat\u00e9rn 5/2"),
         matern3_2 = gettext("Mat\u00e9rn 3/2"),
         gauss     = gettext("Gaussian"),
         exp       = gettext("Exponential"))
}

.doeSurrogateAcquisitionTitle <- function(options) {
  if (options[["acquisitionFunction"]] == "expectedImprovement")
    return(gettext("Expected improvement"))
  if (options[["goal"]] == "maximize") gettext("Upper confidence bound") else gettext("Lower confidence bound")
}

# index of the best of the allowed runs (inside the search region, satisfying the constraints); NA if there is none
.doeSurrogateBestRun <- function(fit, goal, allowed) {
  if (!any(allowed))
    return(NA_integer_)
  candidates <- which(allowed)
  candidates[if (goal == "maximize") which.max(fit[["y"]][candidates]) else which.min(fit[["y"]][candidates])]
}

# footnote on runs that are left out as the best run so far
.doeSurrogateNotAllowedFootnote <- function(allowed) {
  n <- sum(!allowed)
  sprintf(ngettext(n,
                   "%i run lies outside the search region or violates the linear constraints; it is not used as the best run so far.",
                   "%i runs lie outside the search region or violate the linear constraints; they are not used as the best run so far."),
          n)
}

.doeSurrogateModelSummaryTable <- function(jaspResults, options, ready) {
  if (!is.null(jaspResults[["modelSummaryTable"]]))
    return()

  table <- createJaspTable(title = gettext("Kriging Model Summary"))
  table$position <- 1
  table$dependOn(c(.doeSurrogateModelDependencies, "goal", "linearConstraints"))
  jaspResults[["modelSummaryTable"]] <- table

  table$addColumnInfo(name = "runs",       title = gettext("Runs"),                type = "integer")
  table$addColumnInfo(name = "covariance", title = gettext("Covariance"),          type = "string")
  table$addColumnInfo(name = "trend",      title = gettext("Trend"),               type = "string")
  table$addColumnInfo(name = "logLik",     title = gettext("Log-likelihood"),      type = "number")
  table$addColumnInfo(name = "variance",   title = gettext("Process variance"),    type = "number")
  table$addColumnInfo(name = "nugget",     title = gettext("Nugget"),              type = "number")
  overtitle <- gettext("Best Observed Run")
  table$addColumnInfo(name = "bestRow",    title = gettext("Row"),                 type = "integer", overtitle = overtitle)
  if (ready) {
    inputs <- unlist(options[["inputs"]])
    for (i in seq_along(inputs))
      table$addColumnInfo(name = paste0("bestInput", i), title = jaspBase::decodeColNames(inputs[i]), type = "number", overtitle = overtitle)
    table$addColumnInfo(name = "bestResponse", title = jaspBase::decodeColNames(options[["response"]]), type = "number", overtitle = overtitle)
  }

  if (!ready)
    return()
  fit <- jaspResults[["fitState"]]$object
  if (!is.null(fit[["error"]])) {
    table$setError(fit[["error"]])
    return()
  }

  model   <- fit[["model"]]
  allowed <- jaspResults[["acquisitionState"]]$object[["allowed"]]
  bestRun <- .doeSurrogateBestRun(fit, options[["goal"]], allowed)
  row <- list(runs       = length(fit[["y"]]),
              covariance = .doeSurrogateCovarianceLabel(options[["covarianceType"]]),
              trend      = if (options[["trendType"]] == "linear") gettext("Linear") else gettext("Constant"),
              logLik     = model@logLik,
              variance   = model@covariance@sd2,
              nugget     = if (model@covariance@nugget.flag) model@covariance@nugget else 0)
  if (!is.na(bestRun)) {
    row[["bestRow"]] <- fit[["rowNumbers"]][bestRun]
    for (i in seq_len(ncol(fit[["x"]])))
      row[[paste0("bestInput", i)]] <- fit[["x"]][bestRun, i]
    row[["bestResponse"]] <- fit[["y"]][bestRun]
  }
  table$addRows(row)
  if (is.na(bestRun))
    table$addFootnote(gettext("No run lies inside the search region and satisfies the linear constraints, so there is no best observed run."), colNames = "bestRow")
  else if (!all(allowed))
    table$addFootnote(.doeSurrogateNotAllowedFootnote(allowed), colNames = "bestRow")

  if (!options[["nuggetEstimate"]])
    table$addFootnote(gettext("No nugget: the model interpolates the observed responses (deterministic simulator)."), colNames = "nugget")
  else
    table$addFootnote(gettext("The nugget is the estimated variance of the noise in the response."), colNames = "nugget")
  table$addFootnote(gettext("The inputs are scaled to [0, 1] over the search region before the model is fitted by maximum likelihood."))
  # a range at the lower limit of the optimizer: the runs are treated as uncorrelated, so the model predicts the trend
  # everywhere except at the runs themselves
  degenerate <- fit[["inputNames"]][model@covariance@range.val < 1e-6]
  if (length(degenerate) > 0)
    table$addFootnote(gettextf("The estimated range of %s is practically zero: the model finds no correlation between the runs and predicts the trend everywhere except at the runs. Its predictions and suggestions are unreliable. Add runs, e.g. a space-filling design, or try another covariance function.",
                               paste(degenerate, collapse = ", ")), symbol = gettext("Warning:"))
  if (fit[["rowsDropped"]] > 0)
    table$addFootnote(sprintf(ngettext(fit[["rowsDropped"]],
                                       "%i row with a missing value of the response or an input was left out.",
                                       "%i rows with a missing value of the response or an input were left out."),
                              fit[["rowsDropped"]]))
}

.doeSurrogateHyperparameterTable <- function(jaspResults, options, ready) {
  if (!is.null(jaspResults[["hyperparameterTable"]]) || !options[["hyperparameterTable"]])
    return()

  table <- createJaspTable(title = gettext("Covariance Parameters"))
  table$position <- 3
  table$dependOn(c(.doeSurrogateModelDependencies, "hyperparameterTable"))
  jaspResults[["hyperparameterTable"]] <- table

  table$addColumnInfo(name = "input",       title = gettext("Input"),                           type = "string")
  table$addColumnInfo(name = "lower",       title = gettext("Lower"),                           type = "number", overtitle = gettext("Search Region"))
  table$addColumnInfo(name = "upper",       title = gettext("Upper"),                           type = "number", overtitle = gettext("Search Region"))
  table$addColumnInfo(name = "rangeScaled", title = gettext("Range (scaled)"),                  type = "number")
  table$addColumnInfo(name = "range",       title = gettext("Range (original units)"),          type = "number")

  if (!ready)
    return()
  fit <- jaspResults[["fitState"]]$object
  if (!is.null(fit[["error"]])) {
    table$setError(fit[["error"]])
    return()
  }
  rangeScaled <- fit[["model"]]@covariance@range.val
  table$setData(data.frame(input       = fit[["inputNames"]],
                           lower       = fit[["lower"]],
                           upper       = fit[["upper"]],
                           rangeScaled = rangeScaled,
                           range       = rangeScaled * (fit[["upper"]] - fit[["lower"]])))
  table$addFootnote(gettext("The range (length-scale) is the distance in an input over which the correlation of the response decays; a large range means the response changes slowly along that input. The scaled range is relative to the width of the search region."))
}

.doeSurrogateLeaveOneOutTable <- function(jaspResults, options, ready) {
  if (!is.null(jaspResults[["leaveOneOutTable"]]) || !options[["leaveOneOutTable"]])
    return()

  table <- createJaspTable(title = gettext("Leave-One-Out Cross-Validation"))
  table$position <- 4
  table$dependOn(c(.doeSurrogateModelDependencies, "leaveOneOutTable"))
  jaspResults[["leaveOneOutTable"]] <- table

  overtitle <- gettext("Standardized Residuals")
  table$addColumnInfo(name = "runs",  title = gettext("Runs"),               type = "integer")
  table$addColumnInfo(name = "rmse",  title = gettext("RMSE"),               type = "number")
  table$addColumnInfo(name = "q2",    title = "Q\u00B2",                     type = "number")
  table$addColumnInfo(name = "mean",  title = gettext("Mean"),               type = "number", overtitle = overtitle)
  table$addColumnInfo(name = "sd",    title = gettext("SD"),                 type = "number", overtitle = overtitle)
  table$addColumnInfo(name = "max",   title = gettext("Maximum |z|"),        type = "number", overtitle = overtitle)
  table$addColumnInfo(name = "large", title = gettext("|z| > 2"),            type = "integer", overtitle = overtitle)

  if (!ready)
    return()
  fit <- jaspResults[["fitState"]]$object
  if (!is.null(fit[["error"]])) {
    table$setError(fit[["error"]])
    return()
  }
  if (is.null(fit[["leaveOneOut"]])) {
    table$setError(gettext("Leave-one-out cross-validation could not be computed for this model."))
    return()
  }
  stats <- .doeSurrogateLeaveOneOutStatistics(fit)
  table$addRows(list(runs = length(fit[["y"]]), rmse = stats[["rmse"]], q2 = stats[["q2"]], mean = mean(stats[["z"]]),
                     sd = stats::sd(stats[["z"]]), max = max(abs(stats[["z"]])), large = sum(abs(stats[["z"]]) > 2)))
  table$addFootnote(gettext("Each run is predicted from the model fitted to the other runs, with the covariance parameters kept at their estimates. Q\u00B2 = 1 - (sum of squared leave-one-out errors) / (total sum of squares). Standardized residual z = (observed - predicted) / prediction SD; if the prediction SDs are realistic, z has mean near 0 and SD near 1."))
}

.doeSurrogateLeaveOneOutStatistics <- function(fit) {
  error <- fit[["y"]] - fit[["leaveOneOut"]][["mean"]]
  list(rmse = sqrt(mean(error^2)),
       q2   = 1 - sum(error^2) / sum((fit[["y"]] - mean(fit[["y"]]))^2),
       z    = error / fit[["leaveOneOut"]][["sd"]])
}

.doeSurrogateSuggestionsTable <- function(jaspResults, options, ready) {
  if (!is.null(jaspResults[["suggestionsTable"]]))
    return()

  table <- createJaspTable(title = gettext("Suggested Next Runs"))
  table$position <- 2
  table$dependOn(.doeSurrogateAcquisitionDependencies)
  jaspResults[["suggestionsTable"]] <- table

  table$addColumnInfo(name = "suggestion", title = gettext("Suggestion"), type = "integer")
  if (ready) {
    inputs <- unlist(options[["inputs"]])
    for (i in seq_along(inputs))
      table$addColumnInfo(name = paste0("input", i), title = jaspBase::decodeColNames(inputs[i]), type = "number")
  }
  table$addColumnInfo(name = "mean",        title = gettext("Predicted mean"),               type = "number")
  table$addColumnInfo(name = "sd",          title = gettext("SD"),                           type = "number")
  table$addColumnInfo(name = "acquisition", title = .doeSurrogateAcquisitionTitle(options),  type = "number")

  if (!ready)
    return()
  fit <- jaspResults[["fitState"]]$object
  if (!is.null(fit[["error"]])) {
    table$setError(fit[["error"]])
    return()
  }
  result <- jaspResults[["acquisitionState"]]$object
  if (!is.null(result[["error"]])) {
    table$setError(result[["error"]])
    return()
  }

  rows <- data.frame(suggestion = seq_len(nrow(result[["x"]])))
  for (i in seq_len(ncol(result[["x"]])))
    rows[[paste0("input", i)]] <- result[["x"]][, i]
  rows[["mean"]]        <- result[["mean"]]
  rows[["sd"]]          <- result[["sd"]]
  rows[["acquisition"]] <- result[["acquisition"]]
  table$setData(rows)

  .doeSurrogateSuggestionsFootnotes(table, fit, result, options)
  if (!is.null(result[["constraints"]]))
    table$addFootnote(gettextf("All suggestions satisfy the linear constraints: %s.", paste(result[["constraints"]][["labels"]], collapse = "; ")))
  table$addFootnote(gettextf("Model fit and candidate points generated with seed %s.", result[["seed"]]))
}

.doeSurrogateSuggestionsFootnotes <- function(table, fit, result, options) {
  goalText <- if (options[["goal"]] == "maximize") gettext("Goal: maximize the response.") else gettext("Goal: minimize the response.")
  if (options[["acquisitionFunction"]] == "expectedImprovement") {
    best <- format(signif(result[["best"]], 6))
    xi   <- format(options[["eiExploration"]])
    referenceText <- switch(result[["bestReference"]],
      observed        = gettextf("Expected improvement over the best observed response (%1$s) by more than the exploration value %2$s (in units of the response).", best, xi),
      predictedAtRuns = gettextf("Expected improvement over the best predicted mean at the runs (%1$s) by more than the exploration value %2$s (in units of the response).", best, xi),
      feasibleRegion  = gettextf("No run lies inside the search region and satisfies the linear constraints, so the expected improvement is over the best predicted mean in the feasible part of the search region (%1$s), by more than the exploration value %2$s (in units of the response).", best, xi))
    table$addFootnote(paste(goalText, referenceText))
    if (result[["bestReference"]] != "feasibleRegion" && !all(result[["allowed"]]))
      table$addFootnote(.doeSurrogateNotAllowedFootnote(result[["allowed"]]))
    responseRange <- diff(range(fit[["y"]]))
    scale         <- if (responseRange > 0) responseRange else max(1, abs(result[["best"]]))
    practicallyZero <- result[["acquisition"]] <= 1e-6 * scale
    if (practicallyZero[1]) {
      table$addFootnote(gettext("The expected improvement is practically zero in the whole feasible search region: the model expects no improvement over the reference value, so the suggested settings are arbitrary. Lower the exploration value \u03BE, or use the confidence bound."), symbol = gettext("Warning:"))
    } else {
      if (responseRange > 0)
        table$addFootnote(gettextf("The expected improvement of the first suggestion is %1$s%% of the observed response range. Values near zero mean that the model expects little gain from further runs.",
                                   format(signif(100 * result[["acquisition"]][1] / responseRange, 3))))
      if (any(practicallyZero))
        table$addFootnote(sprintf(ngettext(sum(practicallyZero),
                                           "After the kriging believer update, the expected improvement of suggestion %s is practically zero: the model expects no further improvement, so this setting is arbitrary.",
                                           "After the kriging believer updates, the expected improvement of suggestions %s is practically zero: the model expects no further improvement, so these settings are arbitrary."),
                                  paste(which(practicallyZero), collapse = ", ")), symbol = gettext("Warning:"))
    }
  } else if (options[["goal"]] == "maximize") {
    table$addFootnote(gettextf("Goal: maximize the response. Upper confidence bound: predicted mean + %s \u00D7 SD.", format(options[["ucbBeta"]])))
  } else {
    table$addFootnote(gettextf("Goal: minimize the response. Lower confidence bound: predicted mean \u2212 %s \u00D7 SD, which is minimized.", format(options[["ucbBeta"]])))
  }
  table$addFootnote(gettext("SD: standard deviation of the predicted mean response (the uncertainty of the model at that point, without the noise of a single run)."), colNames = "sd")
  if (nrow(result[["x"]]) > 1)
    table$addFootnote(gettext("Further suggestions are found by the kriging believer strategy: each suggestion is added to the data with its predicted mean as response, and the acquisition is maximized again. Predicted mean and SD are from the model fitted to the data; the acquisition value is the one at the time the run was suggested."))
  if (options[["numberOfSuggestions"]] > 1 || any(.doeSurrogateDistance(result[["u"]], fit[["u"]]) < 1.5 * .doeSurrogateMinimumDistance))
    table$addFootnote(gettextf("Suggestions keep a distance of at least %s from the runs and from each other, in inputs scaled to [0, 1] over the search region.", format(.doeSurrogateMinimumDistance)))
  if (identical(result[["stopReason"]], "believer"))
    table$addFootnote(gettextf("Fewer suggestions than requested: the model could not be updated with suggestion %i, as the covariance matrix of the runs became numerically singular.", nrow(result[["x"]])), symbol = gettext("Warning:"))
  if (identical(result[["stopReason"]], "noCandidate"))
    table$addFootnote(gettextf("Fewer suggestions than requested: no candidate point is left at a distance of at least %s from the runs and the earlier suggestions.", format(.doeSurrogateMinimumDistance)), symbol = gettext("Warning:"))
  if (result[["numberDrawn"]] > options[["candidatePoints"]])
    table$addFootnote(gettextf("Only a small part of the search region satisfies the linear constraints: %1$s of %2$s random points do, and these are the candidate points. Narrowing the search bounds to the feasible region gives a more thorough search.",
                               format(result[["numberOfFeasible"]]), format(result[["numberDrawn"]], big.mark = ",", scientific = FALSE)))
}

#### Plots ####

.doeSurrogatePlots <- function(jaspResults, options, ready) {
  fit    <- if (ready) jaspResults[["fitState"]]$object
  result <- if (ready) jaspResults[["acquisitionState"]]$object
  fitError    <- if (ready) fit[["error"]]
  resultError <- if (ready && is.null(fitError)) result[["error"]]

  plotSpecs <- list(
    list(name = "observedVsPredictedPlot", title = gettext("Leave-One-Out: Observed vs. Predicted"), position = 10,
         deps = .doeSurrogateModelDependencies, acquisition = FALSE, fun = .doeSurrogateObservedVsPredictedPlot),
    list(name = "predictedMeanPlot", title = gettext("Predicted Mean"), position = 11,
         deps = c(.doeSurrogateModelDependencies, .doeSurrogatePlotSettings, "goal", "linearConstraints"), acquisition = FALSE,
         fun = function(fit, result, options) .doeSurrogateSurfacePlot(fit, options, "mean", result)),
    list(name = "predictionSdPlot", title = gettext("Prediction Standard Deviation"), position = 12,
         deps = c(.doeSurrogateModelDependencies, .doeSurrogatePlotSettings, "goal", "linearConstraints"), acquisition = FALSE,
         fun = function(fit, result, options) .doeSurrogateSurfacePlot(fit, options, "sd", result)),
    list(name = "acquisitionPlot", title = gettext("Acquisition Function"), position = 13,
         deps = c(.doeSurrogateAcquisitionDependencies, .doeSurrogatePlotSettings), acquisition = TRUE,
         fun = function(fit, result, options) .doeSurrogateSurfacePlot(fit, options, "acquisition", result)),
    list(name = "infillPathPlot", title = gettext("Infill Path"), position = 14,
         deps = c(.doeSurrogateAcquisitionDependencies, "plotHorizontalInput", "plotVerticalInput", "numberOfInitialRuns"),
         acquisition = TRUE, fun = .doeSurrogateInfillPathPlot),
    list(name = "convergencePlot", title = gettext("Convergence"), position = 15,
         deps = c(.doeSurrogateModelDependencies, "goal", "numberOfInitialRuns", "linearConstraints"), acquisition = FALSE,
         fun = .doeSurrogateConvergencePlot),
    list(name = "constrainedSpacePlot", title = gettext("Constrained Search Space"), position = 16,
         deps = c(.doeSurrogateAcquisitionDependencies, .doeSurrogatePlotSettings), acquisition = TRUE,
         fun = .doeSurrogateConstrainedSpacePlot),
    list(name = "dashboardPlot", title = gettext("Dashboard"), position = 17,
         deps = c(.doeSurrogateAcquisitionDependencies, .doeSurrogatePlotSettings, "numberOfInitialRuns"), acquisition = TRUE,
         fun = .doeSurrogateDashboard)
  )

  anyPlot <- FALSE
  for (spec in plotSpecs) {
    if (!options[[spec[["name"]]]])
      next
    anyPlot <- TRUE
    if (!is.null(jaspResults[[spec[["name"]]]]))
      next
    # the infill path and constrained space plots have their legend on the right
    width <- switch(spec[["name"]], dashboardPlot = 900, infillPathPlot = , constrainedSpacePlot = 600, 500)
    plot  <- createJaspPlot(title = spec[["title"]], width = width, height = if (spec[["name"]] == "dashboardPlot") 760 else 400)
    plot$position <- spec[["position"]]
    plot$dependOn(c(spec[["deps"]], spec[["name"]]))
    jaspResults[[spec[["name"]]]] <- plot
    if (!ready)
      next
    error <- if (!is.null(fitError)) fitError else if (spec[["acquisition"]]) resultError
    if (!is.null(error)) {
      plot$setError(error)
      next
    }
    plotObject <- try(spec[["fun"]](fit, result, options), silent = TRUE)
    if (isTryError(plotObject))
      plot$setError(.extractErrorMessage(plotObject))
    else
      plot$plotObject <- plotObject
  }

  if (ready && anyPlot && is.null(fitError))
    .doeSurrogateSliceNote(jaspResults, fit, result, options)
}

# note that says at which values the inputs that are not on the axes are held
.doeSurrogateSliceNote <- function(jaspResults, fit, result, options) {
  meanPlots       <- c("predictedMeanPlot", "predictionSdPlot", "dashboardPlot")
  suggestionPlots <- c("acquisitionPlot", "constrainedSpacePlot", "dashboardPlot")
  slicePlots      <- union(meanPlots, suggestionPlots)
  if (!is.null(jaspResults[["sliceNote"]]) || !any(vapply(slicePlots, function(name) options[[name]], logical(1))))
    return()
  axes <- try(.doeSurrogatePlotAxes(fit, options, result[["allowed"]]), silent = TRUE)
  if (isTryError(axes) || length(axes[["held"]]) == 0)
    return()

  heldValues <- function(values) paste0(fit[["inputNames"]][axes[["held"]]], " = ", format(signif(values[axes[["held"]]], 4)), collapse = ", ")
  sentences  <- character(0)
  if (any(vapply(meanPlots, function(name) options[[name]], logical(1)))) {
    sentences <- c(sentences, if (axes[["heldAt"]] == "bestObserved")
      gettextf("The predicted mean and standard deviation plots show a slice of the model: the inputs that are not on the axes are held at their values in the best observed run (%s).", heldValues(axes[["values"]]))
    else
      gettextf("The predicted mean and standard deviation plots show a slice of the model: the inputs that are not on the axes are held at the centre of the search region (%s).", heldValues(axes[["values"]])))
  }
  if (any(vapply(suggestionPlots, function(name) options[[name]], logical(1))) && is.null(result[["error"]]))
    sentences <- c(sentences, gettextf("The acquisition and constrained search space plots show the slice through the first suggested run (%s).", heldValues(result[["x"]][1, ])))
  sentences <- c(sentences, gettext("The runs are drawn at their values of the plotted inputs, i.e. projected onto the slice; their other inputs generally differ from the slice. In the constrained search space plot, the colour of a run shows whether the run itself satisfies the constraints."))
  note <- createJaspHtml(text = paste(sentences, collapse = " "), elementType = "p")
  note$position <- 9
  note$dependOn(c(.doeSurrogateAcquisitionDependencies, .doeSurrogatePlotSettings, slicePlots))
  jaspResults[["sliceNote"]] <- note
}

# Indices of the plotted inputs, indices of the held inputs and the values (original units) of all inputs in the slice.
# The axes show the selected inputs. While inputs are being assigned, a selection can be empty or both axes can hold the
# same input; then the first (other) input in the list of inputs is used. A selection that is not one of the inputs is an
# error. The other inputs are held at `suggestion` if given (a suggested run), otherwise at the best allowed run or the
# centre of the search region; either way the slice lies inside the search region.
.doeSurrogatePlotAxes <- function(fit, options, allowed, suggestion = NULL) {
  inputs <- colnames(fit[["x"]])
  k      <- length(inputs)
  selected <- function(value) {
    if (value == "")
      return(NA_integer_)
    index <- match(value, inputs)
    if (is.na(index))
      stop(gettextf("The plotted input '%s' is not one of the inputs.", value), call. = FALSE)
    index
  }
  horizontal <- selected(options[["plotHorizontalInput"]])
  if (is.na(horizontal))
    horizontal <- 1L
  axes <- horizontal
  if (k > 1) {
    vertical <- selected(options[["plotVerticalInput"]])
    if (is.na(vertical) || vertical == horizontal)
      vertical <- setdiff(seq_len(k), horizontal)[1]
    axes <- c(horizontal, vertical)
  }
  bestRun <- .doeSurrogateBestRun(fit, options[["goal"]], allowed)
  heldAt  <- if (!is.null(suggestion)) "suggestion" else if (options[["plotOtherInputsAt"]] == "bestObserved" && !is.na(bestRun)) "bestObserved" else "center"
  values  <- switch(heldAt,
                    suggestion   = suggestion,
                    bestObserved = fit[["x"]][bestRun, ],
                    center       = (fit[["lower"]] + fit[["upper"]]) / 2)
  list(axes = axes, held = setdiff(seq_len(k), axes), values = as.numeric(values), heldAt = heldAt)
}

# grid over the plotted inputs (search region) with the other inputs held, and the model predictions on it
.doeSurrogateGrid <- function(fit, options, axes) {
  nGrid  <- options[["plotGridPoints"]]
  values <- lapply(axes[["axes"]], function(i) seq(fit[["lower"]][i], fit[["upper"]][i], length.out = nGrid))
  grid   <- as.matrix(expand.grid(values))
  x      <- matrix(axes[["values"]], nrow = nrow(grid), ncol = length(axes[["values"]]), byrow = TRUE)
  x[, axes[["axes"]]] <- grid
  prediction <- .doeSurrogatePredict(fit[["model"]], .doeSurrogateScale(x, fit[["lower"]], fit[["upper"]]))
  list(x = x, mean = prediction[["mean"]], sd = prediction[["sd"]])
}

.doeSurrogateInputLabel <- function(fit, i) fit[["inputNames"]][i]

.doeSurrogateTheme <- function(plot, legend = "right") {
  # extra top margin so that the label of the highest break of an axis that ends at the plot edge is not cut off
  plot <- plot + jaspGraphs::geom_rangeframe() + jaspGraphs::themeJaspRaw(legend.position = legend) +
    ggplot2::theme(plot.margin = ggplot2::margin(12, 6, 6, 6))
  # several legends below the plot are stacked closely: side by side they would be wider than the plot
  if (legend == "bottom")
    plot <- plot + ggplot2::theme(legend.box = "vertical", legend.spacing.y = ggplot2::unit(0, "pt"),
                                  legend.margin = ggplot2::margin(0, 0, 0, 0), legend.box.spacing = ggplot2::unit(4, "pt"))
  plot
}

.doeSurrogateSurfacePlot <- function(fit, options, what, result) {
  # the acquisition is shown in the slice through the first suggestion, so that the suggestion lies in the slice
  axes <- .doeSurrogatePlotAxes(fit, options, result[["allowed"]], suggestion = if (what == "acquisition") result[["x"]][1, ])
  grid <- .doeSurrogateGrid(fit, options, axes)
  responseName <- jaspBase::decodeColNames(options[["response"]])
  fillTitle <- switch(what,
                      mean        = responseName,
                      sd          = gettext("SD"),
                      acquisition = .doeSurrogateAcquisitionTitle(options))
  z <- switch(what, mean = grid[["mean"]], sd = grid[["sd"]],
              acquisition = .doeSurrogateAcquisitionValues(grid, result[["best"]], options)[["value"]])
  feasible <- if (what == "acquisition") .doeConstraintViolation(grid[["x"]], result[["constraints"]]) <= .doeConstraintTolerance(result[["constraints"]], fit[["lower"]], fit[["upper"]])

  h <- axes[["axes"]][1]
  points <- data.frame(x = fit[["x"]][, h], y = fit[["y"]])
  if (length(axes[["axes"]]) == 1) {
    df <- data.frame(x = grid[["x"]][, h], z = z)
    p <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = z))
    if (what == "mean") {
      df[["lower"]] <- grid[["mean"]] - stats::qnorm(0.975) * grid[["sd"]]
      df[["upper"]] <- grid[["mean"]] + stats::qnorm(0.975) * grid[["sd"]]
      p <- p + ggplot2::geom_ribbon(data = df, ggplot2::aes(x = x, ymin = lower, ymax = upper), inherit.aes = FALSE, fill = "grey80") +
        ggplot2::geom_line() +
        jaspGraphs::geom_point(data = points, ggplot2::aes(x = x, y = y))
    } else {
      if (what == "acquisition" && any(!feasible))
        p <- p + ggplot2::geom_rect(data = df[!feasible, , drop = FALSE],
                                    ggplot2::aes(xmin = x - diff(range(df$x)) / (2 * (nrow(df) - 1)), xmax = x + diff(range(df$x)) / (2 * (nrow(df) - 1)),
                                                 ymin = -Inf, ymax = Inf), inherit.aes = FALSE, fill = "grey85")
      p <- p + ggplot2::geom_line()
      if (what == "sd")
        p <- p + ggplot2::geom_rug(data = points, ggplot2::aes(x = x), inherit.aes = FALSE, sides = "b")
      if (what == "acquisition")
        p <- p + ggplot2::geom_vline(xintercept = result[["x"]][, h], linetype = "dashed", color = "red")
    }
    yName <- if (what == "mean") gettextf("%s (95%% band)", responseName) else fillTitle
    xBreaks <- jaspGraphs::getPrettyAxisBreaks(c(df$x, points$x))
    p <- p + ggplot2::scale_x_continuous(name = .doeSurrogateInputLabel(fit, h), breaks = xBreaks, limits = range(xBreaks)) +
      ggplot2::scale_y_continuous(name = yName)
    return(.doeSurrogateTheme(p, legend = "none"))
  }

  v  <- axes[["axes"]][2]
  df <- data.frame(x = grid[["x"]][, h], y = grid[["x"]][, v], z = z)
  # the cells that violate the constraints are grey: missing values of the fill scale. The interactive plot leaves out
  # missing cells, so the region that violates each constraint is also drawn as a grey polygon on the raster (a raster
  # or tiles would be converted cell by cell to the interactive plot, which takes very long)
  infeasibleCells <- what == "acquisition" && any(!feasible)
  if (infeasibleCells)
    df$z[!feasible] <- NA
  p <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = y)) +
    ggplot2::geom_raster(ggplot2::aes(fill = z)) +
    # a long title of the colour bar would make the interactive plot narrow
    ggplot2::scale_fill_viridis_c(name = .doeSurrogateWrapTitle(fillTitle), na.value = "grey75")
  if (infeasibleCells) {
    halfCell <- (fit[["upper"]][c(h, v)] - fit[["lower"]][c(h, v)]) / (2 * (options[["plotGridPoints"]] - 1))
    polygons <- .doeSurrogateInfeasiblePolygons(result[["constraints"]], axes,
                                                xRange = c(fit[["lower"]][h] - halfCell[1], fit[["upper"]][h] + halfCell[1]),
                                                yRange = c(fit[["lower"]][v] - halfCell[2], fit[["upper"]][v] + halfCell[2]),
                                                tolerance = .doeConstraintTolerance(result[["constraints"]], fit[["lower"]], fit[["upper"]]))
    if (!is.null(polygons))
      p <- p + ggplot2::geom_polygon(data = polygons, ggplot2::aes(x = x, y = y, group = violated), fill = "grey75", inherit.aes = FALSE)
  }
  if (isTRUE(stats::sd(df$z, na.rm = TRUE) > 0))
    p <- p + ggplot2::geom_contour(data = df[!is.na(df$z), , drop = FALSE], ggplot2::aes(z = z), color = "white", alpha = 0.6, bins = 8)
  # runs outside the search region (narrower bounds than the data) would widen the axes beyond the surface
  inRegion <- fit[["x"]][, h] >= fit[["lower"]][h] & fit[["x"]][, h] <= fit[["upper"]][h] &
    fit[["x"]][, v] >= fit[["lower"]][v] & fit[["x"]][, v] <= fit[["upper"]][v]
  p <- p + ggplot2::geom_point(data = data.frame(x = fit[["x"]][inRegion, h], y = fit[["x"]][inRegion, v]), shape = 21, fill = "white", color = "black", size = 2.5)
  if (what == "acquisition")
    p <- p + ggplot2::geom_point(data = data.frame(x = result[["x"]][, h], y = result[["x"]][, v]), shape = 23, fill = "red", color = "black", size = 4)
  p <- p + ggplot2::scale_x_continuous(name = .doeSurrogateInputLabel(fit, h), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(name = .doeSurrogateInputLabel(fit, v), expand = c(0, 0))
  .doeSurrogateTheme(p)
}

# The parts of the plotted rectangle (xRange by yRange) that violate the constraints in the slice: per constraint the
# rectangle clipped to the half-plane where it is violated (a convex polygon). NULL when no constraint is violated in it.
# A constraint that is met up to the tolerance (as for the cells of the surface) gives no polygon, e.g. one that is exactly
# active at the held values. The column `violated` holds the constraint as entered: the interactive plot shows it on hover.
.doeSurrogateInfeasiblePolygons <- function(constraints, axes, xRange, yRange, tolerance) {
  h <- axes[["axes"]][1]
  v <- axes[["axes"]][2]
  corners  <- cbind(x = xRange[c(1, 2, 2, 1)], y = yRange[c(1, 1, 2, 2)])
  polygons <- list()
  for (i in which(!duplicated(constraints[["labels"]]))) { # a constraint entered twice is drawn once
    a   <- constraints[["A"]][i, ]
    rhs <- constraints[["b"]][i] - sum(a[axes[["held"]]] * axes[["values"]][axes[["held"]]])
    excess  <- as.numeric(corners %*% a[c(h, v)] - rhs) - tolerance # > 0: violated
    if (max(excess) <= 0)
      next
    polygon <- NULL
    for (j in 1:4) { # clip the rectangle edge by edge
      k <- j %% 4 + 1
      if (excess[j] >= 0)
        polygon <- rbind(polygon, corners[j, ])
      if ((excess[j] > 0 && excess[k] < 0) || (excess[j] < 0 && excess[k] > 0))
        polygon <- rbind(polygon, corners[j, ] + excess[j] / (excess[j] - excess[k]) * (corners[k, ] - corners[j, ]))
    }
    if (!is.null(polygon) && nrow(polygon) >= 3)
      polygons[[length(polygons) + 1]] <- data.frame(x = polygon[, 1], y = polygon[, 2], violated = constraints[["labels"]][i])
  }
  if (length(polygons) == 0) NULL else do.call(rbind, polygons)
}

# a title of more than 12 characters is put on two lines, broken at the space closest to its middle
.doeSurrogateWrapTitle <- function(title) {
  spaces <- gregexpr(" ", title, fixed = TRUE)[[1]]
  if (nchar(title) <= 12 || spaces[1] == -1)
    return(title)
  at <- spaces[which.min(abs(spaces - nchar(title) / 2))]
  paste0(substr(title, 1, at - 1), "\n", substr(title, at + 1, nchar(title)))
}

.doeSurrogateObservedVsPredictedPlot <- function(fit, result, options) {
  if (is.null(fit[["leaveOneOut"]]))
    stop(gettext("Leave-one-out cross-validation could not be computed for this model."), call. = FALSE)
  df <- data.frame(observed  = fit[["y"]],
                   predicted = fit[["leaveOneOut"]][["mean"]],
                   lower     = fit[["leaveOneOut"]][["mean"]] - stats::qnorm(0.975) * fit[["leaveOneOut"]][["sd"]],
                   upper     = fit[["leaveOneOut"]][["mean"]] + stats::qnorm(0.975) * fit[["leaveOneOut"]][["sd"]])
  breaks <- jaspGraphs::getPrettyAxisBreaks(c(df$observed, df$lower, df$upper))
  responseName <- jaspBase::decodeColNames(options[["response"]])
  p <- ggplot2::ggplot(df, ggplot2::aes(x = observed, y = predicted)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = lower, ymax = upper), width = 0, color = "grey40") +
    jaspGraphs::geom_point() +
    ggplot2::scale_x_continuous(name = gettextf("Observed %s", responseName), breaks = breaks, limits = range(breaks)) +
    ggplot2::scale_y_continuous(name = gettextf("Leave-one-out prediction (95%% interval)"), breaks = breaks, limits = range(breaks))
  .doeSurrogateTheme(p, legend = "none")
}

# type of each run: initial design or later (infill) run; all alike when the number of initial runs is unknown (0)
.doeSurrogateRunType <- function(fit, options) {
  nInitial <- options[["numberOfInitialRuns"]]
  if (nInitial == 0)
    return(factor(rep(gettext("Run"), length(fit[["y"]]))))
  factor(ifelse(fit[["rowNumbers"]] <= nInitial, gettext("Initial design"), gettext("Later run")),
         levels = c(gettext("Initial design"), gettext("Later run")))
}

.doeSurrogateInfillPathPlot <- function(fit, result, options) {
  axes     <- .doeSurrogatePlotAxes(fit, options, result[["allowed"]])
  h        <- axes[["axes"]][1]
  runType  <- .doeSurrogateRunType(fit, options)
  nextName <- gettext("Suggested next run")
  nRows    <- length(fit[["y"]])
  lastRow  <- max(fit[["rowNumbers"]])
  if (length(axes[["axes"]]) == 1) {
    runs <- data.frame(x = fit[["x"]][, h], y = fit[["rowNumbers"]], type = runType)
    nextRuns <- data.frame(x = result[["x"]][, h], y = lastRow + seq_len(nrow(result[["x"]])))
    xName <- .doeSurrogateInputLabel(fit, h)
    yName <- gettext("Row")
  } else {
    v <- axes[["axes"]][2]
    runs <- data.frame(x = fit[["x"]][, h], y = fit[["x"]][, v], type = runType)
    nextRuns <- data.frame(x = result[["x"]][, h], y = result[["x"]][, v])
    xName <- .doeSurrogateInputLabel(fit, h)
    yName <- .doeSurrogateInputLabel(fit, v)
  }
  runs[["label"]] <- fit[["rowNumbers"]]
  later <- runType != gettext("Initial design") & options[["numberOfInitialRuns"]] > 0
  # path: the last initial run, the later runs in row order, then the suggestions
  pathStart <- if (options[["numberOfInitialRuns"]] > 0) max(which(!later), 0) else nRows
  pathIndex <- c(if (pathStart > 0) pathStart, which(later))
  path     <- rbind(runs[pathIndex, c("x", "y")], nextRuns)
  segments <- data.frame(x = path$x[-nrow(path)], y = path$y[-nrow(path)], xend = path$x[-1], yend = path$y[-1])

  # the runs and the suggestions are one layer with one variable for fill, shape and size, so that there is one legend:
  # with a legend per aesthetic, the interactive plot labels the entries with the values of all of them, e.g. "(Run,1)"
  pointTypes <- c(levels(runType), nextName)
  points     <- rbind(data.frame(runs[c("x", "y")], type = as.character(runs[["type"]])),
                      data.frame(nextRuns[c("x", "y")], type = rep(nextName, nrow(nextRuns))))
  points[["type"]] <- factor(points[["type"]], levels = pointTypes)
  p <- ggplot2::ggplot() +
    ggplot2::geom_segment(data = segments, ggplot2::aes(x = x, y = y, xend = xend, yend = yend), color = "grey55",
                          arrow = ggplot2::arrow(length = ggplot2::unit(0.1, "inches"), type = "open")) +
    ggplot2::geom_point(data = points, ggplot2::aes(x = x, y = y, fill = type, shape = type, size = type), color = "black") +
    ggplot2::scale_fill_manual(name = NULL, values = stats::setNames(c(c("white", "#56B4E9")[seq_len(nlevels(runType))], "red"), pointTypes)) +
    ggplot2::scale_shape_manual(name = NULL, values = stats::setNames(c(rep(21, nlevels(runType)), 23), pointTypes)) +
    ggplot2::scale_size_manual(name = NULL, values = stats::setNames(c(rep(3, nlevels(runType)), 4.5), pointTypes))
  if (any(later) && length(axes[["axes"]]) > 1)
    p <- p + ggrepel::geom_text_repel(data = runs[later, , drop = FALSE], ggplot2::aes(x = x, y = y, label = label), size = 3.5,
                                      seed = 1, min.segment.length = Inf, max.overlaps = Inf)
  xBreaks <- jaspGraphs::getPrettyAxisBreaks(c(runs$x, nextRuns$x, fit[["lower"]][h], fit[["upper"]][h]))
  yBreaks <- jaspGraphs::getPrettyAxisBreaks(c(runs$y, nextRuns$y, if (length(axes[["axes"]]) > 1) fit[["lower"]][v], if (length(axes[["axes"]]) > 1) fit[["upper"]][v]))
  p <- p + ggplot2::scale_x_continuous(name = xName, breaks = xBreaks, limits = range(xBreaks)) +
    ggplot2::scale_y_continuous(name = yName, breaks = yBreaks, limits = range(yBreaks))
  # the legend is on the right: below the plot, the interactive plot draws it over the title of the horizontal axis
  .doeSurrogateTheme(p)
}

# the best so far is over the allowed runs (inside the search region, satisfying the constraints); other runs are open
# points and do not count
.doeSurrogateConvergencePlot <- function(fit, result, options) {
  allowed <- result[["allowed"]]
  allowedY <- ifelse(allowed, fit[["y"]], if (options[["goal"]] == "maximize") -Inf else Inf)
  best     <- if (options[["goal"]] == "maximize") cummax(allowedY) else cummin(allowedY)
  best[!is.finite(best)] <- NA
  df <- data.frame(row = fit[["rowNumbers"]], y = fit[["y"]], best = best)
  responseName   <- jaspBase::decodeColNames(options[["response"]])
  bestName       <- gettext("Best so far")
  observedName   <- gettext("Observed")
  notAllowedName <- gettext("Excluded run")
  xBreaks <- jaspGraphs::getPrettyAxisBreaks(df$row)
  yBreaks <- jaspGraphs::getPrettyAxisBreaks(df$y)
  p <- ggplot2::ggplot(df)
  if (options[["numberOfInitialRuns"]] > 0 && options[["numberOfInitialRuns"]] < max(df$row))
    p <- p + ggplot2::geom_vline(xintercept = options[["numberOfInitialRuns"]] + 0.5, linetype = "dashed", color = "grey50")
  if (any(!is.na(df$best)))
    p <- p + ggplot2::geom_step(data = df[!is.na(df$best), , drop = FALSE], ggplot2::aes(x = row, y = best, color = bestName), linewidth = 1)
  p <- p + ggplot2::geom_point(data = df[allowed, , drop = FALSE], ggplot2::aes(x = row, y = y, color = observedName), size = 2.5)
  colours <- stats::setNames(c("black", "grey50"), c(bestName, observedName))
  if (!all(allowed)) {
    p <- p + ggplot2::geom_point(data = df[!allowed, , drop = FALSE], ggplot2::aes(x = row, y = y, color = notAllowedName), size = 2.5, shape = 1)
    colours <- c(colours, stats::setNames("#D55E00", notAllowedName))
  }
  p <- p + ggplot2::scale_color_manual(name = NULL, values = colours, breaks = names(colours)) +
    ggplot2::scale_x_continuous(name = gettext("Row"), breaks = xBreaks, limits = range(xBreaks)) +
    ggplot2::scale_y_continuous(name = responseName, breaks = yBreaks, limits = range(yBreaks))
  .doeSurrogateTheme(p)
}

.doeSurrogateConstrainedSpacePlot <- function(fit, result, options) {
  constraints <- result[["constraints"]]
  if (is.null(constraints))
    stop(gettext("Enter linear constraints to show the constrained search space."), call. = FALSE)
  # the slice through the first suggestion, so that the suggestion lies in the plotted slice
  axes <- .doeSurrogatePlotAxes(fit, options, result[["allowed"]], suggestion = result[["x"]][1, ])
  if (length(axes[["axes"]]) < 2)
    stop(gettext("The constrained search space is shown for two inputs; the analysis has only one."), call. = FALSE)
  h <- axes[["axes"]][1]
  v <- axes[["axes"]][2]

  nGrid  <- options[["plotGridPoints"]]
  values <- list(seq(fit[["lower"]][h], fit[["upper"]][h], length.out = nGrid), seq(fit[["lower"]][v], fit[["upper"]][v], length.out = nGrid))
  grid   <- as.matrix(expand.grid(values))
  x      <- matrix(axes[["values"]], nrow = nrow(grid), ncol = length(axes[["values"]]), byrow = TRUE)
  x[, c(h, v)] <- grid
  tolerance <- .doeConstraintTolerance(constraints, fit[["lower"]], fit[["upper"]])
  region    <- data.frame(x = grid[, 1], y = grid[, 2], shade = ifelse(.doeConstraintViolation(x, constraints) > tolerance, 1, 0))

  # the runs (by status) and the suggestions are one layer with one variable for colour, shape and size, so that there
  # is one legend (see .doeSurrogateInfillPathPlot)
  feasibleName   <- gettext("Feasible")
  infeasibleName <- gettext("Violates constraints")
  nextName       <- gettext("Suggested next run")
  pointTypes     <- c(feasibleName, infeasibleName, nextName)
  points <- data.frame(x = c(fit[["x"]][, h], result[["x"]][, h]), y = c(fit[["x"]][, v], result[["x"]][, v]),
                       type = factor(c(ifelse(.doeConstraintViolation(fit[["x"]], constraints) > tolerance, infeasibleName, feasibleName),
                                       rep(nextName, nrow(result[["x"]]))), levels = pointTypes))

  # boundary of each constraint in the slice: a_h * x + a_v * y = b - sum of the held terms
  lines <- list()
  for (i in seq_len(nrow(constraints[["A"]]))) {
    a   <- constraints[["A"]][i, ]
    rhs <- constraints[["b"]][i] - sum(a[axes[["held"]]] * axes[["values"]][axes[["held"]]])
    if (a[v] != 0)
      lines[[length(lines) + 1]] <- data.frame(type = "abline", slope = -a[h] / a[v], intercept = rhs / a[v], xintercept = NA)
    else if (a[h] != 0)
      lines[[length(lines) + 1]] <- data.frame(type = "vline", slope = NA, intercept = NA, xintercept = rhs / a[h])
  }
  lines <- do.call(rbind, lines)

  # the region is one raster with a continuous fill (white: feasible, grey: violates a constraint), the runs are
  # coloured by status; a raster with transparency would be converted cell by cell to the interactive plot (very slow)
  p <- ggplot2::ggplot() +
    ggplot2::geom_raster(data = region, ggplot2::aes(x = x, y = y, fill = shade)) +
    ggplot2::scale_fill_gradient(low = "white", high = "grey75", limits = c(0, 1), guide = "none")
  if (!is.null(lines)) {
    ablines <- lines[lines$type == "abline", , drop = FALSE]
    vlines  <- lines[lines$type == "vline", , drop = FALSE]
    if (nrow(ablines) > 0)
      p <- p + ggplot2::geom_abline(data = ablines, ggplot2::aes(slope = slope, intercept = intercept), linetype = "dashed")
    if (nrow(vlines) > 0)
      p <- p + ggplot2::geom_vline(data = vlines, ggplot2::aes(xintercept = xintercept), linetype = "dashed")
  }
  p <- p +
    # the fill (used by the diamond only) is not mapped: the fill scale is the one of the region
    ggplot2::geom_point(data = points, ggplot2::aes(x = x, y = y, color = type, shape = type, size = type), fill = "red") +
    ggplot2::scale_color_manual(name = NULL, values = stats::setNames(c("#009E73", "#D55E00", "black"), pointTypes)) +
    ggplot2::scale_shape_manual(name = NULL, values = stats::setNames(c(16, 16, 23), pointTypes)) +
    ggplot2::scale_size_manual(name = NULL, values = stats::setNames(c(3, 3, 4.5), pointTypes)) +
    ggplot2::scale_x_continuous(name = .doeSurrogateInputLabel(fit, h)) +
    ggplot2::scale_y_continuous(name = .doeSurrogateInputLabel(fit, v)) +
    ggplot2::coord_cartesian(xlim = c(fit[["lower"]][h], fit[["upper"]][h]), ylim = c(fit[["lower"]][v], fit[["upper"]][v]), expand = FALSE)
  # the legend is on the right: below the plot, the interactive plot draws it over the title of the horizontal axis
  .doeSurrogateTheme(p)
}

# predicted mean, acquisition, infill path and convergence in one figure
.doeSurrogateDashboard <- function(fit, result, options) {
  panels <- list(
    .doeSurrogateSurfacePlot(fit, options, "mean", result) + ggplot2::ggtitle(gettext("Predicted mean")),
    .doeSurrogateSurfacePlot(fit, options, "acquisition", result) + ggplot2::ggtitle(gettext("Acquisition function")),
    .doeSurrogateInfillPathPlot(fit, result, options) + ggplot2::ggtitle(gettext("Infill path")),
    .doeSurrogateConvergencePlot(fit, result, options) + ggplot2::ggtitle(gettext("Convergence"))
  )
  panels <- lapply(panels, function(panel) panel + ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5)))
  # a figure that is not converted to an interactive plot: that would show only one of the panel titles and draw the colour
  # bars of both surfaces and the legends at the same place
  jaspGraphs:::jaspGraphsPlot$new(subplots = panels, layout = matrix(1:4, nrow = 2, byrow = TRUE))
}
