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

#' @export
doeOptimalDesignInternal <- function(jaspResults, dataset, options, ...) {

  .doeOptimalComputeDesign(jaspResults, options)
  result <- jaspResults[["doeOptimalDesignState"]]$object

  .doeOptimalSummaryTable(jaspResults, options, result)

  if (!is.null(result[["error"]]))
    return()

  display <- .doeOptimalDisplayDesign(options, result)
  .doeOptimalDesignTable(jaspResults, options, result, display)
  .doeRsmExportDesign(options, display, result[["factorNames"]], 2L + seq_along(result[["factorNames"]]))
}

# limits that keep the exchange algorithm responsive
.doeOptimalMaxCandidates   <- function() 10000
.doeOptimalMaxSearchPoints <- function() 20000
.doeOptimalMaxWork         <- function() 1.5e8

.doeOptimalBaseDependencies <- function() {
  return(c(
    "numberOfContinuous", "continuousVariables", "numberOfCategorical", "categoricalNoLevels", "categoricalVariables",
    "optimalityCriterion", "modelOrder", "numberOfRuns", "allowRepeatedRuns", "optimizationRepeats",
    "candidateConstraints", "setSeed", "seed", "randomSeed"
  ))
}

.doeOptimalCriterionLetter <- function(criterion) {
  switch(criterion, "dOptimal" = "D", "aOptimal" = "A", "iOptimal" = "I")
}

.doeOptimalCitations <- function() {
  c(
    "Fedorov, V. V. (1972). Theory of Optimal Experiments. New York: Academic Press.",
    "Myers, R. H., Montgomery, D. C., & Anderson-Cook, C. M. (2016). Response Surface Methodology: Process and Product Optimization Using Designed Experiments (4th ed.). Hoboken, NJ: Wiley.",
    "Wheeler, R. E. (2004). optFederov. AlgDesign. The R project for statistical computing."
  )
}

# errors in the user's input, shown as they are; other errors get a prefix
.doeOptimalStop <- function(message) {
  stop(structure(class = c("doeOptimalInputError", "error", "condition"), list(message = message, call = NULL)))
}

.doeOptimalComputeDesign <- function(jaspResults, options) {

  if (!is.null(jaspResults[["doeOptimalDesignState"]]))
    return()

  state <- createJaspState()
  state$dependOn(options = .doeOptimalBaseDependencies())
  jaspResults[["doeOptimalDesignState"]] <- state

  state$object <- tryCatch(
    .doeOptimalGenerateDesign(options),
    doeOptimalInputError = function(e) list(error = conditionMessage(e)),
    error                = function(e) list(error = gettextf("The design could not be generated: %1$s", conditionMessage(e)))
  )
}

# Factors ----

.doeOptimalTableColumns <- function(tableView) {
  lapply(tableView, function(column) unlist(column[["values"]]))
}

.doeOptimalFactorSpec <- function(options) {

  nContinuous  <- options[["numberOfContinuous"]]
  nCategorical <- options[["numberOfCategorical"]]

  if (nContinuous + nCategorical == 0)
    .doeOptimalStop(gettext("Add at least one factor."))

  continuous <- data.frame(name = character(0), low = numeric(0), high = numeric(0), levels = numeric(0))
  if (nContinuous > 0) {
    columns <- .doeOptimalTableColumns(options[["continuousVariables"]])
    getColumn <- function(i) if (length(columns) >= i) columns[[i]][seq_len(nContinuous)] else rep(NA, nContinuous)
    continuous <- data.frame(
      name   = trimws(as.character(getColumn(1L))),
      low    = suppressWarnings(as.numeric(getColumn(2L))),
      high   = suppressWarnings(as.numeric(getColumn(3L))),
      levels = suppressWarnings(as.numeric(getColumn(4L)))
    )
  }

  categoricalNames  <- character(0)
  categoricalLevels <- list()
  if (nCategorical > 0) {
    columns <- .doeOptimalTableColumns(options[["categoricalVariables"]])
    categoricalNames <- trimws(as.character(columns[[1L]][seq_len(nCategorical)]))
    for (i in seq_len(nCategorical)) {
      levels <- vapply(columns[-1L], function(column) if (length(column) >= i) as.character(column[[i]]) else "", character(1L))
      levels <- unique(trimws(levels[!is.na(levels)]))
      categoricalLevels[[i]] <- levels[levels != ""]
    }
  }

  allNames <- c(continuous[["name"]], categoricalNames)
  if (anyNA(allNames) || any(allNames == ""))
    .doeOptimalStop(gettext("Every factor needs a name."))
  if (anyDuplicated(allNames))
    .doeOptimalStop(gettextf("Factor names must be unique; '%1$s' is used more than once.", allNames[anyDuplicated(allNames)]))

  for (i in seq_len(nContinuous)) {
    row <- continuous[i, ]
    if (!is.finite(row[["low"]]) || !is.finite(row[["high"]]) || row[["low"]] >= row[["high"]])
      .doeOptimalStop(gettextf("The low level of factor '%1$s' must be a number below its high level.", row[["name"]]))
    if (!is.finite(row[["levels"]]) || row[["levels"]] < 2 || row[["levels"]] != round(row[["levels"]]))
      .doeOptimalStop(gettextf("The number of candidate levels of factor '%1$s' must be a whole number of at least 2.", row[["name"]]))
  }

  for (i in seq_len(nCategorical)) {
    if (length(categoricalLevels[[i]]) < 2)
      .doeOptimalStop(gettextf("The discrete factor '%1$s' needs at least two different levels.", categoricalNames[i]))
  }

  return(list(
    continuous        = continuous,
    categoricalNames  = categoricalNames,
    categoricalLevels = categoricalLevels,
    continuousKeys    = sprintf("x%d", seq_len(nContinuous)),
    categoricalKeys   = sprintf("x_cat%d", seq_len(nCategorical))
  ))
}

# Candidate set and model ----

.doeOptimalCandidateSet <- function(spec) {
  codedLevels <- lapply(spec[["continuous"]][["levels"]], function(n) seq(-1, 1, length.out = n))
  levels      <- c(codedLevels, spec[["categoricalLevels"]])
  names(levels) <- c(spec[["continuousKeys"]], spec[["categoricalKeys"]])

  nCandidates <- prod(lengths(levels))
  if (nCandidates > .doeOptimalMaxCandidates())
    .doeOptimalStop(gettextf("All combinations of the candidate levels give %1$s candidate points; at most %2$s are possible. Use fewer factors or fewer candidate levels.",
                             format(nCandidates, big.mark = ",", scientific = FALSE), format(.doeOptimalMaxCandidates(), big.mark = ",")))

  # the first factor varies fastest, as in a factorial design in standard order
  return(expand.grid(levels, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE))
}

.doeOptimalDecodeContinuous <- function(candidates, spec) {
  continuous <- spec[["continuous"]]
  for (i in seq_len(nrow(continuous))) {
    key <- spec[["continuousKeys"]][i]
    candidates[[key]] <- round(continuous[["low"]][i] + (candidates[[key]] + 1) / 2 * (continuous[["high"]][i] - continuous[["low"]][i]), 10)
  }
  return(candidates)
}

# The model matrix in the coding of the efficiencies: continuous factors from -1 to 1, discrete factors with orthonormal
# contrasts scaled so that a balanced design has unit variance (a two-level factor is coded -1 and 1). The columns are in
# the order of model.matrix(): main effects and squared terms, then two-factor interactions.
.doeOptimalModelMatrix <- function(candidates, spec, modelOrder) {

  continuousNames <- spec[["continuous"]][["name"]]
  allNames        <- c(continuousNames, spec[["categoricalNames"]])

  blocks <- list()
  for (i in seq_along(continuousNames))
    blocks[[i]] <- matrix(candidates[[spec[["continuousKeys"]][i]]], ncol = 1L)
  for (i in seq_along(spec[["categoricalNames"]])) {
    levels   <- spec[["categoricalLevels"]][[i]]
    contrast <- stats::contr.poly(length(levels)) * sqrt(length(levels))
    blocks[[length(continuousNames) + i]] <- contrast[match(candidates[[spec[["categoricalKeys"]][i]]], levels), , drop = FALSE]
  }

  columns   <- blocks
  termNames <- allNames

  if (modelOrder == "quadratic") {
    for (i in which(spec[["continuous"]][["levels"]] >= 3)) {
      columns   <- c(columns, list(blocks[[i]]^2))
      termNames <- c(termNames, paste0(continuousNames[i], "\u00B2"))
    }
  }

  if (modelOrder %in% c("interactions", "quadratic") && length(blocks) > 1) {
    pairs <- utils::combn(length(blocks), 2L)
    for (j in seq_len(ncol(pairs))) {
      a <- pairs[1L, j]
      b <- pairs[2L, j]
      # all products of the columns of both factors, the columns of the first factor varying fastest
      index     <- expand.grid(seq_len(ncol(blocks[[a]])), seq_len(ncol(blocks[[b]])))
      columns   <- c(columns, list(blocks[[a]][, index[[1L]], drop = FALSE] * blocks[[b]][, index[[2L]], drop = FALSE]))
      termNames <- c(termNames, paste(allNames[a], allNames[b], sep = "\u00D7"))
    }
  }

  x <- do.call(cbind, columns)
  colnames(x) <- paste0("t", seq_len(ncol(x)))
  return(list(x = x, termNames = termNames))
}

.doeOptimalModelLabel <- function(modelOrder) {
  switch(modelOrder,
    "linear"       = gettext("Linear (main effects)"),
    "interactions" = gettext("Main effects and two-factor interactions"),
    "quadratic"    = gettext("Full quadratic")
  )
}

# Design criteria with M = X'X / n for the design and the scaled prediction variance d(x) = x' M^-1 x over the candidate points
.doeOptimalCriteria <- function(designX, candidateX) {
  n  <- nrow(designX)
  p  <- ncol(designX)
  m  <- crossprod(designX) / n
  mi <- solve(m)
  d  <- rowSums((candidateX %*% mi) * candidateX)
  return(list(
    D    = det(m)^(1 / p),
    A    = sum(diag(mi)) / p,
    I    = mean(d),
    maxD = max(d),
    G    = p / max(d)
  ))
}

# Constraints ----

# Linear constraints on the continuous factors in the units entered in the factor table, e.g. "A + B <= 1.5; 2*A - C >= 0".
# A small tokeniser reads each side as a linear combination of factor names and numbers; the text is never evaluated.
.doeOptimalParseConstraints <- function(text, continuousNames, categoricalNames) {

  pieces <- trimws(unlist(strsplit(text, "[;\n\r]+")))
  pieces <- pieces[pieces != ""]

  if (length(pieces) > 0 && length(continuousNames) == 0)
    .doeOptimalStop(gettext("Constraints can only use continuous factors, but the design has none."))

  constraints <- list()
  for (piece in pieces) {
    operators <- regmatches(piece, gregexpr("<=|>=|=<|=>|==|<|>|=", piece))[[1L]]
    if (length(operators) != 1L || !operators %in% c("<=", ">=", "<", ">"))
      .doeOptimalStop(gettextf("The constraint '%1$s' must contain exactly one comparison: <=, >=, < or >.", piece))

    sides <- regmatches(piece, regexpr(operators, piece, fixed = TRUE), invert = TRUE)[[1L]]
    lhs <- .doeOptimalParseLinear(sides[1L], piece, continuousNames, categoricalNames)
    rhs <- .doeOptimalParseLinear(sides[2L], piece, continuousNames, categoricalNames)

    coefficients <- lhs[["coefficients"]] - rhs[["coefficients"]]
    if (all(coefficients == 0))
      .doeOptimalStop(gettextf("The constraint '%1$s' contains no continuous factor.", piece))

    constraints[[length(constraints) + 1L]] <- list(
      text         = piece,
      operator     = operators,
      coefficients = coefficients,
      constant     = lhs[["constant"]] - rhs[["constant"]]
    )
  }
  return(constraints)
}

.doeOptimalTokenise <- function(expression, constraintText, continuousNames, categoricalNames) {

  knownNames <- c(continuousNames, categoricalNames)
  knownNames <- knownNames[order(-nchar(knownNames))] # the longest name first, so that "x10" is not read as "x1"
  isNameCharacter <- function(character) grepl("^[[:alnum:]_.]$", character)
  # the known name at the start of text, if any; a name that ends in a letter, digit, "_" or "." must not continue in the text
  matchName <- function(text) {
    for (candidate in knownNames) {
      if (startsWith(text, candidate)) {
        nextCharacter <- substr(text, nchar(candidate) + 1L, nchar(candidate) + 1L)
        if (!isNameCharacter(substring(candidate, nchar(candidate))) || !isNameCharacter(nextCharacter))
          return(candidate)
      }
    }
    return(NULL)
  }

  tokens   <- list()
  position <- 1L
  while (position <= nchar(expression)) {
    rest      <- substring(expression, position)
    character <- substr(rest, 1L, 1L)

    if (grepl("^[[:space:]]$", character)) {
      position <- position + 1L
      next
    }

    if (character %in% c("+", "-", "*")) {
      tokens[[length(tokens) + 1L]] <- list(type = "operator", value = character)
      position <- position + 1L
      next
    }

    name <- matchName(rest)
    if (!is.null(name)) {
      if (name %in% categoricalNames)
        .doeOptimalStop(gettextf("The constraint '%1$s' uses the discrete factor '%2$s'. Only continuous factors can be used in constraints.", constraintText, name))
      tokens[[length(tokens) + 1L]] <- list(type = "name", value = name)
      position <- position + nchar(name)
      next
    }

    number <- regmatches(rest, regexpr("^([0-9]+\\.?[0-9]*|\\.[0-9]+)", rest))
    if (length(number) == 1L) {
      # an exponent ("1e3"), unless a factor name follows the number ("2E + 1" with a factor E is 2 * E + 1)
      afterNumber <- substring(rest, nchar(number) + 1L)
      exponent    <- regmatches(afterNumber, regexpr("^[eE][-+]?[0-9]+", afterNumber))
      if (length(exponent) == 1L && is.null(matchName(afterNumber)))
        number <- paste0(number, exponent)
      tokens[[length(tokens) + 1L]] <- list(type = "number", value = as.numeric(number))
      position <- position + nchar(number)
      next
    }

    unknown <- regmatches(rest, regexpr("^[^-+*<>=[:space:]]+", rest))
    .doeOptimalStop(gettextf("The constraint '%1$s' contains '%2$s', which is not a factor name or a number. The continuous factors are: %3$s.",
                             constraintText, unknown, paste(continuousNames, collapse = ", ")))
  }
  return(tokens)
}

.doeOptimalParseLinear <- function(expression, constraintText, continuousNames, categoricalNames) {

  syntaxError <- function()
    .doeOptimalStop(gettextf("The constraint '%1$s' could not be read. Write each side as a sum of factor names, optionally multiplied by a number, and numbers, e.g. '2*A - B <= 1.5'.", constraintText))

  tokens       <- .doeOptimalTokenise(expression, constraintText, continuousNames, categoricalNames)
  coefficients <- stats::setNames(numeric(length(continuousNames)), continuousNames)
  constant     <- 0

  if (length(tokens) == 0L)
    syntaxError()

  type  <- function(i) if (i <= length(tokens)) tokens[[i]][["type"]] else "end"
  value <- function(i) tokens[[i]][["value"]]

  i <- 1L
  while (i <= length(tokens)) {
    sign <- 1
    if (type(i) == "operator" && value(i) %in% c("+", "-")) {
      sign <- if (value(i) == "-") -1 else 1
      i <- i + 1L
    } else if (i > 1L) {
      syntaxError()
    }

    # a term: numbers and at most one factor name, multiplied with "*" or written next to each other ("2A")
    factor <- sign
    name   <- NULL
    repeat {
      if (type(i) == "number") {
        factor <- factor * value(i)
      } else if (type(i) == "name") {
        if (!is.null(name))
          .doeOptimalStop(gettextf("The constraint '%1$s' multiplies two factors. Only linear constraints are possible.", constraintText))
        name <- value(i)
      } else {
        syntaxError()
      }
      i <- i + 1L
      if (type(i) == "operator" && value(i) == "*") {
        i <- i + 1L
      } else if (type(i - 1L) == "number" && type(i) == "name") {
        # implicit multiplication, e.g. "2A"
      } else {
        break
      }
    }

    if (is.null(name)) {
      constant <- constant + factor
    } else {
      coefficients[[name]] <- coefficients[[name]] + factor
    }

    if (type(i) != "end" && !(type(i) == "operator" && value(i) %in% c("+", "-")))
      syntaxError()
  }

  return(list(coefficients = coefficients, constant = constant))
}

.doeOptimalFeasible <- function(uncodedContinuous, constraints) {
  feasible <- rep(TRUE, nrow(uncodedContinuous))
  for (constraint in constraints) {
    value     <- drop(uncodedContinuous %*% constraint[["coefficients"]]) + constraint[["constant"]]
    tolerance <- 1e-9 * (1 + sum(abs(constraint[["coefficients"]]) * apply(abs(uncodedContinuous), 2L, max)) + abs(constraint[["constant"]]))
    feasible  <- feasible & switch(constraint[["operator"]],
      "<=" = value <=  tolerance,
      "<"  = value <  -tolerance,
      ">=" = value >= -tolerance,
      ">"  = value >   tolerance
    )
  }
  return(feasible)
}

# Design ----

.doeOptimalGenerateDesign <- function(options) {

  spec       <- .doeOptimalFactorSpec(options)
  candidates <- .doeOptimalCandidateSet(spec)
  nAll       <- nrow(candidates)

  constraints <- .doeOptimalParseConstraints(options[["candidateConstraints"]], spec[["continuous"]][["name"]], spec[["categoricalNames"]])
  if (length(constraints) > 0) {
    uncoded <- as.matrix(.doeOptimalDecodeContinuous(candidates, spec)[spec[["continuousKeys"]]])
    candidates <- candidates[.doeOptimalFeasible(uncoded, constraints), , drop = FALSE]
    rownames(candidates) <- NULL
    if (nrow(candidates) == 0L)
      .doeOptimalStop(gettext("The constraints exclude all candidate points."))
  }
  nFeasible <- nrow(candidates)

  model      <- .doeOptimalModelMatrix(candidates, spec, options[["modelOrder"]])
  candidateX <- cbind(1, model[["x"]])
  nTerms     <- ncol(candidateX)
  nRuns      <- options[["numberOfRuns"]]

  if (nRuns < nTerms)
    .doeOptimalStop(gettextf("The model has %1$s parameters, so the design needs at least %1$s runs. Increase the number of runs or choose a smaller model.", nTerms))

  if (qr(candidateX)$rank < nTerms)
    .doeOptimalStop(gettextf("The %1$s candidate points cannot estimate all %2$s parameters of the model. Add candidate levels, relax the constraints or choose a smaller model.", nFeasible, nTerms))

  # optFederov picks each row of its candidate list at most once, so repeated runs need copies of the candidate points.
  # A point can occur at most nRuns - nTerms + 1 times in a design that estimates the model.
  copies <- 1L
  if (options[["allowRepeatedRuns"]])
    copies <- max(1L, min(nRuns - nTerms + 1L, floor(.doeOptimalMaxSearchPoints() / nFeasible)))

  if (nRuns > copies * nFeasible) {
    if (options[["allowRepeatedRuns"]])
      .doeOptimalStop(gettextf("%1$s runs are too many for the %2$s candidate points. Reduce the number of runs.", nRuns, nFeasible))
    else
      .doeOptimalStop(gettextf("Without repeated runs, the design can have at most %1$s runs, the number of candidate points. Allow repeated runs, add candidate levels, relax the constraints or reduce the number of runs.", nFeasible))
  }

  # the exchange algorithm takes about a minute for 1.5e8 (search points x runs x parameters x random starts)
  work <- as.numeric(nFeasible) * copies * nRuns * nTerms * options[["optimizationRepeats"]]
  if (work > .doeOptimalMaxWork())
    .doeOptimalStop(gettextf("This search would take too long: %1$s candidate points, %2$s runs, %3$s model parameters and %4$s random starts. Use fewer random starts, fewer candidate levels or runs, or a smaller model.",
                             nFeasible, nRuns, nTerms, options[["optimizationRepeats"]]))

  searchData <- as.data.frame(model[["x"]][rep(seq_len(nFeasible), copies), , drop = FALSE])
  criterion  <- .doeOptimalCriterionLetter(options[["optimalityCriterion"]])
  seed       <- .doeGetSeed(options)

  repeats <- options[["optimizationRepeats"]]
  set.seed(seed)
  fit <- tryCatch(
    AlgDesign::optFederov(frml = ~ ., data = searchData, nTrials = nRuns, criterion = criterion, nRepeats = repeats),
    error = function(e) if (grepl("singular", conditionMessage(e), ignore.case = TRUE)) NULL else stop(e)
  )
  # optFederov stops when all its random starting designs are singular, or when its A or I exchange meets a design that
  # becomes singular after removing a run (e.g. saturated designs or repeated points). Then use the in-house exchange.
  if (is.null(fit)) {
    candidateRows <- .doeOptimalFedorovExchange(candidateX, nRuns, criterion, repeats, options[["allowRepeatedRuns"]])
  } else {
    candidateRows <- (fit[["rows"]] - 1L) %% nFeasible + 1L
  }
  candidateRows <- sort(candidateRows) # standard order: the order of the candidate list
  runOrder      <- sample(seq_len(nRuns))

  return(list(
    design         = candidates[candidateRows, , drop = FALSE],
    standardOrder  = seq_len(nRuns),
    runOrder       = runOrder,
    spec           = spec,
    factorNames    = c(spec[["continuous"]][["name"]], spec[["categoricalNames"]]),
    criterion      = criterion,
    criteria       = .doeOptimalCriteria(candidateX[candidateRows, , drop = FALSE], candidateX),
    nTerms         = nTerms,
    termNames      = model[["termNames"]],
    nAll           = nAll,
    nFeasible      = nFeasible,
    nConstraints   = length(constraints),
    nDistinct      = length(unique(candidateRows)),
    maxRepeats     = if (!is.null(fit) && options[["allowRepeatedRuns"]] && copies < nRuns - nTerms + 1L) copies else NA,
    seed           = seed
  ))
}

# A random design that estimates the model: distinct candidate points in random order, kept while they increase the rank,
# then random further runs
.doeOptimalStartingRows <- function(candidateX, nRuns, allowRepeats) {
  nCandidates <- nrow(candidateX)
  chosen      <- integer(0)
  rank        <- 0L
  for (i in sample.int(nCandidates)) {
    newRank <- qr(candidateX[c(chosen, i), , drop = FALSE])$rank
    if (newRank > rank) {
      chosen <- c(chosen, i)
      rank   <- newRank
    }
    if (rank == ncol(candidateX))
      break
  }
  nMore <- nRuns - length(chosen)
  if (allowRepeats)
    return(c(chosen, sample.int(nCandidates, nMore, replace = TRUE)))
  others <- setdiff(seq_len(nCandidates), chosen)
  return(c(chosen, others[sample.int(length(others), nMore)]))
}

# Fedorov's exchange for an exact design: in every step, exchange the design run and candidate point that improve the
# criterion most, until no exchange improves it. Criteria with V = (X'X)^-1: D maximizes det(X'X); A minimizes trace(V);
# I minimizes trace(W V), with W the average of x x' over the candidate points. The change of each criterion for all
# exchanges of one run follows from the rank-one updates of X'X (add the candidate point, then remove the run), so a
# saturated design or a design with repeated points is no problem. Returns the candidate rows of the best design.
.doeOptimalFedorovExchange <- function(candidateX, nRuns, criterion, repeats, allowRepeats) {

  nCandidates   <- nrow(candidateX)
  weights       <- if (criterion == "I") crossprod(candidateX) / nCandidates else diag(ncol(candidateX))
  maxIterations <- 100L + 20L * nRuns

  criterionValue <- function(rows) {
    information <- crossprod(candidateX[rows, , drop = FALSE])
    if (criterion == "D") -determinant(information)$modulus else sum(weights * solve(information))
  }

  bestRows  <- NULL
  bestValue <- Inf
  for (start in seq_len(repeats)) {
    rows <- .doeOptimalStartingRows(candidateX, nRuns, allowRepeats)
    for (iteration in seq_len(maxIterations)) {
      v       <- solve(crossprod(candidateX[rows, , drop = FALSE]))
      b       <- candidateX %*% v                   # row j: V x_j
      d       <- rowSums(b * candidateX)            # x_j' V x_j
      if (criterion != "D") {
        wb      <- b %*% weights
        bwb     <- rowSums(wb * b)                  # x_j' V W V x_j
        current <- sum(weights * v)
      }
      bestGain <- 0
      bestPair <- NULL
      for (i in seq_len(nRuns)) {
        a  <- b[rows[i], ]
        h  <- d[rows[i]]
        cross <- drop(b %*% candidateX[rows[i], ]) # x_j' V x_i
        if (criterion == "D") {
          gain <- (1 + d) * (1 - h) + cross^2 - 1       # relative increase of det(X'X)
        } else {
          h2     <- h - cross^2 / (1 + d)               # x_i' V2 x_i after adding x_j
          aWa    <- sum(a * drop(weights %*% a))
          aWb    <- drop(wb %*% a)
          quad   <- aWa - 2 * cross * aWb / (1 + d) + cross^2 * bwb / (1 + d)^2
          change <- -bwb / (1 + d) + quad / (1 - h2)
          gain   <- -change / current               # relative decrease of trace(W V)
          gain[1 - h2 <= 1e-10] <- -Inf             # removing the run would make the design singular
        }
        gain[rows[i]] <- -Inf
        if (!allowRepeats)
          gain[rows] <- -Inf
        j <- which.max(gain)
        if (gain[j] > bestGain) {
          bestGain <- gain[j]
          bestPair <- c(i, j)
        }
      }
      if (is.null(bestPair) || bestGain < 1e-9)
        break
      rows[bestPair[1L]] <- bestPair[2L]
    }
    value <- criterionValue(rows)
    if (value < bestValue) {
      bestValue <- value
      bestRows  <- rows
    }
  }
  return(bestRows)
}

.doeOptimalDisplayDesign <- function(options, result) {

  design <- result[["design"]]
  if (!options[["codedOutput"]])
    design <- .doeOptimalDecodeContinuous(design, result[["spec"]])

  display <- cbind(run.order = result[["runOrder"]], std.order = result[["standardOrder"]], design)
  display <- .doeResponseSurfaceSetDisplayOrder(options, display)
  rownames(display) <- NULL
  return(display)
}

# Output ----

.doeOptimalSummaryTable <- function(jaspResults, options, result) {

  if (!is.null(jaspResults[["doeOptimalDesignSummaryTable"]]))
    return()

  tb <- createJaspTable(title = gettext("Design Summary"), position = 1L)
  tb$dependOn(options = c(.doeOptimalBaseDependencies(), "displayDesign", "exportDesignFile", "actualExporter"))
  for (citation in .doeOptimalCitations())
    tb$addCitation(citation)
  jaspResults[["doeOptimalDesignSummaryTable"]] <- tb

  tb$addColumnInfo(name = "title",              title = gettext("Variable"),                                 type = "string")
  tb$addColumnInfo(name = "criterion",          title = gettext("Optimality criterion"),                     type = "string")
  tb$addColumnInfo(name = "model",              title = gettext("Model"),                                    type = "string")
  tb$addColumnInfo(name = "contFactors",        title = gettext("Continuous factors"),                       type = "integer")
  tb$addColumnInfo(name = "catFactors",         title = gettext("Discrete factors"),                         type = "integer")
  tb$addColumnInfo(name = "parameters",         title = gettext("Model parameters"),                         type = "integer")
  tb$addColumnInfo(name = "runs",               title = gettext("Runs"),                                     type = "integer")
  tb$addColumnInfo(name = "distinctRuns",       title = gettext("Distinct design points"),                   type = "integer")
  tb$addColumnInfo(name = "candidatesAll",      title = gettext("Candidate points"),                         type = "integer")
  tb$addColumnInfo(name = "candidatesFeasible", title = gettext("Candidate points within the constraints"),   type = "integer")
  tb$addColumnInfo(name = "dEfficiency",        title = gettext("D-efficiency (%)"),                         type = "number")
  tb$addColumnInfo(name = "aEfficiency",        title = gettext("A-efficiency (%)"),                         type = "number")
  tb$addColumnInfo(name = "gEfficiency",        title = gettext("G-efficiency (%)"),                         type = "number")
  tb$addColumnInfo(name = "averageVariance",    title = gettext("Average scaled prediction variance"),       type = "number")
  tb$addColumnInfo(name = "maximumVariance",    title = gettext("Maximum scaled prediction variance"),       type = "number")
  tb$transpose <- TRUE

  if (!is.null(result[["error"]])) {
    tb$setError(result[["error"]])
    return()
  }

  criteria <- result[["criteria"]]
  tb$setData(data.frame(
    title              = gettext("Value"),
    criterion          = gettextf("%1$s-optimal", result[["criterion"]]),
    model              = .doeOptimalModelLabel(options[["modelOrder"]]),
    contFactors        = options[["numberOfContinuous"]],
    catFactors         = options[["numberOfCategorical"]],
    parameters         = result[["nTerms"]],
    runs               = options[["numberOfRuns"]],
    distinctRuns       = result[["nDistinct"]],
    candidatesAll      = result[["nAll"]],
    candidatesFeasible = result[["nFeasible"]],
    dEfficiency        = 100 * criteria[["D"]],
    aEfficiency        = 100 / criteria[["A"]],
    gEfficiency        = 100 * criteria[["G"]],
    averageVariance    = criteria[["I"]],
    maximumVariance    = criteria[["maxD"]]
  ))

  tb$addFootnote(gettextf("Model terms: intercept, %1$s.", paste(result[["termNames"]], collapse = ", ")))
  squaredSkipped <- options[["modelOrder"]] == "quadratic" & result[["spec"]][["continuous"]][["levels"]] < 3
  if (any(squaredSkipped))
    tb$addFootnote(gettextf("No squared term for %1$s: a squared term needs at least 3 candidate levels.", paste(result[["spec"]][["continuous"]][["name"]][squaredSkipped], collapse = ", ")))
  if (result[["nConstraints"]] > 0)
    tb$addFootnote(sprintf(ngettext(result[["nConstraints"]], "%1$s constraint removed %2$s of the %3$s candidate points.", "%1$s constraints removed %2$s of the %3$s candidate points."),
                           result[["nConstraints"]], result[["nAll"]] - result[["nFeasible"]], result[["nAll"]]))
  if (!is.na(result[["maxRepeats"]]))
    tb$addFootnote(gettextf("To keep the search fast, each candidate point can occur at most %1$s times in the design.", result[["maxRepeats"]]))
  tb$addFootnote(gettext("D- and A-efficiency compare the design with a hypothetical orthogonal design, with continuous factors coded from -1 to 1 and orthonormal contrasts for discrete factors. G-efficiency compares the maximum scaled prediction variance with its lower bound, the number of model parameters. The scaled prediction variance (number of runs times the variance of the predicted mean, divided by the error variance) is evaluated at the candidate points. Use these values to compare designs for the same model and candidate set."))
  tb$addFootnote(gettextf("The best of %1$s random starts of Fedorov's exchange algorithm, with seed %2$s.", options[["optimizationRepeats"]], result[["seed"]]))

  if (!options[["displayDesign"]])
    tb$addFootnote(gettext("Click 'Display design' to show the design."))
  if (options[["exportDesignFile"]] != "") {
    if (!options[["actualExporter"]]) {
      tb$addFootnote(gettext("The design is not exported until 'Export design' is checked."))
    } else {
      tb$addFootnote(gettextf("The design is exported as '%1$s'.", basename(options[["exportDesignFile"]])))
    }
  }
}

.doeOptimalDesignTable <- function(jaspResults, options, result, display) {

  if (!is.null(jaspResults[["doeOptimalDesignTable"]]) || !options[["displayDesign"]])
    return()

  tb <- createJaspTable(title = gettextf("%1$s-Optimal Design", result[["criterion"]]), position = 2L)
  tb$dependOn(options = c(.doeOptimalBaseDependencies(), "displayDesign", "codedOutput", "runOrder"))
  jaspResults[["doeOptimalDesignTable"]] <- tb

  spec <- result[["spec"]]
  tb$addColumnInfo(name = "run.order", title = gettext("Run order"),      type = "integer")
  tb$addColumnInfo(name = "std.order", title = gettext("Standard order"), type = "integer")
  for (i in seq_along(spec[["continuousKeys"]]))
    tb$addColumnInfo(name = spec[["continuousKeys"]][i], title = spec[["continuous"]][["name"]][i], type = "number", overtitle = gettext("Continuous factors"))
  for (i in seq_along(spec[["categoricalKeys"]]))
    tb$addColumnInfo(name = spec[["categoricalKeys"]][i], title = spec[["categoricalNames"]][i], type = "string", overtitle = gettext("Discrete factors"))

  tb$addFootnote(gettextf("Run order randomized with seed %1$s.", result[["seed"]]))
  tb$setData(display)
}
