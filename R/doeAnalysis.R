#
# Copyright (C) 2013-2021 University of Amsterdam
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

.formatCoefEquation <- function(x, digits = .numDecimals) {
  vapply(x, function(val) {
    if (val == 0) return("0")
    absVal <- abs(val)
    if (absVal < 1e4) {
      # avoid e-notation for small-to-moderate numbers
      mag <- floor(log10(absVal))
      sigDigits <- max(digits, mag + 1 + digits)
      formatted <- trimws(formatC(val, digits = sigDigits, format = "g", drop0trailing = TRUE))
    } else {
      formatted <- trimws(formatC(val, digits = digits, format = "g", drop0trailing = TRUE))
    }
    sub("^-", "\u2013", formatted)
  }, character(1))
}

# Enforce marginality on a fitted model: a squared term I(x^2) requires its
# main effect x. step() treats I(x^2) as unrelated to x (unlike interactions),
# so stepwise selection may retain a squared term without its linear term.
# Re-add any missing main effects, refit with explicit data (so the refit does not
# depend on the data object being in scope by name, as update() would), and report
# which were forced in.
.enforceSquaredTermMarginality <- function(model, data = stats::model.frame(model)) {
  modelTerms         <- attr(stats::terms(model), "term.labels")
  squaredVars        <- gsub("^I\\((.+)\\^2\\)$", "\\1", grep("^I\\(.+\\^2\\)$", modelTerms, value = TRUE))
  forcedMainEffects  <- setdiff(squaredVars, modelTerms)

  if (length(forcedMainEffects) > 0) {
    keep       <- model$keep
    newFormula <- stats::update(stats::formula(model), paste(". ~ . +", paste(forcedMainEffects, collapse = " + ")))
    model      <- stats::lm(newFormula, data = data)

    if (!is.null(keep))
      model$keep <- keep
  }

  list(model = model, forcedMainEffects = forcedMainEffects)
}

# Reject models whose interpretation can change under centering. Do not silently add terms.
.doeMissingLowerTerms <- function(formula) {
  terms <- attr(stats::terms(formula), "term.labels")
  required <- character(0)
  for (term in terms) {
    components <- strsplit(term, ":", fixed = TRUE)[[1]]
    # Checking immediate parents enforces hierarchy transitively without enumerating every subset.
    if (length(components) > 1)
      required <- c(required, components, utils::combn(components, length(components) - 1, FUN = paste, collapse = ":"))
    squares <- grep("^I\\(.+\\^2\\)$", components, value = TRUE)
    required <- c(required, gsub("^I\\((.+)\\^2\\)$", "\\1", squares))
  }
  # Interaction order in a formula has no scientific meaning.
  canonical <- function(x) vapply(strsplit(x, ":", fixed = TRUE), function(z) paste(sort(z), collapse = ":"), character(1))
  unique(required[!canonical(required) %in% canonical(terms)])
}

#' @export
doeAnalysisInternal <- function(jaspResults, dataset, options, ...) {

  if (options[["designType"]] == "factorialDesign") {
    ready <- sum(length(options[["fixedFactorsFactorial"]]), length(options[["continuousFactorsFactorial"]])) >= 1 &&
      length(options[["dependentFactorial"]]) >= 1 &&
      !is.null(unlist(options[["modelTerms"]]))
    discretePredictors <- options[["fixedFactorsFactorial"]]
    continuousPredictors <- options[["continuousFactorsFactorial"]]
    covariates <- options[["covariates"]]
    blocks <- options[["blocksFactorial"]]
    dependent <- options[["dependentFactorial"]]
    stepwiseMethod <- options[["stepwiseMethodFactorial"]]
  } else if (options[["designType"]] == "responseSurfaceDesign") {
    ready <- length(options[["continuousFactorsResponseSurface"]]) >= 1 && length(options[["dependentResponseSurface"]]) >= 1
    discretePredictors <- options[["fixedFactorsResponseSurface"]]
    continuousPredictors <- options[["continuousFactorsResponseSurface"]]
    covariates <- NULL
    blocks <- options[["blocksResponseSurface"]]
    dependent <- options[["dependentResponseSurface"]]
    stepwiseMethod <- options[["stepwiseMethodResponseSurface"]]
  }

  if (!ready) {
    jaspResults[["defaultPlot"]] <- createJaspPlot(title = gettext("Design of Experiments - Analysis"))
    jaspResults[["defaultPlot"]]$dependOn(.doeAnalysisBaseDependencies())
    return()
  }

  dataset <- .doeAnalysisReadData(dataset, options, continuousPredictors, discretePredictors, blocks, covariates, dependent)


  if (length(blocks) > 0 && !identical(blocks, "")) # data reading function renames the block variable to "block"
    blocks <- "Block"

  .doeAnalysisCheckErrors(dataset, options, continuousPredictors, discretePredictors, blocks, covariates, dependent, ready)

  # Create containers for response variable(s)
  for (dep in dependent) {
    jaspResults[[dep]] <- createJaspContainer(title = dep)
  }

  p <- try(.doeAnalysisMakeState(jaspResults, dataset, options, continuousPredictors, discretePredictors, blocks, covariates, dependent, stepwiseMethod, ready))

  if (isTryError(p)) {
    jaspResults[["errorPlot"]] <- createJaspPlot(title = gettext("Error"))
    stepwisePrefix <- if (stepwiseMethod != "enter") gettext("Stepwise method failed. Please consider a different method or starting model.") else NULL
    jaspResults[["errorPlot"]]$setError(paste(c(stepwisePrefix, .extractErrorMessage(p)), collapse = " "))
    jaspResults[["errorPlot"]]$dependOn(.doeAnalysisBaseDependencies())
    return()
  }

  coded <- options[["codeFactors"]]

  .doeAnalysisSummaryTable(jaspResults, dependent, options, ready, coded)
  .doeAnalysisAnovaTable(jaspResults, dependent, options, ready, coded)
  .doeAnalysisCurvatureTable(jaspResults, dependent, options, ready)
  .doeAnalysisCodingTable(jaspResults, dependent, options)
  .doeAnalysisCoefficientsTable(jaspResults, dependent, options, ready, coded)
  .doeAnalysisEquationTable(jaspResults, dependent, options, ready, coded)
  .doeAnalysisStepwiseTable(jaspResults, dependent, options, ready, coded, stepwiseMethod)
  .doeAnalysisCanonicalTables(jaspResults, dependent, options, ready)
  .doeAnalysisPlotPareto(jaspResults, dependent, options, blocks, covariates, ready)
  .doeAnalysisPlotEffectNormalDistribution(jaspResults, dependent, options, blocks, covariates, ready)
  .doeAnalysisPlotEffectsBar(jaspResults, dependent, options, blocks, covariates, ready)
  .doeAnalysisPlotMainEffects(jaspResults, dependent, dataset, options, continuousPredictors, discretePredictors, ready)
  .doeAnalysisPlotInteractions(jaspResults, dependent, dataset, options, continuousPredictors, discretePredictors, ready)
  .doeAnalysisPlotQQResiduals(jaspResults, dependent, options, ready)
  .doeAnalysisPlotHistResiduals(jaspResults, dependent, options, ready)
  .doeAnalysisPlotFittedVsResiduals(jaspResults, dependent, options, ready)
  .doeAnalysisPlotResidualsVsOrder(jaspResults, dependent, dataset, options, ready)
  .doeAnalysisPlotMatrixResidualPlot(jaspResults, dependent, dataset, options, ready)
  .doeAnalysisPlotContourSurface(jaspResults, dataset, options, dependent, ready)
  responsesWithoutModel <- .doeOptimizerResponsesWithoutModel(jaspResults, options, dependent)
  if (length(responsesWithoutModel) > 0) {
    .doeResponseOptimizerWithoutModelTable(jaspResults, responsesWithoutModel)
  } else {
    .doeResponseOptimizerTables(jaspResults, options, dataset, continuousPredictors, discretePredictors, blocks, covariates, ready)
    .doeResponseOptimizerPredictionTable(jaspResults, options, dataset, continuousPredictors, discretePredictors, blocks, covariates, ready)
    .doeResponseOptimizerConfirmationTable(jaspResults, options, dataset, continuousPredictors, discretePredictors, blocks, covariates, ready)
    .doeResponseOptimizerPlots(jaspResults, options, dataset, continuousPredictors, discretePredictors, blocks, covariates, ready)
    .doeResponseOptimizerHeatmap(jaspResults, options, dataset, continuousPredictors, discretePredictors, blocks, covariates, ready)
  }
  }

.doeAnalysisReadData <- function(dataset, options, continuousPredictors, discretePredictors, blocks, covariates, dependent) {
  if (!is.null(dataset)) {
    return(dataset)
  }
  factorVars <- NULL
  numericVars <- NULL
  if (!identical(dependent, "")) {
    numericVars <- c(numericVars, dependent)
  }
  if (length(continuousPredictors) > 0 && !identical(continuousPredictors, "")) {
    numericVars <- c(numericVars, unlist(continuousPredictors))
  }
  if (length(continuousPredictors) > 0 && !identical(continuousPredictors, "")) {
    numericVars <- c(numericVars, unlist(continuousPredictors))
  }
  if (length(covariates) > 0 && !identical(covariates, "")) {
    numericVars <- c(numericVars, unlist(covariates))
  }
  if (length(discretePredictors) > 0 && !identical(discretePredictors, "")) {
    factorVars <- c(factorVars, unlist(discretePredictors))
  }
  if (length(blocks) > 0 && !identical(blocks, "")) {
    factorVars <- c(factorVars, blocks)
  }
  dataset <- .readDataSetToEnd(columns.as.numeric = numericVars, columns.as.factor = factorVars)
  # Number of levels of each factor including levels without runs, i.e., the levels the form counts when it hides the
  # low/high fields of discrete factors with more than two levels (see .doeMultiLevelDiscretePredictors)
  allLevels <- lapply(dataset[intersect(factorVars, names(dataset))], levels)
  # Runs with a missing predictor, block or covariate are left out for all responses. Runs with a missing response are
  # only left out of the analysis of that response (.doeResponseRuns), so each response is analysed on all its runs.
  # droplevels: levels without runs (filtered or missing) would make lm() drop the sum-to-zero contrasts
  completePredictors <- stats::complete.cases(dataset[setdiff(names(dataset), dependent)])
  dataset <- droplevels(dataset[completePredictors, , drop = FALSE])
  attr(dataset, "originalRunOrder") <- which(completePredictors)
  attr(dataset, "runsMissingPredictors") <- sum(!completePredictors)
  attr(dataset, "allLevelCounts") <- lengths(allLevels)
  levelsWithoutRuns <- Map(function(var, varLevels) setdiff(varLevels, levels(dataset[[var]])), names(allLevels), allLevels)
  attr(dataset, "levelsWithoutRuns") <- Filter(length, levelsWithoutRuns) # reported below the coefficients table

  if (length(blocks) > 0 && !identical(blocks, "")) # name of variable should always be "Block"
    names(dataset)[names(dataset) == blocks] <- "Block"
  return(dataset)
}

# Runs of one response: the rows in `keep` (runs without a missing value of that response). Discrete predictors and blocks
# drop their levels without runs left, like .doeAnalysisReadData; droplevels() also drops the contrasts, so they are set again.
.doeResponseRuns <- function(dataset, keep) {
  dataset <- dataset[keep, , drop = FALSE]
  for (var in names(Filter(is.factor, dataset))) {
    if (nlevels(droplevels(dataset[[var]])) < nlevels(dataset[[var]])) {
      dataset[[var]] <- droplevels(dataset[[var]])
      if (nlevels(dataset[[var]]) > 1)
        contrasts(dataset[[var]]) <- "contr.sum"
    }
  }
  return(dataset)
}

# Error message when the runs of one response leave a discrete predictor or block with fewer than 2 levels (lm() cannot
# fit its contrasts then, and the full-data check in .doeAnalysisCheckErrors does not see it), NULL otherwise
.doeResponseRunsError <- function(dataset, discretePredictors, blocks, dep) {
  factors <- unlist(discretePredictors)
  if (length(blocks) > 0 && !identical(blocks, ""))
    factors <- c(factors, blocks)
  factors <- factors[factors != ""]
  tooFewLevels <- factors[vapply(factors, function(var) nlevels(dataset[[var]]) < 2, logical(1))]
  if (length(tooFewLevels) == 0)
    return(NULL)
  sprintf(ngettext(length(tooFewLevels),
                   "%1$s cannot be analysed: after leaving out its runs with a missing value, the factor %2$s has fewer than 2 levels left.",
                   "%1$s cannot be analysed: after leaving out its runs with a missing value, the factors %2$s have fewer than 2 levels left."),
          dep, paste(tooFewLevels, collapse = ", "))
}

# Footnotes with the number of runs left out of the analysis of a response
.doeAddRunsLeftOutFootnotes <- function(table, runsLeftOut, dep) {
  nPredictors <- runsLeftOut[["predictors"]]
  nResponse   <- runsLeftOut[["response"]]
  if (length(nPredictors) == 1 && nPredictors > 0)
    table$addFootnote(sprintf(ngettext(nPredictors,
                                       "%1$d run with a missing value of a predictor, block or covariate was left out of the analysis of all responses.",
                                       "%1$d runs with a missing value of a predictor, block or covariate were left out of the analysis of all responses."),
                              nPredictors))
  if (length(nResponse) == 1 && nResponse > 0)
    table$addFootnote(sprintf(ngettext(nResponse,
                                       "%1$d run with a missing value of %2$s was left out of the analysis of this response.",
                                       "%1$d runs with a missing value of %2$s were left out of the analysis of this response."),
                              nResponse, dep))
}

.doeAnalysisBaseDependencies <- function() {
  deps <- c(
    "dependentResponseSurface", "fixedFactorsResponseSurface", "blocksResponseSurface", "runOrder",
    "highestOrder", "order", "continuousFactorsFactorial", "modelTerms", "blocksFactorial",
    "designType", "continuousFactorsResponseSurface", "codeFactors", "rsmPredefinedModel", "fixedFactorsFactorial",
    "rsmPredefinedTerms", "dependentFactorial", "covariates", "codeFactorsMethod", "codeFactorsManualTable",
    "squaredTerms", "sumOfSquaresType", "squaredTermsCoded", "stepwiseMethodResponseSurface", "stepwiseMethodFactorial",
    "stepwiseAlphaToRemove")
  return(deps)
}

.scaleDOEvariable <- function(x){2*(x-min(x))/(max(x)-min(x))-1}

# Discrete factors with more than 2 levels, counting levels without runs (e.g., all runs missing) as the form does: the form
# shows no low/high fields for them, so they must not be coded with the (hidden) manual low/high levels. A factor with
# only 2 levels with runs then enters as a factor with sum-to-zero contrasts, which is the same as -1/1 coding.
.doeMultiLevelDiscretePredictors <- function(dataset, discretePredictors) {
  discreteVars <- unlist(discretePredictors)
  discreteVars <- discreteVars[discreteVars != ""]
  discreteVars[attr(dataset, "allLevelCounts")[discreteVars] > 2]
}

.doeAnalysisMakeState <- function(jaspResults, dataset, options, continuousPredictors, discretePredictors, blocks, covariates, dependent, stepwiseMethod, ready) {
  if (!ready || jaspResults$getError()) {
    return()
  }

  allRuns <- dataset
  for (dep in dependent) {
    currentDependent <- dep
    dataset <- allRuns

    result <- list()
    result[["regression"]] <- list()
    result[["anova"]] <- list()
    resultCoded <- list()
    resultCoded[["regression"]] <- list()
    resultCoded[["anova"]] <- list()
    result[["regression"]][["levelsWithoutRuns"]] <- resultCoded[["regression"]][["levelsWithoutRuns"]] <- attr(dataset, "levelsWithoutRuns")

    # set the contrasts for all categorical variables, add option to choose later
    for (fac in unlist(discretePredictors)) {
      contrasts(dataset[[fac]]) <- "contr.sum"
    }
    if (length(blocks) > 0 && !identical(blocks, ""))
      contrasts(dataset[[blocks]]) <- "contr.sum"

    # Transform to coded, -1 to 1 coding.
    allVars <- c(unlist(continuousPredictors), unlist(discretePredictors))
    allVars <- allVars[allVars != ""]
    # Discrete factors with more than 2 levels cannot be put on a -1 to 1 scale without forcing a linear trend over
    # their levels (and dropping df), so they are left as factors (sum-to-zero contrasts), as in the uncoded model.
    multiLevelVars <- .doeMultiLevelDiscretePredictors(dataset, discretePredictors)
    datasetCoded <- dataset
    if (options[["codeFactorsMethod"]] == "manual")
      manualCodingTable <- do.call(rbind.data.frame, options[["codeFactorsManualTable"]])
    coding <- list()
    for (i in seq_along(allVars)) {
      var <- allVars[i]
      if (var %in% multiLevelVars)
        next
      varData <- datasetCoded[[var]]
      levels <- sort(unique(varData)) # get levels before transforming to char to preserve possible order
      varData <- as.character(varData) # transform to char, otherwise you cannot add coded values to this variable as "factor level does not exist"
      if (options[["codeFactorsMethod"]] == "automatic") {
        if (var %in% unlist(discretePredictors)) {
          nLevels <- length(levels)
          steps <- 2/(nLevels - 1) # divide space between -1 and 1 into equal spaces
          codes <- seq(-1, 1, steps)
        } else if (var %in% unlist(continuousPredictors)) {
          codes <- .scaleDOEvariable(levels)
        }
      } else if (options[["codeFactorsMethod"]] == "manual") {
        indexCurrentVar <- which(manualCodingTable[["predictors"]] == var)
        lowLevel <- manualCodingTable[indexCurrentVar,][["lowValue"]]
        highLevel <- manualCodingTable[indexCurrentVar,][["highValue"]]
        if (lowLevel == highLevel) {
          stop(gettextf("The specified low/high levels for %1$s are not distinct.", var), call. = FALSE)
        }
        if (!lowLevel %in% levels || !highLevel %in% levels) {
          invalidLevels <- c(lowLevel, highLevel)[!c(lowLevel, highLevel) %in% levels]
          stop(gettextf("The specified low/high level(s) %1$s for %2$s do not match the levels in the dataset.",
                        paste(invalidLevels, collapse = ", "), var), call. = FALSE)
        }
        lowPos <- which(levels == lowLevel)
        highPos <- which(levels == highLevel)
        if (var %in% unlist(discretePredictors)) {
          levels <- c(lowLevel, levels[-c(lowPos, highPos)], highLevel)
          nLevels <- length(levels)
          steps <- 2/(nLevels - 1) # divide space between -1 and 1 into equal spaces
          codes <- seq(-1, 1, steps)
        } else if (var %in% unlist(continuousPredictors)) {
          codes <- .scaleDOEvariable(levels[lowPos:highPos])
          lowLevel <- as.numeric(lowLevel)
          highLevel <- as.numeric(highLevel)
          outerCodes <- 2 * (levels[-c(lowPos:highPos)]-lowLevel)/(highLevel-lowLevel)-1 # if any values are above the specified high value or below the specified low value
          codes <- sort(c(codes, outerCodes))
        }
      }
      coding[[var]] <- data.frame(factor = var, low = as.character(levels[which.min(abs(codes + 1))]),
                                  high = as.character(levels[which.min(abs(codes - 1))]))
      for (j in seq_along(varData)) {
        codeIndex <- which(varData[j] == levels)
        varData[j] <- codes[codeIndex]
      }
      datasetCoded[[var]] <- as.numeric(varData)
    }

    result[["regression"]][["coding"]] <- resultCoded[["regression"]][["coding"]] <- do.call(rbind, coding)

    # Fit this response on its own runs (after coding, so that the coding comes from the full design)
    responseRuns  <- !is.na(dataset[[dep]])
    dataset       <- .doeResponseRuns(dataset, responseRuns)
    datasetCoded  <- .doeResponseRuns(datasetCoded, responseRuns)
    responseError <- .doeResponseRunsError(dataset, discretePredictors, blocks, dep)
    if (!is.null(responseError)) { # only this response fails, the other responses are still analysed
      jaspResults[[currentDependent]]$setError(responseError)
      next
    }
    result[["regression"]][["runsLeftOut"]] <- resultCoded[["regression"]][["runsLeftOut"]] <-
      c(predictors = attr(allRuns, "runsMissingPredictors"), response = sum(!responseRuns))
    for (var in names(Filter(is.factor, allRuns))) {
      lostLevels <- setdiff(levels(allRuns[[var]]), levels(dataset[[var]]))
      if (length(lostLevels) > 0)
        result[["regression"]][["levelsWithoutRuns"]][[var]] <- resultCoded[["regression"]][["levelsWithoutRuns"]][[var]] <-
          c(result[["regression"]][["levelsWithoutRuns"]][[var]], lostLevels)
    }

    if ((options[["designType"]] == "factorialDesign" && !options[["highestOrder"]]) ||
        (options[["designType"]] == "factorialDesign" && options[["highestOrder"]] && options[["order"]] == 1) ||
        (options[["designType"]] == "responseSurfaceDesign" && !options[["rsmPredefinedModel"]])) {
      reorderModelTerms <- .reorderModelTerms(options)
      modelTerms <- reorderModelTerms$modelTerms
      modelDef <- .modelFormula(modelTerms, options, currentDependent)
      formulaString <- modelDef$model.def
      if (options[["designType"]] == "responseSurfaceDesign" && length(unlist(options[["squaredTerms"]])) > 0) {
        squaredTerms <- options[["squaredTerms"]]
        squaredTermsString <- paste0(" + I(", squaredTerms, "^2)", collapse = "")
        formulaString <- paste0(formulaString, squaredTermsString)
      }
    } else if (options[["highestOrder"]] && options[["designType"]] == "factorialDesign") {
      independentVariables <- c(unlist(continuousPredictors), unlist(discretePredictors))
      independentVariables <- independentVariables[independentVariables != ""]
      formulaString <- .createHighestOrderInteractionFormula(currentDependent, independentVariables, interactionOrder = options[["order"]])
    } else if (options[["rsmPredefinedModel"]] && options[["designType"]] == "responseSurfaceDesign") {
      modelTerms <- options[["rsmPredefinedTerms"]]
      if (length(continuousPredictors) == 1 && modelTerms == "linearAndInteractions") {
        modelTerms <- "linear"
      } else if (length(continuousPredictors) == 1 && modelTerms == "fullQuadratic") {
        modelTerms <- "linearAndSquared"
      }
      numPred <- unlist(continuousPredictors)
      numPredStringMainEffects <- paste0(numPred, collapse = " + ")
      numPredStringSquaredEffects <- paste0(" + I(", numPred, "^2)", collapse = "")
      catPred <- unlist(discretePredictors)
      catPred <- catPred[catPred != ""]
      if (!is.null(catPred) && length(catPred) > 0) {
        catPredString <- paste0(" + ", catPred, collapse = "")
      } else {
        catPredString <- ""
      }
      if (!identical(catPredString, "")) {
        secondOrderInteractionEffects <- paste0("(", numPredStringMainEffects, " + ", catPredString, ")^2")
      } else {
        secondOrderInteractionEffects <- paste0("(", numPredStringMainEffects, ")^2")
      }
      formulaString <- switch(modelTerms,
                              "linear" = paste0(currentDependent, " ~ ", numPredStringMainEffects, catPredString),
                              "linearAndInteractions" = paste0(currentDependent, " ~ ", secondOrderInteractionEffects, catPredString),
                              "linearAndSquared" = paste0(currentDependent, " ~ ", numPredStringMainEffects, numPredStringSquaredEffects, catPredString),
                              "fullQuadratic" = paste0(currentDependent, " ~ ", secondOrderInteractionEffects, numPredStringSquaredEffects, catPredString)
      )
    }
    if (length(blocks) > 0 && !identical(blocks, ""))
      formulaString <- paste0(formulaString, " + ", blocks)
    if (length(covariates) > 0 && !identical(covariates, "")) {
      covariateString <- paste0(" + ", unlist(covariates), collapse = "")
      formulaString <- paste0(formulaString, covariateString)
    }

    formula <- as.formula(formulaString)
    missingTerms <- .doeMissingLowerTerms(formula)
    if (length(missingTerms) > 0) {
      jaspResults[[currentDependent]]$setError(gettextf("Model omits lower-order terms: %s. Add these terms to continue.", paste(missingTerms, collapse = ", ")))
      next
    }

    if (stepwiseMethod == "backwardPValue") {
      selection <- .doeBackwardPValueSelection(formula, datasetCoded, options[["stepwiseAlphaToRemove"]], fixedTerms = blocks)
      formula   <- selection[["formula"]]
      result[["stepwiseResult"]] <- selection[["stepwiseResult"]]
    } else if (stepwiseMethod != "enter") {

      stepwiseData <- datasetCoded # selection is part of the analysis, not a display choice
      fullModel <- lm(formula, data = stepwiseData)

      if (stepwiseMethod != "backward") {
        initialFormula <- as.formula(paste(dep, "~ 1"))
      } else {
        initialFormula <- formula
      }

      stepwiseModel <- step(lm(initialFormula, data = stepwiseData),
                            direction = stepwiseMethod,
                            trace = 0,
                            scope = formula,
                            keep = function(model, aic)
                              list(model = model,
                                   aic = aic,
                                   coefficients = coef(model)))

      # Enforce marginality before deriving the final model: step() may retain a
      # squared term I(x^2) without its main effect x (see .enforceSquaredTermMarginality).
      marginality       <- .enforceSquaredTermMarginality(stepwiseModel, stepwiseData)
      stepwiseModel     <- marginality[["model"]]
      forcedMainEffects <- marginality[["forcedMainEffects"]]

      excludedVars <- setdiff(names(fullModel$coefficients), names(stepwiseModel$coefficients))
      formula <- as.formula(stepwiseModel)

      # Make data frame from stepwise results, with step number, AIC of that model, and formula
      stepwiseResult <- data.frame(
        stepNr = 1:ncol(stepwiseModel$keep),
        AIC = unlist(stepwiseModel$keep[2, ]),
        formula = sapply(stepwiseModel$keep[3, ], function(x)
          # apply some gsub magic to turn I(A^2) into A^2
          paste(gsub("I\\((.*)\\^2\\)", "\\1^2", names(x)[-1]), collapse  = " + "))
      )

      if (length(forcedMainEffects) > 0)
        stepwiseResult <- rbind(stepwiseResult, data.frame(
          stepNr = nrow(stepwiseResult) + 1, AIC = stats::extractAIC(stepwiseModel)[2],
          formula = paste(vapply(attr(stats::terms(stepwiseModel), "term.labels"), .gsubIdentityFunction, character(1)), collapse = " + ")))

      result[["stepwiseResult"]] <- list(excludedVars = gsub("I\\((.*)\\^2\\)", "\\1^2", excludedVars),
                                         stepwiseResult = stepwiseResult,
                                         forcedMainEffects = forcedMainEffects)
    }

    regressionFit <- lm(formula, data = dataset)

    # A term is removed only when all its columns are aliased. A term with only some aliased columns (e.g., a discrete
    # factor with a level that only occurs in the runs of a level of another factor) keeps its estimable columns:
    # lm() gives the aliased columns NA coefficients and fits the model without them.
    removedTerms <- .doeAliasedTerms(regressionFit)[["full"]]
    # the partners are named in coded units: in real units an aliased column is also a combination of the intercept and lower-order terms
    removedTermsAliasedWith <- if (length(removedTerms) > 0) .doeAliasedWith(stats::lm(formula, data = datasetCoded), removedTerms) else character(0)
    if (length(removedTerms) > 0) {
      formula       <- as.formula(paste(paste(deparse(formula), collapse = ""), paste(removedTerms, collapse = " - "), sep = " - "))
      regressionFit <- lm(formula, data = dataset)
    }
    if (stepwiseMethod == "backwardPValue") { # removed before the selection, see .doeBackwardPValueSelection
      removedTermsAliasedWith <- c(selection[["aliasedWith"]], removedTermsAliasedWith)
      removedTerms            <- c(selection[["aliasedTerms"]], removedTerms)
    }

    missingTerms <- .doeMissingLowerTerms(formula)
    if (length(missingTerms) > 0) {
      jaspResults[[currentDependent]]$setError(gettextf("Removing aliased terms leaves missing lower-order terms: %s. Remove the higher-order terms that require them or revise the design.", paste(.doeFormatTermLabels(missingTerms), collapse = ", ")))
      next
    }
    regressionFitCoded     <- stats::lm(formula, data = datasetCoded)
    if (!.doeSameColumnSpace(stats::model.matrix(regressionFit), stats::model.matrix(regressionFitCoded))) {
      jaspResults[[currentDependent]]$setError(gettext("This model is not supported in both display units. Check lower-order terms, aliasing and predictor scales."))
      next
    }
    regressionSummary      <- summary(regressionFit)
    regressionSummaryCoded <- summary(regressionFitCoded)
    regressionFit[["nullSpace"]]      <- list(value = .doeNullSpace(regressionFit)) # see .doeFitNullSpace
    regressionFitCoded[["nullSpace"]] <- list(value = .doeNullSpace(regressionFitCoded))
    # rsm::contour.lm and persp.lm get the data from rsm::model.data(), which uses fit$data before it re-runs the call
    # in the frame of this function, where `dataset` is by then the runs of the last response
    regressionFit[["data"]]           <- dataset # the plots use the uncoded fit

    # coding can alias other columns than in uncoded units, so each fit gets its own notes
    result[["regression"]][["aliasNotes"]]      <- .doeAliasNotes(regressionFit, removedTerms, dataset, multiLevelVars, removedTermsAliasedWith)
    resultCoded[["regression"]][["aliasNotes"]] <- .doeAliasNotes(regressionFitCoded, removedTerms, dataset, multiLevelVars, removedTermsAliasedWith)

    names(regressionFit$coefficients) <-  unname(sapply(c(names(regressionFit$coefficients)), .gsubIdentityFunction)) # remove potential identity function around squared terms
    rownames(regressionSummary$coefficients) <- unname(sapply(c(rownames(regressionSummary$coefficients)), .gsubIdentityFunction))
    names(regressionFitCoded$coefficients) <-  unname(sapply(c(names(regressionFitCoded$coefficients)), .gsubIdentityFunction))
    rownames(regressionSummaryCoded$coefficients) <- unname(sapply(c(rownames(regressionSummaryCoded$coefficients)), .gsubIdentityFunction))

    result[["regression"]][["formula"]] <- formula
    result[["regression"]][["object"]] <- regressionFit
    result[["regression"]][["objectSummary"]] <- regressionSummary
    result[["regression"]][["saturated"]] <- regressionSummary$df[2] == 0

    resultCoded[["regression"]][["formula"]] <- formula
    resultCoded[["regression"]][["object"]] <- regressionFitCoded
    resultCoded[["regression"]][["objectSummary"]] <- regressionSummaryCoded
    resultCoded[["regression"]][["saturated"]] <- regressionSummaryCoded$df[2] == 0

    result[["regression"]][c("s", "rsq", "adjrsq", "predrsq")]      <- .doeModelSummaryValues(regressionFit, regressionSummary)
    resultCoded[["regression"]][c("s", "rsq", "adjrsq", "predrsq")] <- .doeModelSummaryValues(regressionFitCoded, regressionSummaryCoded)
    if (options[["designType"]] == "factorialDesign") # cheap, so computed whether or not the table is shown
      result[["curvature"]] <- resultCoded[["curvature"]] <- .doeCurvatureTest(formula, datasetCoded, unlist(continuousPredictors), dep)

    # The accepted fits represent the same model. Test terms in coded units, independently of display units.
    anovaFitData    <- regressionFitCoded
    anovaFitDataset <- datasetCoded
    result[["anova"]][["codingNote"]] <- resultCoded[["anova"]][["codingNote"]] <-
      gettext("ANOVA tests use coded units.")
    designVars <- unlist(c(continuousPredictors, discretePredictors, blocks, covariates))
    designVars <- designVars[designVars != ""]
    omittedVars <- setdiff(designVars, all.vars(stats::delete.response(stats::terms(anovaFitData))))
    result[["anova"]][["omittedVars"]] <- resultCoded[["anova"]][["omittedVars"]] <- omittedVars
    result[["anova"]][["factorialContinuous"]] <- resultCoded[["anova"]][["factorialContinuous"]] <-
      options[["designType"]] == "factorialDesign" &&
      any(vapply(dataset[unlist(continuousPredictors)], function(x) length(unique(x)) > 2, logical(1)))
    anovaSaturated  <- anovaFitData[["df.residual"]] == 0
    ssType          <- if (anovaSaturated) "type1" else options[["sumOfSquaresType"]] # aov gives sequential SS
    anovaFit        <- NULL

    # no type III SS with aliased columns: the test of a term then depends on how its remaining columns are parameterized,
    # so type II sums of squares are shown instead, with a footnote (ssType, not the option: a saturated model shows
    # sequential SS whatever type is selected)
    ssTypeFallback <- ssType == "type3" && anyNA(stats::coef(anovaFitData))
    if (ssTypeFallback)
      ssType <- "type2"

    if (!anovaSaturated) {
      if (ssType == "type1") {
        anovaFit <- anova(anovaFitData)
      } else if (ssType == "type2") {
        anovaFit <- car::Anova(anovaFitData, type = 2)
      } else if (ssType == "type3") {
        anovaFit <- car::Anova(anovaFitData, type = 3)
        anovaFit <- anovaFit[-1,] # remove the intercept that is added when using type 3 SS
      }
      anovaFit[["Mean Sq"]] <- anovaFit[["Sum Sq"]] / anovaFit[["Df"]]
      anovaFit <- anovaFit[c("Df", "Sum Sq", "Mean Sq", "F value", "Pr(>F)")] # rearrange, so it has the same order as the aov function
      anovaFit <- .addModelHeaderTerms(anovaFit, anovaFitData, ssType, unlist(covariates), anovaFitDataset)
    } else {
      anovaFit <- summary(aov(anovaFitData))[[1]]
      errorRow <- data.frame(Df = 0, SS = 0, MS = 0) # add an error row to keep the format consistent
      colnames(errorRow) <- colnames(anovaFit)
      rownames(errorRow) <- "Error"
      anovaFit <- rbind(anovaFit, errorRow)
      anovaFit$`F value` <- NA # add these empty columns to the saturated design so the anova fit object always has the same format
      anovaFit$`Pr(>F)` <- NA
      anovaFit <- .addModelHeaderTerms(anovaFit, anovaFitData, ssType, unlist(covariates), anovaFitDataset)
    }

    if (!is.null(anovaFit)) {
      result[["anova"]][["ssType"]]    <- resultCoded[["anova"]][["ssType"]]    <- ssType
      result[["anova"]][["ssTypeFallback"]] <- resultCoded[["anova"]][["ssTypeFallback"]] <- ssTypeFallback
      result[["anova"]][["saturated"]] <- resultCoded[["anova"]][["saturated"]] <- anovaSaturated
      result[["anova"]][["object"]] <- anovaFit
      result[["anova"]][["terms"]] <- gsubInteractionSymbol(rownames(anovaFit))
      result[["anova"]][["df"]] <- anovaFit$Df
      result[["anova"]][["adjss"]] <- anovaFit$`Sum Sq`
      result[["anova"]][["adjms"]] <- anovaFit$`Mean Sq`
      result[["anova"]][["F"]] <- anovaFit$`F value`
      result[["anova"]][["p"]] <- anovaFit$`Pr(>F)`

      resultCoded[["anova"]][["object"]] <- anovaFit
      resultCoded[["anova"]][["terms"]] <- gsubInteractionSymbol(rownames(anovaFit))
      resultCoded[["anova"]][["df"]] <- anovaFit$Df
      resultCoded[["anova"]][["adjss"]] <- anovaFit$`Sum Sq`
      resultCoded[["anova"]][["adjms"]] <-  anovaFit$`Mean Sq`
      resultCoded[["anova"]][["F"]] <- anovaFit$`F value`
      resultCoded[["anova"]][["p"]] <- anovaFit$`Pr(>F)`
    }

    ###############################
    ### Regression coefficients ###
    ###############################

    result[["regression"]][["coefficients"]] <- list()
    resultCoded[["regression"]][["coefficients"]] <- list()
    coefs <- as.data.frame(regressionSummary[["coefficients"]])
    coefsCoded <- as.data.frame(regressionSummaryCoded[["coefficients"]])
    valid_coefs <- which(!is.na(coefs[["Estimate"]]))
    valid_coefsCoded <- which(!is.na(coefsCoded[["Estimate"]]))
    termNames <- gsubInteractionSymbol(rownames(coefs)[valid_coefs])
    termNamesCoded <- gsubInteractionSymbol(rownames(coefsCoded)[valid_coefsCoded])

    #remove possible appended factor levels
    if ((options[["designType"]] == "responseSurfaceDesign" && options[["rsmPredefinedModel"]]) ||
        (options[["highestOrder"]] && options[["designType"]] == "factorialDesign")) {
      allPredictors <- c(unlist(continuousPredictors), unlist(discretePredictors))
    } else {
      allPredictors <- unique(unlist(options[["modelTerms"]]))
    }
    predictorsForLevelRemoval <- allPredictors
    if (length(blocks) > 0 && !identical(blocks, ""))
      predictorsForLevelRemoval <- c(predictorsForLevelRemoval, blocks)

    # Sort predictors by length in descending order to prevent matching of substrings
    predictorsForLevelRemoval <- predictorsForLevelRemoval[order(nchar(predictorsForLevelRemoval), decreasing = TRUE)]

    termNamesRemoved <- termNames
    # this regex removes the appended factor levels
    regexExpression <- paste0("(", paste(predictorsForLevelRemoval, collapse = "|"), ")((\\^2)?)([^✻]+)(✻?)")
    for (term_i in seq_along(termNamesRemoved)) {
      replacements <- if (grepl("^2", termNamesRemoved[term_i], fixed = TRUE)) "\\1\\4" else "\\1\\5"
      termNamesRemoved[term_i] <- gsub(regexExpression, replacements, termNamesRemoved[term_i], perl=TRUE)
      termNamesRemoved[term_i] <- gsub("\\s", "", termNamesRemoved[term_i])
    }

    termNamesRemovedCoded <- termNamesCoded
    # same regex as above, removes the appended factor levels
    for (term_i in seq_along(termNamesRemovedCoded)) {
      replacements <- if (grepl("^2", termNamesRemovedCoded[term_i], fixed = TRUE)) "\\1\\4" else "\\1\\5"
      termNamesRemovedCoded[term_i] <- gsub(regexExpression, replacements, termNamesRemovedCoded[term_i], perl=TRUE)
      termNamesRemovedCoded[term_i] <- gsub("\\s", "", termNamesRemovedCoded[term_i])
    }

    factorTerms <- .doeFactorTermMap(unlist(discretePredictors), dataset)
    discretePredictorsIndices <- which(termNames %in% names(factorTerms))
    discreteLevels <- .doeCoefficientLevels(termNames[discretePredictorsIndices],
                                             unname(factorTerms[termNames[discretePredictorsIndices]]), dataset)
    multiLevelIndicesCoded <- which(termNamesCoded %in% names(factorTerms)[factorTerms %in% multiLevelVars])
    multiLevelsCoded <- .doeCoefficientLevels(termNamesCoded[multiLevelIndicesCoded],
                                             unname(factorTerms[termNamesCoded[multiLevelIndicesCoded]]), dataset)

    # Only terms of discrete factors with more than 2 levels have appended factor levels in the coded model, so just remove whitespace
    termNames <- gsub("\\s", "", termNames)
    termNamesCoded <- gsub("\\s", "", termNamesCoded)

    result[["regression"]][["coefficients"]][["terms"]] <- termNames
    resultCoded[["regression"]][["coefficients"]][["terms"]] <- termNamesCoded

    # calculate effects, but not for blocks, covariates or intercept
    # Effects do not depend on the coding, so for the uncoded table they are taken from a fit with the continuous predictors
    # on the -1/+1 scale. Discrete predictors are left as they are, so terms and signs match the uncoded coefficients.
    continuousVars <- unlist(continuousPredictors)
    continuousVars <- continuousVars[continuousVars != ""]
    datasetEffects <- dataset
    datasetEffects[continuousVars] <- datasetCoded[continuousVars]
    effectsFit <- lm(formula, data = datasetEffects)

    # Discrete factors with more than 2 levels have no effect, also when only 2 of their levels have runs: their sum-to-zero
    # contrast does not follow the low/high order, so a 2 * coefficient "effect" would have an arbitrary sign
    excludeFromEffects <- unlist(c(blocks, covariates, multiLevelVars))
    excludeFromEffects <- excludeFromEffects[excludeFromEffects != ""]
    coefEffects      <- .doeCoefficientEffects(effectsFit, excludeFromEffects)
    coefEffectsCoded <- .doeCoefficientEffects(regressionFitCoded, excludeFromEffects)
    if (length(coefEffects) != length(regressionFit$coefficients)) # should not happen, but never show effects of mismatched terms
      coefEffects <- rep(NA_real_, length(regressionFit$coefficients))
    # The uncoded effects come from the fit with coded continuous predictors, so they are only shown when that fit is
    # the same model as the uncoded coefficients (coding changes the model when, e.g., an interaction enters without
    # its main effects), and only where they are unique (aliased contrasts)
    effectsSameModel <- .doeSameColumnSpace(stats::model.matrix(regressionFit), stats::model.matrix(effectsFit))
    coefEffects[!effectsSameModel | !.doeEstimableCoefficients(effectsFit)] <- NA
    result[["regression"]][["coefficients"]][["effectsOtherModel"]] <- !effectsSameModel

    # The tables have one row per coefficient that lm() estimated (aliased columns have NA coefficients). With aliased
    # columns, some of these coefficients still depend on which columns lm() left out (e.g., on the order of the factor
    # levels): their values are not unique and are not shown.
    isFitted         <- !is.na(coef(regressionFit))
    isFittedCoded    <- !is.na(coef(regressionFitCoded))
    uniqueCoefs      <- .doeEstimableCoefficients(regressionFit)[isFitted]
    uniqueCoefsCoded <- .doeEstimableCoefficients(regressionFitCoded)[isFittedCoded]
    blankNonUnique   <- function(x, keep) replace(x, !keep, NA)

    result[["regression"]][["coefficients"]][["unique"]] <- uniqueCoefs
    result[["regression"]][["coefficients"]][["effects"]] <- blankNonUnique(coefEffects[isFitted], uniqueCoefs)
    result[["regression"]][["coefficients"]][["effectsSe"]] <- blankNonUnique(.doeEffectStandardErrors(effectsFit, coefEffects)[isFitted], uniqueCoefs)
    result[["regression"]][["coefficients"]][["effectsDf"]] <- effectsFit[["df.residual"]] # differs from regressionFit when coding changes the rank
    result[["regression"]][["coefficients"]][["est"]] <- blankNonUnique(coef(regressionFit)[isFitted], uniqueCoefs)
    result[["regression"]][["coefficients"]][["effects"]][1] <- NA
    result[["regression"]][["coefficients"]][["vif"]] <- blankNonUnique(.getVIF(regressionFit)[isFitted], uniqueCoefs)

    resultCoded[["regression"]][["coefficients"]][["unique"]] <- uniqueCoefsCoded
    resultCoded[["regression"]][["coefficients"]][["effects"]] <- blankNonUnique(coefEffectsCoded[isFittedCoded], uniqueCoefsCoded)
    resultCoded[["regression"]][["coefficients"]][["effectsSe"]] <- blankNonUnique(.doeEffectStandardErrors(regressionFitCoded, coefEffectsCoded)[isFittedCoded], uniqueCoefsCoded)
    resultCoded[["regression"]][["coefficients"]][["effectsDf"]] <- regressionFitCoded[["df.residual"]]
    resultCoded[["regression"]][["coefficients"]][["est"]] <- blankNonUnique(coef(regressionFitCoded)[isFittedCoded], uniqueCoefsCoded)
    resultCoded[["regression"]][["coefficients"]][["effects"]][1] <- NA
    resultCoded[["regression"]][["coefficients"]][["vif"]] <- blankNonUnique(.getVIF(regressionFitCoded)[isFittedCoded], uniqueCoefsCoded)

    termNamesAliased <- termNames
    termNamesAliasedCoded <- termNamesCoded
    # one alias per design factor, whatever the model terms (see .doeFactorAliases)
    originalBlocks <- if (options[["designType"]] == "factorialDesign") options[["blocksFactorial"]] else options[["blocksResponseSurface"]]
    factorAliases  <- .doeFactorAliases(c(unlist(discretePredictors), unlist(continuousPredictors)),
                                        otherColumns = c(unlist(originalBlocks), unlist(covariates), unlist(dependent)))
    termNamesAliased      <- vapply(termNamesAliased, .doeAliasTermName, character(1), aliases = factorAliases,
                                    discreteFactors = unlist(discretePredictors), USE.NAMES = FALSE)
    termNamesAliasedCoded <- vapply(termNamesAliasedCoded, .doeAliasTermName, character(1), aliases = factorAliases,
                                    discreteFactors = unlist(discretePredictors), USE.NAMES = FALSE)
    result[["regression"]][["factorAliases"]] <- resultCoded[["regression"]][["factorAliases"]] <- factorAliases
    if (length(blocks) > 0 && !identical(blocks, "")) {
      blockNameIndices <- which(termNamesRemoved == blocks) # get the indices of the block variables
      blockNameIndicesCoded <- which(termNamesRemovedCoded == blocks) # get the indices of the block variables in the coded terms
      blockNamesAliased <- paste0("BLK", 1:length(blockNameIndices))
      termNamesAliased[blockNameIndices] <- blockNamesAliased
      termNamesAliasedCoded[blockNameIndicesCoded] <- blockNamesAliased
    }

    if (length(covariates) > 0 && !identical(covariates, "")) {
      covariateAliases <- paste0("COV", seq(1, length(covariates)))
      termNamesAliased[termNamesAliased %in% unlist(covariates)] <- covariateAliases
      termNamesAliasedCoded[termNamesAliasedCoded %in% unlist(covariates)] <- covariateAliases
    }

    # append number if duplicated
    for(term_j in seq_along(termNamesAliased)){
      n_occurences <- sum(termNamesAliased == termNamesAliased[term_j])
      if (n_occurences > 1) {
        term_indices <- which(termNamesAliased == termNamesAliased[term_j])
        termNamesAliased[term_indices] <- paste0(termNamesAliased[term_j], seq_len(n_occurences))
      }
    }
    termNamesAliased[1] <- ""  # no alias for intercept
    result[["regression"]][["coefficients"]][["termsAliased"]] <- termNamesAliased
    resultCoded[["regression"]][["coefficients"]][["termsAliased"]] <- termNamesAliasedCoded


    result[["regression"]][["factorLevels"]] <- list()
    result[["regression"]][["factorLevels"]][["factorNamesAliased"]] <- termNamesAliased[discretePredictorsIndices]
    result[["regression"]][["factorLevels"]][["factorNames"]] <- termNames[discretePredictorsIndices]
    result[["regression"]][["factorLevels"]][["levels"]] <- discreteLevels

    # In the coded model, only discrete factors with more than 2 levels have level-specific terms
    resultCoded[["regression"]][["factorLevels"]] <- list()
    resultCoded[["regression"]][["factorLevels"]][["factorNamesAliased"]] <- termNamesAliasedCoded[multiLevelIndicesCoded]
    resultCoded[["regression"]][["factorLevels"]][["factorNames"]] <- termNamesCoded[multiLevelIndicesCoded]
    resultCoded[["regression"]][["factorLevels"]][["levels"]] <- multiLevelsCoded


    coefficientTests <- function(coefTable, rows, saturated, keep) {
      tests <- if (saturated) {
        list(se = rep(NA, length(rows)), t = rep(NA, length(rows)), p = rep(NA, length(rows)))
      } else {
        list(se = coefTable[["Std. Error"]][rows], t = coefTable[["t value"]][rows], p = coefTable[["Pr(>|t|)"]][rows])
      }
      lapply(tests, blankNonUnique, keep = keep)
    }
    result[["regression"]][["coefficients"]][c("se", "t", "p")] <-
      coefficientTests(coefs, valid_coefs, result[["regression"]][["saturated"]], uniqueCoefs)
    resultCoded[["regression"]][["coefficients"]][c("se", "t", "p")] <-
      coefficientTests(coefsCoded, valid_coefsCoded, resultCoded[["regression"]][["saturated"]], uniqueCoefsCoded)

    ## Model formula for predictors, based on coding, with and without aliases (the state does not depend on tableAlias)
    filledFormulaFor <- function(coefTable, coefNames) {
      fmtCoef     <- .formatCoefEquation(abs(coefTable[-1, 1]), digits = .numDecimals)
      coefFormula <- paste(ifelse(sign(coefTable[-1, 1]) == 1, " +", " \u2013"), fmtCoef, coefNames[-1], collapse = "", sep = " ")
      paste0(dep, " = ", .formatCoefEquation(coefTable[1, 1], digits = .numDecimals), coefFormula)
    }
    coefNames        <- if (options[["codeFactors"]]) termNamesCoded else termNames
    coefNamesAliased <- if (options[["codeFactors"]]) termNamesAliasedCoded else termNamesAliased
    filledFormula             <- filledFormulaFor(coefs, coefNames)
    filledFormulaAliased      <- filledFormulaFor(coefs, coefNamesAliased)
    filledFormulaCoded        <- filledFormulaFor(coefsCoded, coefNames)
    filledFormulaCodedAliased <- filledFormulaFor(coefsCoded, coefNamesAliased)

    result[["regression"]][["filledFormulaAliased"]]      <- gsubInteractionSymbol(filledFormulaAliased)
    resultCoded[["regression"]][["filledFormulaAliased"]] <- gsubInteractionSymbol(filledFormulaCodedAliased)
    result[["regression"]][["filledFormula"]] <- gsubInteractionSymbol(filledFormula)
    jaspResults[[currentDependent]][["doeResult"]] <- createJaspState(result)
    jaspResults[[currentDependent]][["doeResult"]]$dependOn(options = .doeAnalysisBaseDependencies())


    resultCoded[["regression"]][["filledFormula"]] <- gsubInteractionSymbol(filledFormulaCoded)
    jaspResults[[currentDependent]][["doeResultCoded"]] <- createJaspState(resultCoded)
    jaspResults[[currentDependent]][["doeResultCoded"]]$dependOn(options = .doeAnalysisBaseDependencies())
  }
}

# Factor coefficient names before display whitespace is removed; factors with one level have no contrast columns.
.doeFactorTermMap <- function(factors, dataset) {
  unlist(lapply(factors, function(var) {
    nContrasts <- nlevels(dataset[[var]]) - 1L
    if (nContrasts < 1L)
      return(stats::setNames(character(0), character(0)))
    stats::setNames(rep(var, nContrasts), paste0(var, seq_len(nContrasts)))
  }))
}

# Level of each main-effect coefficient of a discrete factor, for the Discrete Predictor Levels legend. lm() names the
# k-th sum-to-zero contrast of factor `var` "<var>k", which belongs to its k-th level, so the level follows from the
# coefficient name itself, whatever the order of the model terms and also when some contrasts are aliased.
.doeCoefficientLevels <- function(coefNames, factorVars, dataset) {
  vapply(seq_along(coefNames), function(i) {
    levelIndex <- as.integer(substring(coefNames[i], nchar(factorVars[i]) + 1))
    levels(dataset[[factorVars[i]]])[levelIndex]
  }, character(1))
}

# Alias letters of the design factors, assigned once from all factors in the order of the form (discrete factors, then
# continuous factors), whatever the model terms. A factor whose (decoded) name is a single capital letter keeps it as its
# alias (designs made in JASP name their factors A, B, C, ...). The other factors get the remaining letters in order,
# skipping every letter that is the name of a column of the analysis, so a letter never stands for another column than
# the one of that name. Factors left without a letter (more than 26) keep their name. Returns a named vector: alias by
# factor name.
.doeFactorAliases <- function(factors, otherColumns = character(0)) {
  factors <- factors[factors != ""]
  if (length(factors) == 0)
    return(character(0))
  decoded      <- jaspBase::decodeColNames(factors)
  otherDecoded <- jaspBase::decodeColNames(otherColumns[otherColumns != ""])
  aliases      <- ifelse(decoded %in% LETTERS, decoded, NA_character_)
  freeLetters  <- setdiff(LETTERS, c(decoded, otherDecoded))
  toAssign     <- which(is.na(aliases))
  nAssigned    <- min(length(toAssign), length(freeLetters))
  aliases[toAssign[seq_len(nAssigned)]] <- freeLetters[seq_len(nAssigned)]
  aliases[is.na(aliases)] <- factors[is.na(aliases)]
  return(stats::setNames(aliases, factors))
}

# Alias of a coefficient name ("<factor>", "<factor>^2" or "<discrete factor><level index>", joined by the interaction
# symbol): each whole component is mapped to the alias of its factor, keeping "^2" and the level index; the components
# are joined without the symbol (e.g. "AB"). Components of no factor (blocks, covariates, the intercept) are kept.
.doeAliasTermName <- function(term, aliases, discreteFactors) {
  components <- strsplit(term, "✻", fixed = TRUE)[[1]]
  factorNames <- gsub("\\s", "", names(aliases)) # whitespace is removed from the term names
  aliasedComponents <- vapply(components, function(component) {
    for (i in order(nchar(factorNames), decreasing = TRUE)) {
      name <- factorNames[i]
      if (component == name || component == paste0(name, "^2"))
        return(paste0(aliases[[i]], substring(component, nchar(name) + 1)))
      suffix <- substring(component, nchar(name) + 1)
      if (names(aliases)[i] %in% discreteFactors && startsWith(component, name) && grepl("^[0-9]+$", suffix))
        return(paste0(aliases[[i]], suffix))
    }
    return(component)
  }, character(1))
  return(paste0(aliasedComponents, collapse = ""))
}

# Legend of the alias letters, e.g. "Aliases: A = Temperature, B = Pressure.", without factors that are their own alias;
# NULL when there are none. Tables decode the names themselves, plots need decode = TRUE.
.doeAliasLegend <- function(aliases, decode = FALSE) {
  factorNames <- if (decode) jaspBase::decodeColNames(names(aliases)) else names(aliases)
  isAlias     <- aliases != jaspBase::decodeColNames(names(aliases)) & aliases != names(aliases)
  if (!any(isAlias))
    return(NULL)
  gettextf("Aliases: %s.", paste(aliases[isAlias], "=", factorNames[isAlias], collapse = ", "))
}

# VIF of each estimated coefficient: 1 / (1 - R^2) of its model-matrix column regressed on the other estimated columns
# (intercept partialled out), i.e. the diagonal of the inverse correlation matrix of those columns. Aliased (NA)
# coefficients are left out. NA for the intercept, for models without intercept and when there is no other column.
.getVIF <- function(regressionFit) {
  coefficients <- stats::coef(regressionFit)
  VIF          <- rep(NA_real_, length(coefficients))
  estimated    <- which(!is.na(coefficients) & names(coefficients) != "(Intercept)")
  if (length(estimated) < 2 || !"(Intercept)" %in% names(coefficients))
    return(VIF)
  correlations <- suppressWarnings(stats::cor(stats::model.matrix(regressionFit)[, estimated, drop = FALSE]))
  inverse      <- try(solve(correlations), silent = TRUE)
  if (jaspBase::isTryError(inverse))
    return(VIF)
  VIF[estimated] <- diag(inverse)
  return(VIF)
}

.doeResponseOptimizerTables <- function(jaspResults, options, dataset, continuousPredictors, discretePredictors, blocks, covariates, readyModelPresent) {
  roOptionsDf <- do.call(rbind, lapply(options[["responsesResponseOptimizer"]], as.data.frame))
  readyRO <- length(roOptionsDf$variable) > 0 # variable selected

  if (!readyModelPresent || !readyRO)
    return()

  # the optimizer is the expensive part: rerun it only when the states are invalidated (optimizer options or model changed)
  if (is.null(jaspResults[["roOptions"]]) || is.null(jaspResults[["roResult"]])) {
    roOptionsDf <- .doeResolveOptimizerSettings(roOptionsDf, dataset, options[["responseOptimizerManualBounds"]], options[["responseOptimizerManualTarget"]])
    settingsErrors <- .doeOptimizerSettingsErrors(roOptionsDf, options[["responseOptimizerManualBounds"]])
    searchRegion   <- .doeOptimizerSearchRegion(options[["optimizationSearchRegion"]], dataset, continuousPredictors)
    if (length(settingsErrors) > 0 || length(searchRegion[["errors"]]) > 0) {
      tb1 <- createJaspTable(gettext("Response Optimizer Settings"))
      tb1$dependOn(options = .doeResponseOptimizerDependencies())
      tb1$position <- 1
      jaspResults[["tableRoSettings"]] <- tb1
      fromData <- .doeOptimizerValuesFromData(roOptionsDf, options)
      if (length(settingsErrors) > 0 && (fromData[["bounds"]] || fromData[["targets"]]))
        settingsErrors <- c(settingsErrors, gettext("Bounds and targets that are not set manually are the observed minimum or maximum of the response."))
      tb1$setError(paste(c(settingsErrors, searchRegion[["errors"]]), collapse = " "))
      return()
    }

    roOptionsState <- createJaspState()
    jaspResults[["roOptions"]] <- roOptionsState
    jaspResults[["roOptions"]]$dependOn(options = .doeResponseOptimizerDependencies())
    roOptionsState$object <- roOptionsDf

    models    <- .doeOptimizerModels(jaspResults, roOptionsDf$variable, dataset, blocks, covariates)
    roOutcome <- .calculateOptimalResponse(jaspResults, options, dataset, continuousPredictors, discretePredictors, roOptionsDf$variable, roOptionsDf, models,
                                           searchRegion)
    roOutcome[["searchRegion"]] <- searchRegion
    roOutcomeState <- createJaspState()
    jaspResults[["roResult"]] <- roOutcomeState
    jaspResults[["roResult"]]$dependOn(options = .doeResponseOptimizerDependencies())
    roOutcomeState$object <- roOutcome
  }
  roOptionsDf <- jaspResults[["roOptions"]]$object
  roOutcome   <- jaspResults[["roResult"]]$object
  roDependent <- roOptionsDf$variable
  models      <- .doeOptimizerModels(jaspResults, roDependent, dataset, blocks, covariates)

  optimParam  <- roOutcome$parameters
  hasSolution <- !is.null(optimParam) # NULL when no setting with a unique prediction was found (aliased contrasts)
  desi <- roOutcome$desirability
  desi <- pmax(0, pmin(1, desi)) # after optim. desi can be bounded to 0 and 1
  if (length(continuousPredictors) >= 1 && !identical(continuousPredictors, ""))
    contLevels <- optimParam[names(optimParam) %in% continuousPredictors]
  if (length(discretePredictors) >= 1 && !identical(discretePredictors, ""))
    discLevels <- .doeDiscreteSettings(optimParam, discretePredictors)

  if (hasSolution)
    predValues <- .doePredictResponses(continuousLevels = contLevels, continuousPredictors = continuousPredictors, discretePredictors = discretePredictors,
                                       currentDiscreteLevels = discLevels, models = models, dependent = roDependent)

  # Did all the required calculations and saved to state, if tables should not be displayed return now
  if (!options[["optimizationSolutionTable"]])
    return()

  tb1 <- createJaspTable(gettext("Response Optimizer Settings"))
  tb1$addColumnInfo(name = "response", title = gettext("Response"), type = "string")
  tb1$addColumnInfo(name = "goal", title = gettext("Goal"), type = "string")
  tb1$addColumnInfo(name = "lb", title = gettext("Lower"), type = "number")
  tb1$addColumnInfo(name = "target", title = gettext("Target"), type = "number")
  tb1$addColumnInfo(name = "ub", title = gettext("Upper"), type = "number")
  tb1$addColumnInfo(name = "weight", title = gettext("Weight"), type = "number")
  tb1$addColumnInfo(name = "importance", title = gettext("Importance"), type = "number")
  tb1$dependOn(options = c(.doeResponseOptimizerDependencies(), "optimizationSolutionTable"))
  tb1$position <- 1
  jaspResults[["tableRoSettings"]] <- tb1

  rows1 <- data.frame(response = roOptionsDf$variable, goal = roOptionsDf$responseOptimizerGoal,
                      lb = roOptionsDf$responseOptimizerLowerBound, target = roOptionsDf$responseOptimizerTarget,
                      ub = roOptionsDf$responseOptimizerUpperBound, weight = roOptionsDf$responseOptimizerWeight,
                      importance = roOptionsDf$responseOptimizerImportance)
  rows1$goal <- paste0(toupper(substr(rows1$goal, 1, 1)), substr(rows1$goal, 2, nchar(rows1$goal))) # Capitalize
  tb1$addRows(rows1)

  fromData <- .doeOptimizerValuesFromData(roOptionsDf, options)
  if (fromData[["bounds"]] && fromData[["targets"]])
    tb1$addFootnote(gettext("The lower and upper bounds, and the targets of the goals maximize and minimize, are estimated from data."))
  else if (fromData[["bounds"]])
    tb1$addFootnote(gettext("The lower and upper bounds are estimated from data."))
  else if (fromData[["targets"]])
    tb1$addFootnote(gettext("The targets of the goals maximize and minimize are estimated from data."))
  for (note in .doeOptimizerTargetOutsideRangeNotes(roOptionsDf, options[["responseOptimizerManualBounds"]]))
    tb1$addFootnote(note)

  tb2 <- createJaspTable(gettext("Response Optimizer: Best Solution Found"))
  tb2$addColumnInfo(name = "desi", title = gettext("Composite desirability"), type = "number")
  for (dep in roDependent)
    tb2$addColumnInfo(name = paste0(dep, "_desirability"), title = dep, type = "number", overtitle = gettext("Individual desirability"))
  allPredictors <- c(continuousPredictors, unlist(discretePredictors))
  allPredictors <- allPredictors[allPredictors != ""]
  for (pred in allPredictors) {
    predType <- if (pred %in% continuousPredictors) "number" else "string"
    tb2$addColumnInfo(name = pred, title = pred, type = predType)
  }
  for (dep in roDependent) {
    colName  <- paste0(dep, "_fit")
    colTitle <- gettextf("%s fit", dep)
    tb2$addColumnInfo(name = colName, title = colTitle, type = "number")
  }
  tb2$dependOn(options = c(.doeResponseOptimizerDependencies(), "optimizationSolutionTable"))

  tb2$position <- 2
  jaspResults[["tableRoSolution"]] <- tb2
  if (!hasSolution) {
    tb2$setError(.doeOptimizerResultError(roOutcome))
    return()
  }

  rows2 <- data.frame(desi = desi)
  individualDesirabilities <- .doeIndividualDesirabilities(predValues, roOptionsDf)
  for (dep in roDependent)
    rows2[[paste0(dep, "_desirability")]] <- individualDesirabilities[[dep]]
  for (pred in allPredictors) {
    if (pred %in% continuousPredictors)
      rows2[[pred]] <- round(as.numeric(optimParam[[pred]]), .numDecimals)
    else
      rows2[[pred]] <- as.character(optimParam[[pred]])
  }
  for (dep in roDependent) {
    colName <- paste0(dep, "_fit")
    rows2[[colName]] <- round(as.numeric(predValues[[dep]]), .numDecimals)
  }
  tb2$addRows(rows2)
  searchRegion <- roOutcome[["searchRegion"]]
  if (searchRegion[["restricted"]]) {
    tb2$addFootnote(.doeSearchRegionNote(searchRegion))
    if (length(searchRegion[["outside"]]) > 0)
      tb2$addFootnote(gettextf("The search region extends beyond the observed range of %s, so the solution can involve extrapolation.",
                               paste(searchRegion[["outside"]], collapse = ", ")))
    if (length(continuousPredictors) > 1) # as without a region: a combination of levels can be one the design did not sample
      tb2$addFootnote(gettext("Combinations of factor levels within the search region may lie outside the sampled design region."))
  } else if (length(continuousPredictors) > 1) {
    tb2$addFootnote(gettext("Search bounds use each factor's observed range; combinations may lie outside the sampled design region."))
  }
  if (roOutcome[["searchFailed"]])
    tb2$addFootnote(gettext("Some optimization runs failed; the best solution found is shown."))
  if (desi <= 0)
    tb2$addFootnote(gettext("No acceptable setting was found. Very narrow feasible regions may be missed by the numerical search."))
  .doeAddPredictionSettingsFootnotes(tb2, blocks, covariates)
  .doeAddRemovedTermsPredictionNote(tb2, jaspResults, roDependent)
  if (.doeOptimizerModelsAliased(models))
    tb2$addFootnote(.doeAliasedOptimizerNote())
}

.doeResponseOptimizerPlots <- function(jaspResults, options, dataset, continuousPredictors,
                                       discretePredictors, blocks, covariates, readyModelPresent) {
  if (is.null(jaspResults[["roOptions"]]))
    return()
  roOptionsDf <- jaspResults[["roOptions"]]$object
  roDependent <- roOptionsDf$variable

  readyRO <- length(roDependent) > 0

  if (!options[["optimizationPlot"]] || !readyModelPresent || !readyRO)
    return()
  roOutcome <- jaspResults[["roResult"]]$object
  models <- .doeOptimizerModels(jaspResults, roDependent, dataset, blocks, covariates)

  discretePredictors <- unlist(discretePredictors)
  continuousPredictors <- unlist(continuousPredictors)

  jaspResults[["plotRo"]] <- createJaspContainer(title = gettext("Optimization Plot"))
  jaspResults[["plotRo"]]$dependOn(options = .doeOptimizationPlotDependencies()) # no empty container after a settings error
  jaspResults[["plotRo"]]$position <- 4

  # Create Df if custom parameters are entered
  if (options[["optimizationPlotCustomParameters"]]) {
    currentSettings <- options[["optimizationPlotCustomParameterValues"]]
    currentSettings <- do.call(cbind, lapply(currentSettings, function(x) setNames(data.frame(x$value, stringsAsFactors = FALSE), x$variable)))
    # if any of the values is == "" then return empty plot and table with note that asks to set value
    if (any(unlist(currentSettings) == "")) {
      jaspTable <- createJaspTable(gettext("Response Optimizer Settings"))
      jaspTable$addColumnInfo(name = "response", title = gettext("Response"), type = "string")
      jaspTable$addColumnInfo(name = "goal", title = gettext("Goal"), type = "string")
      jaspTable$addColumnInfo(name = "lb", title = gettext("Lower"), type = "number")
      jaspTable$addColumnInfo(name = "target", title = gettext("Target"), type = "number")
      jaspTable$addColumnInfo(name = "ub", title = gettext("Upper"), type = "number")
      jaspTable$addColumnInfo(name = "weight", title = gettext("Weight"), type = "number")
      jaspTable$addColumnInfo(name = "importance", title = gettext("Importance"), type = "number")
      jaspTable$addFootnote(gettext("Enter values for all predictors to create an optimization Plot with manual input parameters."))
      jaspTable$dependOn(options = .doeOptimizationPlotDependencies())
      jaspResults[["plotRo"]][["table"]] <- jaspTable
      return()
    }

    if (length(discretePredictors) >= 1 && !identical(discretePredictors, "")) {
      # transform factors to correct type
      for (discPred in discretePredictors) {
        # check if entered factor level is plausible
        if (!unlist(currentSettings[discPred]) %in% levels(dataset[[discPred]])) {
          jaspPlot <- createJaspPlot(title = gettext("Summary Plot"), width = 500, height = 500)
          jaspPlot$setError(gettextf("Enter plausible values for all discrete predictors. Value %1$s is not a level of the discrete predictor %2$s. Allowed values: %3$s.",
                                     unlist(currentSettings[discPred]), discPred, paste(levels(dataset[[discPred]]), collapse = ", ")))
          jaspPlot$dependOn(options = .doeOptimizationPlotDependencies())
          jaspResults[["plotRo"]][["plot"]] <- jaspPlot
          return()
        }
        currentSettings[discPred] <- factor(currentSettings[discPred], levels = levels(dataset[[discPred]])) # a named data frame, also with one predictor
      }
      currentDiscreteLevels <- .doeDiscreteSettings(currentSettings, discretePredictors)
    } else {
      currentDiscreteLevels <- ""
    }

    if (length(continuousPredictors) >= 1 && !identical(continuousPredictors, "")) {
      # transform continuous predictors to numeric and throw error if not possible
      for (contPred in continuousPredictors) {
        # check if entered continuous value is plausible
        if (is.na(as.numeric(currentSettings[contPred]))) {
          jaspPlot <- createJaspPlot(title = gettext("Summary Plot"), width = 500, height = 500)
          jaspPlot$setError(gettext("Enter plausible values for all continuous predictors. Only numeric values are allowed."))
          jaspPlot$dependOn(options = .doeOptimizationPlotDependencies())
          jaspResults[["plotRo"]][["plot"]] <- jaspPlot
          return()
        }
        currentSettings[contPred] <- as.numeric(currentSettings[contPred]) # a named data frame, also with one predictor
      }
      continuousLevels <- currentSettings[continuousPredictors]
    } else {
      continuousLevels <- ""
    }
  } else { # if default optimal parameters should be used
    currentSettings <- roOutcome$parameters
    if (is.null(currentSettings)) { # no setting with a unique prediction was found; manual settings can still have one
      jaspPlot <- createJaspPlot(title = gettext("Summary Plot"), width = 500, height = 500)
      jaspPlot$dependOn(options = .doeOptimizationPlotDependencies())
      jaspResults[["plotRo"]][["plot"]] <- jaspPlot
      jaspPlot$setError(.doeOptimizerResultError(roOutcome))
      return()
    }
    if (length(continuousPredictors) >= 1 && !identical(continuousPredictors, "")) {
      continuousLevels <- currentSettings[continuousPredictors]
    } else {
      continuousLevels <- ""
    }
    if (length(discretePredictors) >= 1 && !identical(discretePredictors, "")) {
      currentDiscreteLevels <- .doeDiscreteSettings(currentSettings, discretePredictors)
    } else {
      currentDiscreteLevels <- ""
    }
  }

  nrow <- length(roDependent) + 1
  allPredictors <- c(discretePredictors, continuousPredictors)
  allPredictors <- allPredictors[allPredictors != ""]
  ncol <- length(allPredictors)
  plotMat <- matrix(list(), nrow = nrow, ncol = ncol)
  extrapolationNoteBol <- FALSE

  for (row in seq_len(nrow)) {
    for (col in seq_len(ncol)) {
      # First row is for comp. desi
      outcomeType <- if (row == 1) "compDesi" else options[["optimizationPlotPredictionType"]]
      dependentTarget <- if (row == 1) "" else roDependent[row-1]
      currentPred <- allPredictors[col]
      yAxisLabel <- switch(outcomeType,
                           "compDesi" = gettext("Comp. desirability"),
                           "response" = dependentTarget,
                           "individualDesirability" = paste0(gettext("Ind. desirability ("), dependentTarget, ")"))
      xAxisLabel <- currentPred
      if (currentPred %in% discretePredictors) {
        plottingWindowDf <- data.frame(x = unique(dataset[[currentPred]]))
        plottingWindowDf$y <- .individualValueROprediction(value = plottingWindowDf$x,
                                                           valueName = currentPred,
                                                           outcomeType = outcomeType,
                                                           continuousLevels = continuousLevels,
                                                           continuousPredictors = continuousPredictors,
                                                           discretePredictors = discretePredictors,
                                                           currentDiscreteLevels = currentDiscreteLevels,
                                                           models = models,
                                                           dependent = roDependent,
                                                           dependentTarget = dependentTarget,
                                                           roOptionsDf = roOptionsDf)
        if (outcomeType == "compDesi"| outcomeType == "individualDesirability")
          plottingWindowDf$y <- pmax(0, pmin(1, plottingWindowDf$y))
        currentLevel <- if (is.list(currentDiscreteLevels)) currentDiscreteLevels[[currentPred]] else currentDiscreteLevels
        plottingWindowDf$color <- ifelse(as.character(plottingWindowDf$x) == as.character(currentLevel), "red", "blue")
        yLimits <- .doeOptimizationPlotLimits(plottingWindowDf$y, outcomeType)
        yBreaks <- jaspGraphs::getPrettyAxisBreaks(c(plottingWindowDf$y[!is.na(plottingWindowDf$y)], yLimits))
        plot <- ggplot2::ggplot(plottingWindowDf, ggplot2::aes(x = x, y = y, color = color)) +
          ggplot2::scale_y_continuous(name = yAxisLabel, limits = yLimits, breaks = yBreaks) +
          ggplot2::scale_color_identity() +
          ggplot2::xlab(xAxisLabel) +
          ggplot2::geom_point(size = 4) +
          jaspGraphs::themeJaspRaw() +
          jaspGraphs::geom_rangeframe()
      } else {
        currentPredValue <- as.numeric(continuousLevels[[currentPred]])
        plottingWindowDf <- data.frame(x = seq(from = min(dataset[[currentPred]], currentPredValue),
                                               to = max(dataset[[currentPred]], currentPredValue),
                                                length.out = 50))
        plottingWindowDf$y <- .individualValueROprediction(value = plottingWindowDf$x,
                                                           valueName = currentPred,
                                                           outcomeType = outcomeType,
                                                           continuousLevels = continuousLevels,
                                                           continuousPredictors = continuousPredictors,
                                                           discretePredictors = discretePredictors,
                                                           currentDiscreteLevels = currentDiscreteLevels,
                                                           models = models,
                                                           dependent = roDependent,
                                                           dependentTarget = dependentTarget,
                                                           roOptionsDf = roOptionsDf)
        if (outcomeType == "compDesi"| outcomeType == "individualDesirability")
          plottingWindowDf$y <- pmax(0, pmin(1, plottingWindowDf$y))
        xBreaks <- .doeFittingAxisBreaks(plottingWindowDf$x, width = 220) # a panel of 300 pixels
        # Coordinates for the indication of the current parameter settings
        redPointCoordX <- currentPredValue
        if (redPointCoordX < min(dataset[[currentPred]]) | redPointCoordX > max(dataset[[currentPred]]))
          extrapolationNoteBol <- TRUE
        redPointCoordY <- .individualValueROprediction(value = redPointCoordX,
                                                       valueName = currentPred,
                                                       outcomeType = outcomeType,
                                                       continuousLevels = continuousLevels,
                                                       continuousPredictors = continuousPredictors,
                                                       discretePredictors = discretePredictors,
                                                       currentDiscreteLevels = currentDiscreteLevels,
                                                       models = models,
                                                       dependent = roDependent,
                                                       dependentTarget = dependentTarget,
                                                       roOptionsDf = roOptionsDf)
        if (outcomeType == "compDesi"| outcomeType == "individualDesirability")
          redPointCoordY <- pmax(0, pmin(1, redPointCoordY))
        # with aliased contrasts, the current setting can be the only one with a unique prediction, between the grid points
        # of the curve (e.g., the mean of a factor confounded with the blocks); then the axis must still show it
        yValues <- if (all(is.na(plottingWindowDf$y))) redPointCoordY else plottingWindowDf$y
        yLimits <- .doeOptimizationPlotLimits(yValues, outcomeType)
        yBreaks <- jaspGraphs::getPrettyAxisBreaks(c(yValues[!is.na(yValues)], yLimits))
        plot <- ggplot2::ggplot(plottingWindowDf, ggplot2::aes(x = x, y = y)) +
          ggplot2::geom_line(color = "blue", linewidth = 1) +
          ggplot2::annotate("point", x = redPointCoordX, y = redPointCoordY, color = "red", size = 3) +
          ggplot2::scale_y_continuous(name = yAxisLabel, limits = yLimits, breaks = yBreaks) +
          ggplot2::scale_x_continuous(name = xAxisLabel, breaks = xBreaks) +
          jaspGraphs::themeJaspRaw() +
          jaspGraphs::geom_rangeframe()
      }
      plotMat[[row, col]] <- plot
    }
  }

  jaspPlot <- createJaspPlot(title = gettext("Summary Plot"), width = 300*ncol, height = 300*nrow)
  jaspPlot$dependOn(options = .doeOptimizationPlotDependencies())
  plotObject <- jaspGraphs::ggMatrixPlot(plotList = plotMat, nr = nrow, nc = ncol)
  jaspPlot$plotObject <- plotObject
  jaspResults[["plotRo"]][["plot"]] <- jaspPlot

  tbTitle <- if (options[["optimizationPlotCustomParameters"]]) gettext("Optimization Plot Summary (Manual Predictor Values)") else gettext("Optimization Plot Summary")
  tb <- createJaspTable(tbTitle)
  tb$addColumnInfo(name = "desi", title = gettext("Composite desirability"), type = "number")
  for (pred in allPredictors) {
    predType <- if (pred %in% continuousPredictors) "number" else "string"
    tb$addColumnInfo(name = pred, title = pred, type = predType)
  }

  for (dep in roDependent) {
    colName  <- paste0(dep, " fit")
    colTitle <- gettextf("%s fit", dep)
    tb$addColumnInfo(name = colName, title = colTitle, type = "number")
  }

  tb$dependOn(options = .doeOptimizationPlotDependencies())
  extrapolationNote <- .doeExtrapolationNote()
  if (extrapolationNoteBol)
    tb$addFootnote(extrapolationNote)
  if (!options[["optimizationPlotCustomParameters"]] && !options[["optimizationSolutionTable"]] &&
      !options[["optimizationIntervals"]] && roOutcome[["searchFailed"]])
    tb$addFootnote(gettext("Some optimization runs failed; the best solution found is shown."))
  jaspResults[["plotRo"]][["table"]] <- tb

  desi <- .predictDesirability(continuousLevels, continuousPredictors, discretePredictors, currentDiscreteLevels, models, roDependent,
                                           roOptionsDf) * -1 # because it is returned as negative for optim. but in this case we want the true value
  desi <- pmax(0, pmin(1, desi))
  predValues <- .doePredictResponses(continuousLevels = continuousLevels, continuousPredictors = continuousPredictors, discretePredictors = discretePredictors,
                                     currentDiscreteLevels = currentDiscreteLevels, models = models, dependent = roDependent)

  rows <- data.frame(desi = desi)
  for (pred in allPredictors) {
    if (pred %in% continuousPredictors)
      rows[[pred]] <- round(as.numeric(currentSettings[[pred]]), .numDecimals)
    else
      rows[[pred]] <- as.character(currentSettings[[pred]])
  }
  for (dep in roDependent)
    rows[[paste0(dep, " fit")]] <- round(as.numeric(predValues[[dep]]), .numDecimals)
  tb$addRows(rows)
  if (options[["optimizationPlotCustomParameters"]]) # at the optimum, the solution table already carries these notes
    .doeAddPredictionSettingsFootnotes(tb, blocks, covariates)
  if (anyNA(predValues))
    tb$addFootnote(.doeNotEstimablePredictionNote())
  else if (.doeOptimizerModelsAliased(models))
    tb$addFootnote(.doeAliasedOptimizerNote())

  if (options[["optimizationIntervals"]] && options[["optimizationPlotCustomParameters"]]) {
    predictionTable <- createJaspTable(gettext("Predicted Responses (Manual Predictor Values)"))
    predictionTable$dependOn(options = c(.doeOptimizationPlotDependencies(), "optimizationPlotCustomParameterValues",
                                         "optimizationIntervals", "optimizationIntervalsLevel"))
    jaspResults[["plotRo"]][["predictionTable"]] <- predictionTable
    .doeFillPredictionTable(predictionTable, jaspResults, roDependent, .doeSettingsAsList(currentSettings, allPredictors), dataset,
                            blocks, covariates, options[["optimizationIntervalsLevel"]])
    if (extrapolationNoteBol) # the intervals rest on the model beyond the data as well
      predictionTable$addFootnote(extrapolationNote)
  }

  if (options[["confirmationRuns"]] && options[["optimizationPlotCustomParameters"]]) {
    confirmationTable <- createJaspTable(gettext("Confirmation Runs (Manual Predictor Values)"))
    confirmationTable$dependOn(options = c(.doeOptimizationPlotDependencies(), "optimizationPlotCustomParameterValues",
                                           .doeConfirmationRunsDependencies()))
    jaspResults[["plotRo"]][["confirmationTable"]] <- confirmationTable
    .doeFillConfirmationTable(confirmationTable, jaspResults, roDependent, .doeSettingsAsList(currentSettings, allPredictors), dataset,
                              blocks, covariates, options)
    if (extrapolationNoteBol)
      confirmationTable$addFootnote(extrapolationNote)
  }
}

# Breaks of the horizontal axis of a factor in the optimization plot and the desirability heatmap: inside the plotted range
# (breaks beyond it would widen the axis of the interactive plot) and few enough for their labels to fit next to each other
# in the width of the panel (pixels; about 0.55 font size per character, one character of space between labels)
.doeFittingAxisBreaks <- function(x, width) {
  limits <- range(x, na.rm = TRUE)
  eps    <- 1e-10 * diff(limits) # pretty() values at the ends of the range can be off by rounding
  breaks <- NULL
  for (n in 4:2) {
    candidate <- pretty(limits, n = n)
    candidate <- candidate[candidate >= limits[1] - eps & candidate <= limits[2] + eps]
    if (length(candidate) < 2)
      next
    breaks <- candidate
    if (sum(nchar(format(breaks, trim = TRUE)) + 1) * 0.55 * jaspGraphs::graphOptions("fontsize") <= width)
      break
  }
  if (is.null(breaks)) unique(limits) else breaks
}

.doeResponseOptimizerPredictionTable <- function(jaspResults, options, dataset, continuousPredictors, discretePredictors, blocks, covariates, readyModelPresent) {
  if (!options[["optimizationIntervals"]] || !readyModelPresent || is.null(jaspResults[["roResult"]]) || !is.null(jaspResults[["tableRoPrediction"]]))
    return()

  table <- createJaspTable(gettext("Predicted Responses (Best Solution Found)"))
  table$dependOn(options = c(.doeResponseOptimizerDependencies(), "optimizationIntervals", "optimizationIntervalsLevel"))
  table$position <- 3
  jaspResults[["tableRoPrediction"]] <- table
  if (is.null(jaspResults[["roResult"]]$object[["parameters"]])) { # no setting with a unique prediction was found
    table$setError(.doeOptimizerResultError(jaspResults[["roResult"]]$object))
    return()
  }

  predictors <- c(unlist(discretePredictors), unlist(continuousPredictors))
  predictors <- predictors[predictors != ""]
  settings   <- .doeSettingsAsList(jaspResults[["roResult"]]$object[["parameters"]], predictors)
  .doeFillPredictionTable(table, jaspResults, jaspResults[["roOptions"]]$object$variable, settings, dataset, blocks, covariates,
                          options[["optimizationIntervalsLevel"]])
  if (.doeSettingsOutsideObservedRange(settings, dataset, continuousPredictors)) # a search region beyond the observed range
    table$addFootnote(.doeExtrapolationNote())
  if (!options[["optimizationSolutionTable"]] && jaspResults[["roResult"]]$object[["searchFailed"]])
    table$addFootnote(gettext("Some optimization runs failed; the best solution found is shown."))
}

.doeConfirmationRunsDependencies <- function() {
  c("confirmationRuns", "confirmationRunsValues", "optimizationIntervalsLevel")
}

# Confirmation runs at the best solution found: the observed mean of the runs compared with the prediction interval for the
# mean of that many new runs
.doeResponseOptimizerConfirmationTable <- function(jaspResults, options, dataset, continuousPredictors, discretePredictors, blocks, covariates, readyModelPresent) {
  if (!options[["confirmationRuns"]] || !readyModelPresent || is.null(jaspResults[["roResult"]]) || !is.null(jaspResults[["tableRoConfirmation"]]))
    return()

  table <- createJaspTable(gettext("Confirmation Runs (Best Solution Found)"))
  table$dependOn(options = c(.doeResponseOptimizerDependencies(), .doeConfirmationRunsDependencies()))
  table$position <- 3 # after the predicted responses (same position, created after it)
  jaspResults[["tableRoConfirmation"]] <- table
  if (is.null(jaspResults[["roResult"]]$object[["parameters"]])) { # no setting with a unique prediction was found
    table$setError(.doeOptimizerResultError(jaspResults[["roResult"]]$object))
    return()
  }

  predictors <- c(unlist(discretePredictors), unlist(continuousPredictors))
  predictors <- predictors[predictors != ""]
  settings   <- .doeSettingsAsList(jaspResults[["roResult"]]$object[["parameters"]], predictors)
  .doeFillConfirmationTable(table, jaspResults, jaspResults[["roOptions"]]$object$variable, settings, dataset, blocks, covariates, options)
  if (.doeSettingsOutsideObservedRange(settings, dataset, continuousPredictors)) # a search region beyond the observed range
    table$addFootnote(.doeExtrapolationNote())
}

# Observed values of the confirmation runs of each response (numeric(0) when none are entered); attribute "errors": the
# responses whose entry is not a list of numbers; attribute "ambiguous": the responses whose entry has a comma that can be read
# in two ways. Without a semicolon a comma separates runs, so a comma between two digits ("449,5", "30,31", "449.5, 450,2") can
# be a decimal mark or a separator; with semicolons a comma is a decimal mark, so a value such as "1,000" can still be one with
# a thousands separator.
.doeConfirmationRunValues <- function(entries, responses) {
  values    <- stats::setNames(rep(list(numeric(0)), length(responses)), responses)
  errors    <- character(0)
  ambiguous <- character(0)
  for (entry in entries) {
    response <- as.character(entry[["variable"]])
    if (!response %in% responses)
      next
    text       <- trimws(as.character(unlist(entry[["observedValues"]])))
    semicolons <- length(text) == 1 && grepl(";", text, fixed = TRUE)
    if (length(text) == 1 && ((!semicolons && grepl("[0-9],[0-9]", text)) ||
                              (semicolons && any(.doeThousandsLike(strsplit(text, "[;[:space:]]+")[[1]]))))) {
      ambiguous <- c(ambiguous, response)
      next
    }
    parsed <- .doeParseNumberList(text)
    if (is.null(parsed))
      errors <- c(errors, response)
    else
      values[[response]] <- parsed
  }
  attr(values, "errors")    <- errors
  attr(values, "ambiguous") <- ambiguous
  return(values)
}

# Per response: the prediction at the settings, the prediction interval for the mean of the m confirmation runs (Myers,
# Montgomery & Anderson-Cook, 2016), m, the observed mean, its difference from the prediction and whether it lies in the interval.
# Responses without observed values get the interval for a single run.
.doeFillConfirmationTable <- function(table, jaspResults, responses, settings, dataset, blocks, covariates, options) {
  level <- options[["optimizationIntervalsLevel"]]
  table$addColumnInfo(name = "response",     title = gettext("Response"),         type = "string")
  table$addColumnInfo(name = "fit",          title = gettext("Predicted"),        type = "number")
  table$addColumnInfo(name = "piLower",      title = gettext("Lower"),            type = "number", overtitle = gettextf("%s%% PI for the mean", 100 * level))
  table$addColumnInfo(name = "piUpper",      title = gettext("Upper"),            type = "number", overtitle = gettextf("%s%% PI for the mean", 100 * level))
  table$addColumnInfo(name = "runs",         title = gettext("m"),                type = "integer")
  table$addColumnInfo(name = "observedMean", title = gettext("Observed mean"),    type = "number")
  table$addColumnInfo(name = "difference",   title = gettext("Difference"),       type = "number")
  table$addColumnInfo(name = "withinInterval", title = gettext("Within interval"), type = "string")
  table$addCitation(.doeCanonicalCitation())

  observed <- .doeConfirmationRunValues(options[["confirmationRunsValues"]], responses)
  if (length(attr(observed, "errors")) > 0 || length(attr(observed, "ambiguous")) > 0) {
    messages <- c(
      if (length(attr(observed, "errors")) > 0)
        gettextf("Confirmation runs of %s: enter numbers separated by commas, or by semicolons when a comma is the decimal mark (e.g., 1.5, 2 or 1,5; 2).",
                 paste(attr(observed, "errors"), collapse = ", ")),
      if (length(attr(observed, "ambiguous")) > 0)
        gettextf("Confirmation runs of %s: a comma is ambiguous here. Without a semicolon, commas or spaces separate the runs and the decimal mark is a period (e.g., 449.5, 450.2), so a comma between two digits is not allowed. With a comma as the decimal mark, separate the runs by semicolons (e.g., 449,5; 450,2, or 449,5; for a single run). Thousands separators are not allowed.",
                 paste(attr(observed, "ambiguous"), collapse = ", "))
    )
    table$setError(paste(messages, collapse = " "))
    return()
  }

  rows <- do.call(rbind, lapply(responses, function(response) {
    fit       <- jaspResults[[response]][["doeResult"]]$object[["regression"]][["object"]]
    values    <- observed[[response]]
    runs      <- length(values)
    interval  <- .doePredictionWithIntervals(fit, settings, dataset, level, blocks, covariates, runs = max(1, runs))
    obsMean   <- if (runs > 0) mean(values) else NA_real_
    within    <- if (runs > 0 && !is.na(interval[["piLower"]]))
      (if (obsMean >= interval[["piLower"]] && obsMean <= interval[["piUpper"]]) gettext("Yes") else gettext("No")) else NA_character_
    data.frame(response = response, fit = interval[["fit"]], piLower = interval[["piLower"]], piUpper = interval[["piUpper"]],
               runs = if (runs > 0) runs else NA_integer_, observedMean = obsMean, difference = obsMean - interval[["fit"]],
               withinInterval = within, estimable = interval[["estimable"]], hasError = !is.na(interval[["fit"]]) && is.na(interval[["piLower"]]),
               stringsAsFactors = FALSE)
  }))
  table$setData(rows[!names(rows) %in% c("estimable", "hasError")])

  table$addFootnote(gettext("PI for the mean: prediction interval for the mean of the m confirmation runs at these settings, fit \u00B1 t \u00D7 \u221A(\u03C3\u00B2/m + SE(fit)\u00B2), with the residual standard deviation \u03C3 and the t quantile with the error degrees of freedom of the model. An observed mean outside the interval suggests that the model does not predict the response well at these settings."))
  if (any(is.na(rows[["runs"]])))
    table$addFootnote(gettext("Responses without observed values: the interval is for a single run (m = 1)."))
  if (any(rows[["hasError"]]))
    table$addFootnote(gettext("Intervals cannot be calculated when the model has no degrees of freedom for error."))
  if (!all(rows[["estimable"]]))
    table$addFootnote(.doeNotEstimablePredictionNote())
  .doeAddPredictionSettingsFootnotes(table, blocks, covariates, intervals = TRUE)
  .doeAddRemovedTermsPredictionNote(table, jaspResults, responses)
}

.doeDesirabilityCitation <- function() {
  "Derringer, G., & Suich, R. (1980). Simultaneous optimization of several response variables. Journal of Quality Technology, 12(4), 214-219."
}

# Heatmap of the composite desirability over the search region of two continuous factors, with the other factors held at the
# best solution found, and a marker at that solution
.doeResponseOptimizerHeatmap <- function(jaspResults, options, dataset, continuousPredictors, discretePredictors, blocks, covariates, readyModelPresent) {
  if (!options[["optimizationDesirabilityHeatmap"]] || !readyModelPresent || is.null(jaspResults[["roResult"]]) ||
      !is.null(jaspResults[["plotRoHeatmap"]]))
    return()

  container <- createJaspContainer(title = gettext("Composite Desirability Heatmap"))
  container$dependOn(options = c(.doeResponseOptimizerDependencies(), "optimizationDesirabilityHeatmap", "optimizationHeatmapHorizontalFactor",
                                 "optimizationHeatmapVerticalFactor", "optimizationHeatmapGridPoints"))
  container$position <- 4 # after the optimization plot (same position, created after it)
  jaspResults[["plotRoHeatmap"]] <- container
  plot <- createJaspPlot(title = gettext("Composite desirability"), width = 560, height = 460)
  plot$addCitation(.doeDesirabilityCitation())
  container[["plot"]] <- plot

  roOutcome   <- jaspResults[["roResult"]]$object
  roOptionsDf <- jaspResults[["roOptions"]]$object
  heatmap     <- .doeDesirabilityHeatmapData(roOutcome, roOptionsDf, options, dataset, continuousPredictors, discretePredictors, blocks, covariates,
                                             .doeOptimizerModels(jaspResults, roOptionsDf$variable, dataset, blocks, covariates))
  if (!is.null(heatmap[["error"]])) {
    plot$setError(heatmap[["error"]])
    return()
  }
  plot$plotObject <- .doeDesirabilityHeatmapPlot(heatmap)

  note <- .doeDesirabilityHeatmapNote(heatmap, blocks, covariates)
  container[["note"]] <- createJaspHtml(text = note, elementType = "p")
}

# Grid of the composite desirability for the heatmap, or error: why it cannot be drawn
.doeDesirabilityHeatmapData <- function(roOutcome, roOptionsDf, options, dataset, continuousPredictors, discretePredictors, blocks, covariates, models) {
  continuous <- unlist(continuousPredictors)
  continuous <- continuous[continuous != ""]
  xVar       <- options[["optimizationHeatmapHorizontalFactor"]]
  yVar       <- options[["optimizationHeatmapVerticalFactor"]]
  if (length(continuous) < 2)
    return(list(error = gettext("The desirability heatmap needs at least two continuous factors.")))
  if (!all(c(xVar, yVar) %in% continuous))
    return(list(error = gettext("Select two continuous factors for the axes of the desirability heatmap.")))
  if (xVar == yVar)
    return(list(error = gettext("Select two different continuous factors for the axes of the desirability heatmap.")))
  solution <- roOutcome[["parameters"]]
  if (is.null(solution))
    return(list(error = .doeOptimizerResultError(roOutcome)))
  region <- roOutcome[["searchRegion"]]
  fixed  <- c(xVar, yVar)[region[["fixed"]][c(xVar, yVar)]]
  if (length(fixed) > 0)
    return(list(error = gettextf("%s is held fixed in the search region, so it cannot be an axis of the desirability heatmap.", paste(fixed, collapse = ", "))))

  nPoints  <- options[["optimizationHeatmapGridPoints"]]
  xValues  <- seq(region[["lower"]][[xVar]], region[["upper"]][[xVar]], length.out = nPoints)
  yValues  <- seq(region[["lower"]][[yVar]], region[["upper"]][[yVar]], length.out = nPoints)
  grid     <- expand.grid(x = xValues, y = yValues)
  settings <- solution[rep(1, nrow(grid)), names(solution), drop = FALSE]
  settings[[xVar]] <- grid[["x"]]
  settings[[yVar]] <- grid[["y"]]
  rownames(settings) <- NULL

  predictions    <- .doePredictResponsesBatch(settings, models, roOptionsDf$variable)
  desirabilities <- .doeIndividualDesirabilities(predictions, roOptionsDf)
  grid[["desirability"]] <- pmax(0, pmin(1, .doeCompositeDesirabilities(desirabilities, roOptionsDf)))

  discrete <- unlist(discretePredictors)
  discrete <- discrete[discrete != ""]
  list(grid = grid, xVar = xVar, yVar = yVar, solution = solution, held = setdiff(continuous, c(xVar, yVar)), discrete = discrete,
       outside = intersect(c(xVar, yVar), region[["outside"]]), notEstimable = anyNA(grid[["desirability"]]))
}

.doeDesirabilityHeatmapPlot <- function(heatmap) {
  grid    <- heatmap[["grid"]]
  optimum <- data.frame(x = as.numeric(heatmap[["solution"]][[heatmap[["xVar"]]]]), y = as.numeric(heatmap[["solution"]][[heatmap[["yVar"]]]]))
  # an opaque raster: one layer for the whole grid
  ggplot2::ggplot(grid, ggplot2::aes(x = x, y = y, fill = desirability)) +
    ggplot2::geom_raster() +
    ggplot2::geom_point(data = optimum, mapping = ggplot2::aes(x = x, y = y), inherit.aes = FALSE, shape = 21, size = 4,
                        fill = "red", colour = "black") +
    # no label at the ends of the colour bar: the interactive plot draws the label at its top end over the title
    ggplot2::scale_fill_viridis_c(name = gettext("Desirability"), limits = c(0, 1), breaks = c(0.2, 0.4, 0.6, 0.8), direction = -1,
                                  na.value = "grey80") +
    # the interactive plot leaves about half of the width of 560 pixels for the heatmap, next to the colour bar
    ggplot2::scale_x_continuous(name = jaspBase::decodeColNames(heatmap[["xVar"]]), breaks = .doeFittingAxisBreaks(grid[["x"]], width = 260)) +
    ggplot2::scale_y_continuous(name = jaspBase::decodeColNames(heatmap[["yVar"]]), breaks = jaspGraphs::getPrettyAxisBreaks(grid[["y"]])) +
    jaspGraphs::geom_rangeframe() +
    jaspGraphs::themeJaspRaw(legend.position = "right") +
    ggplot2::theme(plot.margin = ggplot2::margin(t = 5, r = 20, b = 5, l = 5)) # room for the legend title at the right edge
}

# Note below the heatmap: the values at which the factors that are not on its axes are held
.doeDesirabilityHeatmapNote <- function(heatmap, blocks, covariates) {
  solution <- heatmap[["solution"]]
  held     <- heatmap[["held"]]
  discrete <- heatmap[["discrete"]]
  heldText <- function(vars, values) paste0(vars, " = ", values, collapse = ", ")
  notes <- c(
    gettext("The composite desirability over the search region of the two factors on the axes. The red point marks the best solution found."),
    if (length(held) > 0)
      gettextf("The other continuous factors are held at the best solution found: %s.",
               heldText(held, .doeFormatOptimizerValue(as.numeric(unlist(solution[held]))))),
    if (length(discrete) > 0)
      gettextf("The discrete factors are held at the best solution found: %s.",
               heldText(discrete, vapply(discrete, function(var) as.character(solution[[var]]), character(1)))),
    if (length(blocks) > 0 && !identical(blocks, ""))
      gettext("Predictions are averaged over the blocks."),
    if (length(covariates) > 0 && !identical(covariates, ""))
      gettext("Covariates are held at their mean."),
    if (length(heatmap[["outside"]]) > 0)
      gettextf("The search region extends beyond the observed range of %s, so the heatmap involves extrapolation there.",
               paste(heatmap[["outside"]], collapse = ", ")),
    if (heatmap[["notEstimable"]])
      gettext("Grey cells: the data cannot estimate the response there, because some contrasts of the model are aliased.")
  )
  paste(notes, collapse = " ")
}

# Fitted models of the optimized responses, with the data, blocks and covariates their predictions need
# (.doePredictResponses). The optimizer, the optimization plot and the prediction table all predict through
# .doePredictionModelRow, so they agree.
.doeOptimizerModels <- function(jaspResults, responses, dataset, blocks, covariates) {
  fits <- lapply(stats::setNames(responses, responses), function(response)
    jaspResults[[response]][["doeResult"]]$object[["regression"]][["object"]])
  list(fits = fits, dataset = dataset, blocks = blocks, covariates = covariates)
}

# Responses selected in the response optimizer that have no model because they could not be analysed (.doeResponseRunsError)
.doeOptimizerResponsesWithoutModel <- function(jaspResults, options, dependent) {
  roResponses <- vapply(options[["responsesResponseOptimizer"]], function(response) response[["variable"]], character(1))
  roResponses <- intersect(roResponses, dependent)
  roResponses[vapply(roResponses, function(response) is.null(jaspResults[[response]][["doeResult"]]), logical(1))]
}

.doeResponseOptimizerWithoutModelTable <- function(jaspResults, responses) {
  table <- createJaspTable(gettext("Response Optimizer Settings"))
  table$dependOn(options = .doeResponseOptimizerDependencies())
  table$position <- 1
  jaspResults[["tableRoSettings"]] <- table
  table$setError(sprintf(ngettext(length(responses),
                                  "The response optimizer cannot be used because the response %1$s could not be analysed, see its output.",
                                  "The response optimizer cannot be used because the responses %1$s could not be analysed, see their output."),
                         paste(responses, collapse = ", ")))
}

# Discrete predictor settings of the optimizer, as a named list so that each factor keeps its own levels
# (unlist() would merge them into one factor, jasp-issues#4665). A single setting stays as is.
.doeDiscreteSettings <- function(settings, discretePredictors) {
  if (length(settings) == 1)
    return(settings)
  return(as.list(settings)[unlist(discretePredictors)])
}

.doeResponseOptimizerDependencies <- function() {
  c("responsesResponseOptimizer", "responseOptimizerGoal", "responseOptimizerLowerBound", "responseOptimizerTarget",
    "responseOptimizerUpperBound", "responseOptimizerWeight", "responseOptimizerImportance",
    "responseOptimizerManualBounds", "responseOptimizerManualTarget", "optimizationSearchRegion",
    .doeAnalysisBaseDependencies())
}

# Whether any bound or target comes from the observed responses. The goal target always uses the entered target,
# so only maximize/minimize targets can come from the data.
.doeOptimizerValuesFromData <- function(roOptionsDf, options) {
  list(bounds  = !options[["responseOptimizerManualBounds"]],
       targets = !options[["responseOptimizerManualTarget"]] && any(roOptionsDf$responseOptimizerGoal != "target"))
}

# The optimization plot also depends on the plot-only options; the optimizer states above do not, so toggling them
# does not rerun the optimizer.
.doeOptimizationPlotDependencies <- function() {
  c(.doeResponseOptimizerDependencies(), "optimizationPlot", "optimizationPlotCustomParameters")
}

# Predictor settings (a one-row data frame, also with a single predictor) as a named list
.doeSettingsAsList <- function(settings, predictors) {
  return(as.list(settings[1, predictors, drop = FALSE]))
}

# Whether a setting of a continuous factor lies outside the observed range of that factor (predictions then extrapolate)
.doeSettingsOutsideObservedRange <- function(settings, dataset, continuousPredictors) {
  continuousPredictors <- unlist(continuousPredictors)
  continuousPredictors <- continuousPredictors[continuousPredictors != ""]
  any(vapply(continuousPredictors, function(factor) {
    value <- as.numeric(settings[[factor]])
    value < min(dataset[[factor]]) || value > max(dataset[[factor]])
  }, logical(1)))
}

.doeExtrapolationNote <- function() {
  gettext("One or more settings are outside the observed factor ranges. Predictions involve extrapolation.")
}

.doeFillPredictionTable <- function(table, jaspResults, responses, settings, dataset, blocks, covariates, level) {
  intervalLevel <- 100 * level
  table$addColumnInfo(name = "response", title = gettext("Response"), type = "string")
  table$addColumnInfo(name = "fit",      title = gettext("Fit"), type = "number")
  table$addColumnInfo(name = "se",       title = gettext("Standard error"), type = "number")
  table$addColumnInfo(name = "ciLower",  title = gettext("Lower"), type = "number", overtitle = gettextf("%s%% CI", intervalLevel))
  table$addColumnInfo(name = "ciUpper",  title = gettext("Upper"), type = "number", overtitle = gettextf("%s%% CI", intervalLevel))
  table$addColumnInfo(name = "piLower",  title = gettext("Lower"), type = "number", overtitle = gettextf("%s%% PI", intervalLevel))
  table$addColumnInfo(name = "piUpper",  title = gettext("Upper"), type = "number", overtitle = gettextf("%s%% PI", intervalLevel))

  rows <- do.call(rbind, lapply(responses, function(response) {
    fit <- jaspResults[[response]][["doeResult"]]$object[["regression"]][["object"]]
    cbind(response = response, .doePredictionWithIntervals(fit, settings, dataset, level, blocks, covariates))
  }))
  table$setData(rows[names(rows) != "estimable"])

  table$addFootnote(gettext("PI: prediction interval for a single new run."))
  if (any(is.na(rows[["se"]]) & rows[["estimable"]]))
    table$addFootnote(gettext("Intervals cannot be calculated when the model has no degrees of freedom for error."))
  if (!all(rows[["estimable"]]))
    table$addFootnote(.doeNotEstimablePredictionNote())
  .doeAddPredictionSettingsFootnotes(table, blocks, covariates, intervals = TRUE)
  .doeAddRemovedTermsPredictionNote(table, jaspResults, responses)
}

.doeAddRemovedTermsPredictionNote <- function(table, jaspResults, responses) {
  for (response in responses) {
    removed <- jaspResults[[response]][["doeResult"]]$object[["regression"]][["aliasNotes"]][["removedTerms"]]
    if (length(removed) > 0)
      table$addFootnote(gettextf("%1$s: predictions and optimization assume that the removed aliased terms (%2$s) have zero effects.", response, paste(removed, collapse = ", ")))
  }
}

.doeAddPredictionSettingsFootnotes <- function(table, blocks, covariates, intervals = FALSE) {
  if (length(blocks) > 0 && !identical(blocks, "")) {
    # the block effects are averaged out, so the PI is for a run in an average block
    blockNote <- if (intervals) {
      gettext("Predictions are averaged over the blocks; the prediction interval excludes variation between blocks.")
    } else {
      gettext("Predictions are averaged over the blocks.")
    }
    table$addFootnote(blockNote)
  }
  if (length(covariates) > 0 && !identical(covariates, ""))
    table$addFootnote(gettext("Covariates are held at their mean."))
}

# Model matrix row (1 x fitted coefficients) of the fit at the given predictor settings, a named list.
# Blocks are averaged out: the block columns are averaged over the block levels of the fit, which holds for any
# contrasts. Covariates are held at their mean. Attribute "estimable": whether the prediction is unique, which fails
# with aliased columns at settings the data cannot estimate (e.g., a combination of factor levels without runs).
.doePredictionModelRow <- function(fit, settings, dataset, blocks = NULL, covariates = NULL) {
  # A level of a discrete predictor without runs in this fit (the response was missing at all its runs) cannot be predicted
  unseenLevel <- vapply(names(settings), function(predictor) {
    fitLevels <- fit[["xlevels"]][[predictor]]
    !is.null(fitLevels) && !all(as.character(unlist(settings[[predictor]])) %in% fitLevels)
  }, logical(1))
  if (any(unseenLevel)) {
    x0 <- matrix(NA_real_, nrow = 1, ncol = sum(!is.na(stats::coef(fit))))
    attr(x0, "estimable") <- FALSE
    return(x0)
  }

  blocks      <- unlist(blocks)
  blocks      <- blocks[blocks != ""]
  blockLevels <- if (length(blocks) > 0) fit[["xlevels"]][[blocks]] # NULL when the block term is not in the model

  newdata   <- dataset[rep(1, max(1, length(blockLevels))), , drop = FALSE] # one row per block level; keeps the column types
  newdata[] <- lapply(newdata, function(x) { attr(x, "contrasts") <- NULL; x }) # contrasts come from the fit
  for (predictor in names(settings)) {
    value <- unlist(settings[[predictor]])
    newdata[[predictor]] <- if (is.factor(dataset[[predictor]])) {
      factor(as.character(value), levels = levels(dataset[[predictor]]))
    } else {
      as.numeric(as.character(value))
    }
  }
  covariates <- unlist(covariates)
  for (covariate in covariates[covariates != ""])
    newdata[[covariate]] <- mean(dataset[[covariate]])
  if (length(blockLevels) > 0)
    newdata[[blocks]] <- factor(blockLevels, levels = blockLevels)

  modelTerms   <- stats::delete.response(stats::terms(fit))
  x            <- stats::model.matrix(modelTerms, stats::model.frame(modelTerms, newdata, xlev = fit[["xlevels"]]),
                                      contrasts.arg = fit[["contrasts"]])
  x0           <- x[1, , drop = FALSE]
  blockColumns <- attr(x, "assign") %in% which(attr(modelTerms, "term.labels") %in% blocks)
  x0[, blockColumns] <- colMeans(x[, blockColumns, drop = FALSE])
  estimable <- .doeEstimable(fit, x0)
  x0        <- x0[, !is.na(stats::coef(fit)), drop = FALSE]
  attr(x0, "estimable") <- estimable
  return(x0)
}

# Model matrix rows of the fit at many predictor settings at once (settings: a data frame with one row per setting and one
# column per predictor), as .doePredictionModelRow gives them for each setting: blocks averaged out, covariates at their mean,
# only the columns of the estimated coefficients. Attribute "estimable": whether each prediction is unique.
.doePredictionModelRows <- function(fit, settings, dataset, blocks = NULL, covariates = NULL) {
  nSettings <- nrow(settings)
  coefs     <- stats::coef(fit)
  # a level of a discrete predictor without runs in this fit cannot be predicted
  unseen <- rep(FALSE, nSettings)
  for (predictor in names(settings)) {
    fitLevels <- fit[["xlevels"]][[predictor]]
    if (!is.null(fitLevels))
      unseen <- unseen | !as.character(settings[[predictor]]) %in% fitLevels
  }
  if (all(unseen)) {
    x <- matrix(NA_real_, nrow = nSettings, ncol = sum(!is.na(coefs)))
    attr(x, "estimable") <- rep(FALSE, nSettings)
    return(x)
  }

  blocks      <- unlist(blocks)
  blocks      <- blocks[blocks != ""]
  blockLevels <- if (length(blocks) > 0) fit[["xlevels"]][[blocks]] # NULL when the block term is not in the model
  nBlocks     <- max(1, length(blockLevels))

  # nBlocks rows per setting (setting 1 in all blocks, then setting 2, ...)
  rows      <- rep(seq_len(nSettings), each = nBlocks)
  newdata   <- dataset[rep(1, length(rows)), , drop = FALSE] # keeps the column types
  newdata[] <- lapply(newdata, function(x) { attr(x, "contrasts") <- NULL; x }) # contrasts come from the fit
  for (predictor in names(settings)) {
    value <- settings[[predictor]][rows]
    newdata[[predictor]] <- if (is.factor(dataset[[predictor]])) {
      value <- as.character(value)
      value[unseen[rows]] <- fit[["xlevels"]][[predictor]][1] # left out below; model.frame() cannot take levels without runs
      factor(value, levels = levels(dataset[[predictor]]))
    } else {
      as.numeric(as.character(value))
    }
  }
  covariates <- unlist(covariates)
  for (covariate in covariates[covariates != ""])
    newdata[[covariate]] <- mean(dataset[[covariate]])
  if (length(blockLevels) > 0)
    newdata[[blocks]] <- factor(rep(blockLevels, times = nSettings), levels = blockLevels)

  modelTerms <- stats::delete.response(stats::terms(fit))
  x          <- stats::model.matrix(modelTerms, stats::model.frame(modelTerms, newdata, xlev = fit[["xlevels"]]),
                                    contrasts.arg = fit[["contrasts"]])
  blockColumns <- attr(x, "assign") %in% which(attr(modelTerms, "term.labels") %in% blocks)
  x0 <- x[seq(1, by = nBlocks, length.out = nSettings), , drop = FALSE]
  if (any(blockColumns))
    x0[, blockColumns] <- rowsum(x[, blockColumns, drop = FALSE], rows, reorder = FALSE) / nBlocks
  estimable <- .doeEstimable(fit, x0) & !unseen
  x0 <- x0[, !is.na(coefs), drop = FALSE]
  x0[unseen, ] <- NA_real_
  attr(x0, "estimable") <- estimable
  return(x0)
}

# Predicted responses at many settings at once (settings: a data frame with one row per setting and a column for every
# predictor), from the models of .doeOptimizerModels: a matrix with one row per setting and one column per response, NA where
# the prediction is not unique. Equal to .doePredictResponses at each setting.
.doePredictResponsesBatch <- function(settings, models, dependent) {
  predictions <- vapply(dependent, function(response) {
    fit   <- models[["fits"]][[response]]
    coefs <- stats::coef(fit)
    x     <- .doePredictionModelRows(fit, settings, models[["dataset"]], models[["blocks"]], models[["covariates"]])
    value <- drop(x %*% coefs[!is.na(coefs)])
    value[!attr(x, "estimable")] <- NA_real_
    value
  }, numeric(nrow(settings)))
  matrix(predictions, nrow = nrow(settings), dimnames = list(NULL, dependent))
}

# Fitted response at the given predictor settings, with its standard error, the confidence interval for the mean
# response and the prediction interval for a single new observation, or for the mean of `runs` new observations
# (variance sigma^2 / runs + SE(fit)^2). Blocks are averaged out and covariates are held at their mean (.doePredictionModelRow).
.doePredictionWithIntervals <- function(fit, settings, dataset, level, blocks = NULL, covariates = NULL, runs = 1) {
  x0       <- .doePredictionModelRow(fit, settings, dataset, blocks, covariates)
  coefs    <- stats::coef(fit)
  fitValue <- drop(x0 %*% coefs[!is.na(coefs)])

  errorDf <- fit[["df.residual"]]
  if (!attr(x0, "estimable"))
    return(data.frame(fit = NA_real_, se = NA_real_, ciLower = NA_real_, ciUpper = NA_real_, piLower = NA_real_, piUpper = NA_real_, estimable = FALSE))
  if (errorDf == 0)
    return(data.frame(fit = fitValue, se = NA_real_, ciLower = NA_real_, ciUpper = NA_real_, piLower = NA_real_, piUpper = NA_real_, estimable = TRUE))

  sigma  <- sqrt(sum(stats::residuals(fit)^2) / errorDf)
  seFit  <- sqrt(drop(x0 %*% stats::vcov(fit, complete = FALSE) %*% t(x0)))
  sePred <- sqrt(seFit^2 + sigma^2 / runs)
  tCrit  <- stats::qt((1 + level) / 2, errorDf)
  data.frame(fit     = fitValue,
             se      = seFit,
             ciLower = fitValue - tCrit * seFit,
             ciUpper = fitValue + tCrit * seFit,
             piLower = fitValue - tCrit * sePred,
             piUpper = fitValue + tCrit * sePred,
             estimable = TRUE)
}

# searchRegion: the region of the continuous factors to search (.doeOptimizerSearchRegion)
.calculateOptimalResponse <- function(jaspResults, options, dataset, continuousPredictors, discretePredictors, dependent, roOptionsDf, models,
                                      searchRegion) {

  searchFailed <- FALSE
  if (length(continuousPredictors) >= 1 && !identical(continuousPredictors, "")) {
    # starting points (the design points) and limits for cont. variables
    continuousPredictorsData <- dataset[continuousPredictors]
    continuousPredictorsStarts <- unique(as.matrix(continuousPredictorsData))
    continuousPredictorsMin <- sapply(continuousPredictorsData, min)
    continuousPredictorsMax <- sapply(continuousPredictorsData, max)
    if (searchRegion[["restricted"]]) {
      # the design points moved into the restricted region (the nearest point of the region), and the centre of the region
      continuousPredictorsMin    <- searchRegion[["lower"]][continuousPredictors]
      continuousPredictorsMax    <- searchRegion[["upper"]][continuousPredictors]
      clipped                    <- pmin(pmax(continuousPredictorsStarts, rep(continuousPredictorsMin, each = nrow(continuousPredictorsStarts))),
                                         rep(continuousPredictorsMax, each = nrow(continuousPredictorsStarts)))
      continuousPredictorsStarts <- unique(rbind(clipped, (continuousPredictorsMin + continuousPredictorsMax) / 2))
    }
  }
  # observed range of each response: the unit in which .doeOptimizeContinuous measures how far a prediction is from its bounds
  responseScale <- vapply(roOptionsDf$variable, function(response) {
    responseRange <- diff(range(dataset[[response]], na.rm = TRUE))
    if (is.finite(responseRange) && responseRange > 0) responseRange else 1
  }, numeric(1))

  if (length(discretePredictors) >= 1 && !identical(discretePredictors, "")) {
    discretePredictorLevelList <- list()
    for (i in seq_along(discretePredictors)) {
      predictor_i <- discretePredictors[i]
      discretePredictorLevelList[[predictor_i]] <- levels(dataset[[predictor_i]])
    }

    discreteCoefNames <- unname(unlist(Map(function(v) paste0(v, seq_len(nlevels(dataset[[v]]) - 1)), discretePredictors)))

    gridSearchDf <- expand.grid(discretePredictorLevelList)
    optimalResultDf <- gridSearchDf
    optimalResultDf[["outcomeValue"]] <- rep(NA, nrow(optimalResultDf))
    if (length(continuousPredictors) >= 1 && !identical(continuousPredictors, "")) {
      optimalResultDf[continuousPredictors] <- rep(NA, nrow(optimalResultDf))
    }

    # Loop over all possible discrete value (combinations)
    for (i in seq_len(nrow(gridSearchDf))) {
      currentDiscreteLevels <- gridSearchDf[i,]
      if (length(continuousPredictors) >= 1 && !identical(continuousPredictors, "")) {
        currrentOptimResult <- .doeOptimizeContinuous(continuousPredictorsStarts, continuousPredictorsMin, continuousPredictorsMax,
                                                      continuousPredictors, discretePredictors, currentDiscreteLevels,
                                                      models, dependent, roOptionsDf, responseScale)
        searchFailed <- searchFailed || currrentOptimResult$failed
        # NA (left out below) when this combination has no setting with a unique prediction (aliased contrasts)
        optimalResultDf[i, "outcomeValue"] <- currrentOptimResult$value * -1  # after optimization the sign can be switched again
        optimalResultDf[i, continuousPredictors] <- currrentOptimResult$par
      } else {
        optimalResultDf[i, "outcomeValue"]  <-  .predictDesirability(continuousLevels, continuousPredictors, discretePredictors, currentDiscreteLevels, models, dependent,
                                                                     roOptionsDf) * -1
      }
    }
  } else {
    currrentOptimResult <- .doeOptimizeContinuous(continuousPredictorsStarts, continuousPredictorsMin, continuousPredictorsMax,
                                                  continuousPredictors, discretePredictors, currentDiscreteLevels,
                                                  models, dependent, roOptionsDf, responseScale)
    searchFailed <- searchFailed || currrentOptimResult$failed
    optimalResultDf <- data.frame("outcomeValue" = currrentOptimResult$value * -1)  # after optimization the sign can be switched again
    optimalResultDf[continuousPredictors] <- currrentOptimResult$par
  }
  # Settings without a unique prediction (aliased contrasts) have NA and are skipped. Averaged over the blocks, not even
  # the design points need to have one, e.g. when a factor is held constant within blocks (a block contrast aliased with
  # it); then only settings between the design points can have one, which the search can miss.
  if (all(is.na(optimalResultDf$outcomeValue)))
    return(list(parameters = NULL, desirability = NA_real_, searchFailed = searchFailed))
  # drop = FALSE keeps a named one-row data frame also with a single predictor
  optimalParameters <- optimalResultDf[which.max(optimalResultDf$outcomeValue), names(optimalResultDf) != "outcomeValue", drop = FALSE]
  maxDesirability <- max(optimalResultDf$outcomeValue, na.rm = TRUE)

  return(list(parameters = optimalParameters, desirability = maxDesirability, searchFailed = searchFailed))
}


# Maximizes the composite desirability over the continuous predictors within their observed ranges.
# 1. L-BFGS-B from the first design point (the former single start, so the result is never worse) and from the nStarts design
#    points with the highest desirability. The desirability is flat (0 beyond a bound, 1 beyond a target), so a single start can
#    stall there.
# 2. If the best result has desirability 0, no start reached the acceptable region: first minimize how far the predictions are
#    from their acceptable intervals (.doeOptimizerDistanceToBounds, from the design points closest to them), then maximize the
#    desirability from the point reached. The distance keeps a margin from the bounds, so that the point reached has a
#    desirability above 0. When the acceptable region is so narrow that the margin leaves nothing of it, this is repeated with a
#    smaller margin (down to none), until a setting with a desirability above 0 is found.
# 3. Polish the best result with a derivative-free search, because the desirability has kinks (e.g. where a prediction equals
#    its target) at which L-BFGS-B can stop short of the optimum.
# At such a kink the line search of L-BFGS-B can also fail (convergence code 51 or 52, depending on the platform's floating point
# details). It then still returns the best setting it reached, within the bounds, so that setting is used like a converged one
# (in steps 1 and 2), with its value recomputed.
# A result is only replaced by a better one, so settings where step 1 already succeeded keep their result unless step 3 improves it.
# Predictors with equal lower and upper bounds are held fixed at that value: the search runs over the other predictors only, and
# the result has the fixed value exactly. The start points must lie within the bounds.
.doeOptimizeContinuous <- function(startPoints, lower, upper, continuousPredictors, discretePredictors, currentDiscreteLevels,
                                   models, dependent, roOptionsDf, responseScale, nStarts = 3) {
  # the search is over the free predictors; toFull() completes a setting of them with the fixed predictors
  free        <- lower < upper
  fullLower   <- lower
  toFull      <- function(par) {
    full       <- fullLower
    full[free] <- par
    full
  }
  lower       <- lower[free]
  upper       <- upper[free]
  startPoints <- unique(startPoints[, free, drop = FALSE])
  # NA: no unique prediction at these settings (aliased contrasts). optim() needs a number, so the search treats them as
  # desirability 0; the result is checked afterwards.
  rawNegDesirability <- function(par) .predictDesirability(toFull(par), continuousPredictors, discretePredictors, currentDiscreteLevels,
                                                            models, dependent, roOptionsDf)
  if (!any(free)) # all predictors are fixed: nothing to search
    return(list(par = fullLower, value = rawNegDesirability(numeric(0)), failed = FALSE))
  negDesirability <- function(par) {
    value <- rawNegDesirability(par)
    if (is.na(value)) 0 else value
  }
  distanceToBounds <- function(par, margin) {
    outcome <- .doePredictResponses(toFull(par), continuousPredictors, discretePredictors, currentDiscreteLevels, models, dependent)
    if (anyNA(outcome)) 1e3 else .doeOptimizerDistanceToBounds(outcome, roOptionsDf, responseScale, margin)
  }
  rawStartValue <- vapply(seq_len(nrow(startPoints)), function(s) rawNegDesirability(startPoints[s, ]), numeric(1))
  startValue    <- ifelse(is.na(rawStartValue), 0, rawStartValue)
  startRows     <- unique(c(1, order(startValue)[seq_len(min(nStarts, nrow(startPoints)))])) # order() keeps ties in design order
  best <- NULL
  failed <- FALSE
  # usableCodes: optim() convergence codes whose point is used (anything else counts as a failed run). After an abnormal end of
  # the line search (51, 52) the value optim() returns need not belong to the returned setting (with code 52 it can even be
  # uninitialised), so it is recomputed there; the run fails if that is not a number.
  optimArgs <- c("par", "fn", "gr", "method", "lower", "upper", "control", "hessian")
  runOptim <- function(..., usableCodes = 0) {
    arguments <- list(...)
    result    <- try(do.call(stats::optim, arguments), silent = TRUE)
    if (!isTryError(result) && result$convergence %in% c(51, 52) && result$convergence %in% usableCodes && all(is.finite(result$par))) {
      value        <- try(do.call(arguments[["fn"]], c(list(result$par), arguments[setdiff(names(arguments), optimArgs)])), silent = TRUE)
      result$value <- if (isTryError(value) || length(value) != 1) NA_real_ else value
    }
    if (isTryError(result) || !result$convergence %in% usableCodes || !is.finite(result$value) || any(!is.finite(result$par))) {
      failed <<- TRUE
      return(NULL)
    }
    result
  }
  keepBetter <- function(result) if (!is.null(result) && (is.null(best) || result$value < best$value)) result else best

  lineSearchCodes <- c(0, 51, 52) # converged, or stopped by the line search at the best setting reached
  for (s in startRows)
    best <- keepBetter(runOptim(par = startPoints[s, ], fn = negDesirability, method = "L-BFGS-B", lower = lower, upper = upper,
                                usableCodes = lineSearchCodes))

  # Step 2: nothing acceptable reached from the design points. All desirabilities are 0 there, so the design points closest to
  # the acceptable region are the starts. From the point each start reaches, the desirability is maximized (little cost while it
  # is still 0, and the result can only get better). A smaller margin is only tried while the desirability is still 0.
  for (margin in c(0.01, 0.001, 0.0001, 0)) {
    if (!is.null(best) && best$value < 0) break
    startDistance <- vapply(seq_len(nrow(startPoints)), function(s) distanceToBounds(startPoints[s, ], margin), numeric(1))
    for (s in order(startDistance)[seq_len(min(nStarts, nrow(startPoints)))]) { # order() keeps ties in design order
      nearest <- runOptim(par = startPoints[s, ], fn = distanceToBounds, margin = margin, method = "L-BFGS-B", lower = lower, upper = upper,
                          usableCodes = lineSearchCodes)
      if (!is.null(nearest))
        best <- keepBetter(runOptim(par = nearest$par, fn = negDesirability, method = "L-BFGS-B", lower = lower, upper = upper,
                                    usableCodes = lineSearchCodes))
    }
  }

  # Step 3: derivative-free polish, with the predictors kept inside their observed ranges. A polish that stops at maxit
  # (code 1) still ends at a valid setting and is only kept if it improves the result, so it is not a failed run.
  clampedNegDesirability <- function(par) negDesirability(pmin(pmax(par, lower), upper))
  if (!is.null(best) && best$value < 0) {
    polished <- if (length(best$par) > 1) {
      runOptim(par = best$par, fn = clampedNegDesirability, method = "Nelder-Mead", control = list(reltol = 1e-10, maxit = 500),
               usableCodes = c(0, 1))
    } else if (upper > lower) {
      width <- 0.1 * (upper - lower) # one predictor: Brent in a window around the result
      runOptim(par = best$par, fn = clampedNegDesirability, method = "Brent",
            lower = max(lower, best$par - width), upper = min(upper, best$par + width))
    }
    if (!is.null(polished)) {
      polished$par <- pmin(pmax(polished$par, lower), upper)
      if (!is.na(rawNegDesirability(polished$par)) && polished$value < best$value)
        best <- polished
    }
  }

  if (is.null(best))
    return(list(par = toFull(startPoints[1, ]), value = NA_real_, failed = TRUE))
  best$failed <- failed
  best$par   <- pmin(pmax(best$par, lower), upper) # L-BFGS-B can overshoot a bound by rounding (1 + 2e-16), which looks like extrapolation
  best$value <- rawNegDesirability(best$par)
  # An optimum without a unique prediction falls back to the best start point that has one; NA when none has
  if (is.na(best$value) && any(!is.na(rawStartValue))) {
    s          <- which.min(rawStartValue)
    best$par   <- startPoints[s, ]
    best$value <- rawStartValue[s]
  }
  best$par <- toFull(best$par)
  return(best)
}

# Squared distance of the predicted responses from their acceptable intervals (lower bound and/or upper bound, depending on the
# goal), 0 when all are within, in units of the observed range of the response and summed over the responses. Squared, so that
# the optimizer does not stall at a kink. The interval is shrunk by a margin (a fraction of the observed range of the response),
# so a distance of 0 means every desirability is above 0 (it is 0 on the bound itself).
.doeOptimizerDistanceToBounds <- function(outcome, roOptionsDf, responseScale, margin = 0.01) {
  distance <- 0
  for (response in names(outcome)) {
    row    <- roOptionsDf[roOptionsDf$variable == response, ]
    value  <- unname(outcome[response])
    shrink <- margin * responseScale[[response]]
    lower  <- row$responseOptimizerLowerBound
    upper  <- row$responseOptimizerUpperBound
    target <- row$responseOptimizerTarget
    # bounds a goal does not use are NA; the shrinking never reaches beyond the middle between bound and target
    innerLower <- if (is.na(lower)) -Inf else lower + max(0, min(shrink, (target - lower) / 2))
    innerUpper <- if (is.na(upper))  Inf else upper - max(0, min(shrink, (upper - target) / 2))
    distance   <- distance + (max(0, innerLower - value, value - innerUpper) / responseScale[[response]])^2
  }
  return(distance)
}

.individualValueROprediction <- function(value, valueName,
                                         outcomeType = c("response", "individualDesirability", "compDesi"),
                                         continuousLevels, continuousPredictors,
                                         discretePredictors, currentDiscreteLevels,
                                         models, dependent, dependentTarget = "",
                                         roOptionsDf) {
  returnedValue <- numeric(length = length(value))
  for (i in seq_along(value)) {
    if (valueName %in% continuousPredictors) {
      if (length(continuousPredictors) > 1) {
        valueIndex <- which(names(continuousLevels) == valueName)
        continuousLevels[valueIndex] <- value[i]
      } else {
        continuousLevels <- value[i]
      }
    } else if ((valueName %in% discretePredictors)) {
      if (length(discretePredictors) > 1) {
        currentDiscreteLevels[[valueName]] <- value[i] # [[ ]] keeps the factor; [ ] on a list would drop it to its code
      } else {
        currentDiscreteLevels <- value[i]
      }
    }
    compDesi <- .predictDesirability(continuousLevels, continuousPredictors, discretePredictors, currentDiscreteLevels, models, dependent,
                                     roOptionsDf) * -1  # flip sign again

    if (dependentTarget != "") {
      rawPrediction <- .doePredictResponses(continuousLevels, continuousPredictors, discretePredictors,
                                            currentDiscreteLevels, models, dependent)
      rawPrediction <- rawPrediction[dependentTarget]

      indDesi <- if (anyNA(rawPrediction)) NA_real_ else .calculateDesirability(rawPrediction, roOptionsDf)
    }
    returnedValue[i] <- switch(outcomeType,
                               "response" = rawPrediction,
                               "individualDesirability" = indDesi,
                               "compDesi" = compDesi)
  }
  return(returnedValue)
}

# Predicted responses (named by response) at the optimizer's predictor settings, from the models of
# .doeOptimizerModels. Each kind of setting is a data frame row, a named vector or list, or a single unnamed value
# when there is only one predictor of that kind. Unused settings are not evaluated (they can be missing arguments).
.doePredictResponses <- function(continuousLevels, continuousPredictors, discretePredictors,
                                 currentDiscreteLevels, models, dependent) {
  settingValue <- function(levels, predictor) if (predictor %in% names(levels)) levels[[predictor]] else levels[[1]]
  continuousPredictors <- unlist(continuousPredictors)
  discretePredictors   <- unlist(discretePredictors)
  settings <- list()
  for (predictor in continuousPredictors[continuousPredictors != ""])
    settings[[predictor]] <- settingValue(continuousLevels, predictor)
  for (predictor in discretePredictors[discretePredictors != ""])
    settings[[predictor]] <- settingValue(currentDiscreteLevels, predictor)

  vapply(dependent, function(response) {
    fit   <- models[["fits"]][[response]]
    coefs <- stats::coef(fit)
    x0    <- .doePredictionModelRow(fit, settings, models[["dataset"]], models[["blocks"]], models[["covariates"]])
    if (attr(x0, "estimable")) drop(x0 %*% coefs[!is.na(coefs)]) else NA_real_
  }, numeric(1))
}

# y-axis limits of an optimization plot panel; settings without a unique prediction (NA) are left out
.doeOptimizationPlotLimits <- function(y, outcomeType) {
  y <- y[!is.na(y)]
  if (outcomeType != "response" || length(y) == 0)
    return(c(0, 1))
  c(min(y) - 0.1 * abs(min(y)), max(y) + 0.1 * abs(max(y)))
}

.doeAliasedOptimizerNote <- function() {
  gettext("Some contrasts of the model are aliased, so the data cannot estimate the response at some settings (e.g., combinations of factor levels without runs). These settings are left out.")
}

.doeOptimizerResultError <- function(outcome) {
  if (outcome[["searchFailed"]])
    return(gettext("Optimization did not converge. Check the response goals and bounds."))
  .doeOptimizerNotEstimableError()
}

.doeOptimizerNotEstimableError <- function() {
  gettext("The response optimizer cannot be used with this model: some contrasts are aliased, and it found no setting at which the data can estimate the response (e.g., when a factor is held constant within blocks, as the predictions are averaged over the blocks).")
}

.doeNotEstimablePredictionNote <- function() {
  gettext("Not shown: the data cannot estimate the response at these settings, because some contrasts of the model are aliased (e.g., a combination of factor levels without runs).")
}

# Whether any of the optimizer models has aliased columns, so that some settings have no unique prediction
.doeOptimizerModelsAliased <- function(models) {
  any(vapply(models[["fits"]], function(fit) !is.null(.doeFitNullSpace(fit)), logical(1)))
}


.predictDesirability <- function(continuousLevels, continuousPredictors, discretePredictors, currentDiscreteLevels, models, dependent,
                                 roOptionsDf) {
  outcome <- .doePredictResponses(continuousLevels, continuousPredictors, discretePredictors, currentDiscreteLevels, models, dependent)
  if (anyNA(outcome)) # no unique prediction at these settings
    return(NA_real_)
  desirabilityOutcome <- .calculateDesirability(outcome, roOptionsDf)
  desirabilityOutcome <- desirabilityOutcome * -1  # because optimization minimizes
  return(desirabilityOutcome)
}

# Desirability function formulas follow Derringer & Suich (1980), Journal of Quality Technology, 12(4), 214-219.
# roOptionsDf holds the resolved bounds and targets of .doeResolveOptimizerSettings, checked by .doeOptimizerSettingsErrors.
.calculateDesirability <- function(outcome, roOptionsDf) {
  importances <- setNames(roOptionsDf$responseOptimizerImportance, roOptionsDf$variable)
  desiVector  <- .doeIndividualDesirabilities(outcome, roOptionsDf)
  if (length(outcome) > 1)
    desiVector <- pmax(0, pmin(1, desiVector)) # if compound desirability is calculated out of multiple desirabilities, these should be bound to 0 and 1, else only bound the compound desirability after optimization

  importances <- importances / sum(importances) # so it sums up to 1
  compoundDesi <- prod(desiVector^importances)
  return(compoundDesi)
}

# Individual desirability d of each response (Derringer & Suich, 1980) at the predicted values in outcome: a named vector, or a
# matrix with one column per response (one row per setting); the result has the same shape and names. Between the bound and
# the target, d = (distance from the bound / distance from the bound to the target)^weight; d is 0 beyond a bound and 1 at
# or beyond the target of maximize and minimize. NA predictions give NA.
.doeIndividualDesirabilities <- function(outcome, roOptionsDf) {
  settings <- function(response) roOptionsDf[roOptionsDf$variable == response, , drop = FALSE][1, ]
  if (is.matrix(outcome)) {
    for (response in colnames(outcome))
      outcome[, response] <- .doeIndividualDesirability(outcome[, response], settings(response))
    return(outcome)
  }
  desirability <- vapply(names(outcome), function(response) .doeIndividualDesirability(unname(outcome[response]), settings(response)), numeric(1))
  return(desirability)
}

# Individual desirability of the values of one response; row: its resolved optimizer settings (.doeResolveOptimizerSettings)
.doeIndividualDesirability <- function(value, row) {
  lb     <- row$responseOptimizerLowerBound
  target <- row$responseOptimizerTarget
  ub     <- row$responseOptimizerUpperBound
  weight <- row$responseOptimizerWeight
  # the target is checked before the ratios, so a bound equal to the target gives no 0/0 (ifelse() computes all branches,
  # but only returns the selected one)
  switch(row$responseOptimizerGoal,
    "maximize" = ifelse(value < lb, 0, ifelse(value >= target, 1, ((value - lb) / (target - lb))^weight)),
    "minimize" = ifelse(value > ub, 0, ifelse(value <= target, 1, ((ub - value) / (ub - target))^weight)),
    "target"   = ifelse(value < lb | value > ub, 0, ifelse(value == target, 1, ifelse(value < target,
      ((value - lb) / (target - lb))^weight, ((ub - value) / (ub - target))^weight)))
  )
}

# Composite desirability of a matrix of individual desirabilities (one column per response, one row per setting): the weighted
# geometric mean with the importances, normalized to sum to 1, as weights. As in .calculateDesirability, the individual
# desirabilities are bounded to [0, 1] when there is more than one response.
.doeCompositeDesirabilities <- function(desirabilities, roOptionsDf) {
  importances <- setNames(roOptionsDf$responseOptimizerImportance, roOptionsDf$variable)[colnames(desirabilities)]
  importances <- importances / sum(importances)
  if (ncol(desirabilities) > 1)
    desirabilities[] <- pmax(0, pmin(1, desirabilities))
  composite <- rep(1, nrow(desirabilities))
  for (j in seq_len(ncol(desirabilities)))
    composite <- composite * desirabilities[, j]^importances[[j]]
  return(composite)
}

# Lower bound, target and upper bound of each response as used by the desirability: the entered values, or the
# observed minimum/maximum of the response when they are not set manually. Bounds a goal does not use are NA.
.doeResolveOptimizerSettings <- function(roOptionsDf, dataset, manualBounds, manualTarget) {
  for (i in seq_len(nrow(roOptionsDf))) {
    response <- dataset[[roOptionsDf$variable[i]]]
    goal     <- roOptionsDf$responseOptimizerGoal[i]
    response <- response[!is.na(response)] # runs with a missing value of this response
    lower    <- if (manualBounds) roOptionsDf$responseOptimizerLowerBound[i] else min(response)
    upper    <- if (manualBounds) roOptionsDf$responseOptimizerUpperBound[i] else max(response)
    target   <- if (manualTarget || goal == "target") roOptionsDf$responseOptimizerTarget[i]
                else if (goal == "maximize") max(response) else min(response)
    roOptionsDf$responseOptimizerLowerBound[i] <- if (goal == "minimize") NA else lower
    roOptionsDf$responseOptimizerTarget[i]     <- target
    roOptionsDf$responseOptimizerUpperBound[i] <- if (goal == "maximize") NA else upper
  }
  return(roOptionsDf)
}

# Settings for which the desirability is undefined (e.g., maximize with the lower bound above the target).
# A target outside bounds from the data is allowed and gets a footnote instead (.doeOptimizerTargetOutsideRangeNotes).
.doeOptimizerSettingsErrors <- function(roOptionsDf, manualBounds) {
  fmt    <- .doeFormatOptimizerValue
  errors <- character(0)
  for (i in seq_len(nrow(roOptionsDf))) {
    response <- roOptionsDf$variable[i]
    lb       <- roOptionsDf$responseOptimizerLowerBound[i]
    target   <- roOptionsDf$responseOptimizerTarget[i]
    ub       <- roOptionsDf$responseOptimizerUpperBound[i]
    errors <- c(errors, switch(roOptionsDf$responseOptimizerGoal[i],
      "maximize" = if (lb > target) gettextf("%1$s: the lower bound (%2$s) is above the target (%3$s).", response, fmt(lb), fmt(target)),
      "minimize" = if (target > ub) gettextf("%1$s: the target (%2$s) is above the upper bound (%3$s).", response, fmt(target), fmt(ub)),
      "target"   = if (lb > ub) gettextf("%1$s: the lower bound (%2$s) is above the upper bound (%3$s).", response, fmt(lb), fmt(ub))
                   else if (manualBounds && (target < lb || target > ub)) gettextf("%1$s: the target (%2$s) is outside the bounds (%3$s to %4$s).", response, fmt(target), fmt(lb), fmt(ub))
    ))
  }
  return(errors)
}

# Goal target with the target outside bounds taken from the data: allowed, as the optimizer still moves towards the target.
.doeOptimizerTargetOutsideRangeNotes <- function(roOptionsDf, manualBounds) {
  if (manualBounds)
    return(character(0))
  outside <- roOptionsDf$responseOptimizerGoal == "target" &
    (roOptionsDf$responseOptimizerTarget < roOptionsDf$responseOptimizerLowerBound |
       roOptionsDf$responseOptimizerTarget > roOptionsDf$responseOptimizerUpperBound)
  gettextf("The target of %1$s is outside its observed range (%2$s to %3$s), so predictions beyond that range have desirability 0. Set the bounds manually to allow them.",
           roOptionsDf$variable[outside],
           .doeFormatOptimizerValue(roOptionsDf$responseOptimizerLowerBound[outside]),
           .doeFormatOptimizerValue(roOptionsDf$responseOptimizerUpperBound[outside]))
}

# A single number typed in a text field. A comma is read as the decimal mark when the text has no period ("1,5" is 1.5).
# NA when the text is empty or not a single finite number.
.doeParseNumber <- function(text) {
  text <- trimws(as.character(unlist(text)))
  if (length(text) != 1 || is.na(text) || text == "")
    return(NA_real_)
  if (!grepl(".", text, fixed = TRUE))
    text <- sub(",", ".", text, fixed = TRUE)
  value <- suppressWarnings(as.numeric(text))
  if (is.finite(value)) value else NA_real_
}

# Whether a number typed with a decimal comma looks like one with thousands separators (1,000 or -12,500): the comma is then
# ambiguous. A leading 0 (0,125) or a number of decimals other than three (1,25) is not ambiguous.
.doeThousandsLike <- function(text) {
  grepl("^[-+]?[1-9][0-9]{0,2}(,[0-9]{3})+$", trimws(text))
}

# A list of numbers typed in a text field: separated by semicolons when the text has one (then a comma is a decimal mark,
# "1,5; 2" is 1.5 and 2), otherwise by commas ("1.5, 2"); spaces also separate. numeric(0) for an empty text, NULL when an
# entry is not a number.
.doeParseNumberList <- function(text) {
  text <- trimws(as.character(unlist(text)))
  if (length(text) != 1 || is.na(text) || text == "")
    return(numeric(0))
  separator <- if (grepl(";", text, fixed = TRUE)) "[;[:space:]]+" else "[,[:space:]]+"
  entries   <- strsplit(text, separator)[[1]]
  entries   <- entries[entries != ""]
  values    <- vapply(entries, .doeParseNumber, numeric(1), USE.NAMES = FALSE)
  if (anyNA(values)) NULL else values
}

# Region of the continuous factors that the optimizer searches: per factor the entered lower and upper bound, or the observed
# minimum or maximum of the factor where a bound is empty (factors without an entry: the observed range). A factor with equal
# bounds is held fixed at that value. restricted: whether any bound was entered; outside: factors whose bounds lie outside the
# observed range (allowed, the optimizer then extrapolates); errors: entries that are not numbers or a lower above an upper bound.
.doeOptimizerSearchRegion <- function(entries, dataset, continuousPredictors) {
  continuousPredictors <- unlist(continuousPredictors)
  continuousPredictors <- continuousPredictors[continuousPredictors != ""]
  observedMin <- vapply(continuousPredictors, function(factor) min(dataset[[factor]]), numeric(1))
  observedMax <- vapply(continuousPredictors, function(factor) max(dataset[[factor]]), numeric(1))
  lower       <- observedMin
  upper       <- observedMax
  enteredLower <- enteredUpper <- stats::setNames(rep(FALSE, length(continuousPredictors)), continuousPredictors)
  errors       <- character(0)
  for (entry in entries) {
    factor <- as.character(entry[["variable"]])
    if (!factor %in% continuousPredictors)
      next
    for (side in c("lower", "upper")) {
      text  <- trimws(as.character(entry[[if (side == "lower") "lowerSearchBound" else "upperSearchBound"]]))
      if (text == "")
        next
      if (.doeThousandsLike(text)) {
        errors <- c(errors, if (side == "lower")
          gettextf("Search region of %1$s: the lower bound '%2$s' is ambiguous, because its comma can be a decimal mark or a thousands separator. Thousands separators are not allowed: enter the number without one (e.g., 1000), or with a period as the decimal mark (e.g., 1.000).", factor, text)
          else gettextf("Search region of %1$s: the upper bound '%2$s' is ambiguous, because its comma can be a decimal mark or a thousands separator. Thousands separators are not allowed: enter the number without one (e.g., 1000), or with a period as the decimal mark (e.g., 1.000).", factor, text))
        next
      }
      value <- .doeParseNumber(text)
      if (is.na(value)) {
        errors <- c(errors, if (side == "lower")
          gettextf("Search region of %1$s: the lower bound '%2$s' is not a number.", factor, text)
          else gettextf("Search region of %1$s: the upper bound '%2$s' is not a number.", factor, text))
        next
      }
      if (side == "lower") {
        lower[[factor]]        <- value
        enteredLower[[factor]] <- TRUE
      } else {
        upper[[factor]]        <- value
        enteredUpper[[factor]] <- TRUE
      }
    }
  }
  reversed <- continuousPredictors[lower > upper]
  for (factor in reversed)
    errors <- c(errors, gettextf("Search region of %1$s: the lower bound (%2$s) is above the upper bound (%3$s).",
                                 factor, .doeFormatOptimizerValue(lower[[factor]]), .doeFormatOptimizerValue(upper[[factor]])))
  if (any(!(enteredLower & enteredUpper)[reversed]))
    errors <- c(errors, gettext("An empty search bound is the observed minimum or maximum of the factor."))
  entered <- enteredLower | enteredUpper
  list(lower = lower, upper = upper, entered = entered, restricted = any(entered), fixed = lower == upper & entered,
       outside = continuousPredictors[lower < observedMin | upper > observedMax], errors = errors)
}

# Footnote of the solution table that states the restricted search region
.doeSearchRegionNote <- function(region) {
  factors <- names(region[["lower"]])
  parts   <- vapply(factors, function(factor) {
    if (region[["fixed"]][[factor]])
      gettextf("%1$s fixed at %2$s", factor, .doeFormatOptimizerValue(region[["lower"]][[factor]]))
    else
      gettextf("%1$s from %2$s to %3$s", factor, .doeFormatOptimizerValue(region[["lower"]][[factor]]),
               .doeFormatOptimizerValue(region[["upper"]][[factor]]))
  }, character(1))
  gettextf("The search was restricted to this region of the continuous factors (empty bounds are the observed range): %s.",
           paste(parts, collapse = "; "))
}

# Six significant digits, never scientific: distinguishes close bounds (10.004 vs 10) and keeps 100000 readable.
.doeFormatOptimizerValue <- function(x) trimws(formatC(x, digits = 6, format = "fg"))

.addModelHeaderTerms <- function(anovaFit, fit, ssType, covariates = "", data = NULL) {
  rownames(anovaFit) <- gsub(" ", "", row.names(anovaFit), fixed = TRUE)
  rownames(anovaFit) <- unname(sapply(rownames(anovaFit), .gsubIdentityFunction)) # remove identity function around squared terms

  errorDf <- anovaFit$Df[nrow(anovaFit)]
  msError <- anovaFit$`Mean Sq`[nrow(anovaFit)]

  # Model and total SS come from the fit itself. Summing the term rows only works for type I SS;
  # type II/III SS do not add up to the model SS in non-orthogonal designs.
  y       <- model.response(model.frame(fit))
  totalSS <- sum((y - mean(y))^2)
  modelSS <- totalSS - sum(residuals(fit)^2)
  # df from the fit rank: term df can be 0 when coding makes terms aliased, so their sum would be too small
  modelDf <- fit$rank - attr(terms(fit), "intercept")
  modelRow <- .doeAnovaRow(modelSS, modelDf, msError, errorDf, colnames(anovaFit), "Model")

  # calculate total row
  totalRow <- data.frame(df = length(y) - 1, ss = totalSS, ms = NA, f = NA, p = NA)
  colnames(totalRow) <- colnames(anovaFit)
  rownames(totalRow) <- "Total"

  # SS of a group of term rows (e.g., all linear terms), tested jointly
  groupRow <- function(rowIndices, label) {
    group <- .doeAnovaGroupSumOfSquares(anovaFit, rowIndices, fit, ssType)
    .doeAnovaRow(group[["ss"]], group[["df"]], msError, errorDf, colnames(anovaFit), label)
  }

  # calculate block row
  blockTermIndex <- which(rownames(anovaFit) == "Block")
  if (length(blockTermIndex) > 0) {
    anovaFitBlock <- anovaFit[blockTermIndex,]
    rownames(anovaFitBlock) <- sprintf("\u00A0 %s", rownames(anovaFitBlock)) # single indent
  }

  # calculate covariate row
  covariateTermIndices <- which(rownames(anovaFit) %in% covariates)
  if (length(covariateTermIndices) > 0) {
    anovaFitCovariate <- anovaFit[covariateTermIndices,]
    rownames(anovaFitCovariate) <- sprintf("\u00A0 \u00A0 %s", rownames(anovaFitCovariate)) # double indent
    covariateRow <- groupRow(covariateTermIndices, sprintf("\u00A0 %s", "Covariates"))
  }

  # calculate linear row and get all linear terms
  linearTermIndices <- which(!grepl("\\^2|:", rownames(anovaFit[-nrow(anovaFit),])) &
                               rownames(anovaFit[-nrow(anovaFit),]) != "Block" &
                               !rownames(anovaFit[-nrow(anovaFit),]) %in% covariates)  # all terms without squared symbol or colon or residuals or Block or covariates
  anovaFitLinear <- anovaFit[linearTermIndices,]
  rownames(anovaFitLinear) <- sprintf("\u00A0 \u00A0 %s", rownames(anovaFitLinear)) # double indent
  linearRow <- groupRow(linearTermIndices, sprintf("\u00A0 %s", "Linear terms"))

  # calculate squared row and get all squared terms
  squaredTermIndices <- which(grepl("\\^2$", rownames(anovaFit)))
  if (length(squaredTermIndices) > 0) {
    anovaFitSquared <- anovaFit[squaredTermIndices,]
    rownames(anovaFitSquared) <- sprintf("\u00A0 \u00A0 %s", rownames(anovaFitSquared)) # double indent
    squaredRow <- groupRow(squaredTermIndices, sprintf("\u00A0 %s", "Squared terms"))
  }

  # calculate interaction row and get all interaction terms
  interactionTermIndices <- which(grepl(":", rownames(anovaFit)))
  if (length(interactionTermIndices) > 0) {
    anovaFitInteraction <- anovaFit[interactionTermIndices, ]
    rownames(anovaFitInteraction) <- sprintf("\u00A0 \u00A0 %s", rownames(anovaFitInteraction)) # double indent
    interactionRow <- groupRow(interactionTermIndices, sprintf("\u00A0 %s", "Interaction terms"))
  }

  # Model error row, split into lack of fit and pure error when runs are replicated
  errorRow <- anovaFit[nrow(anovaFit),]
  rownames(errorRow) <- "Error"
  errorRow <- rbind(errorRow, .doeAnovaLackOfFitRows(fit, colnames(anovaFit), data))

  newAnovaFit <- modelRow
  if (length(blockTermIndex) > 0)
    newAnovaFit <- rbind(newAnovaFit, anovaFitBlock)
  if (length(covariateTermIndices) > 0)
    newAnovaFit <- rbind(newAnovaFit, covariateRow, anovaFitCovariate)
  newAnovaFit <- rbind(newAnovaFit, linearRow, anovaFitLinear)
  if (length(squaredTermIndices > 0))
    newAnovaFit <- rbind(newAnovaFit, squaredRow, anovaFitSquared)
  if (length(interactionTermIndices > 0))
    newAnovaFit <- rbind(newAnovaFit, interactionRow, anovaFitInteraction)
  newAnovaFit <- rbind(newAnovaFit, errorRow, totalRow)

  return(newAnovaFit)
}

.doeAnovaRow <- function(ss, df, msError, errorDf, colNames, label) {
  ms   <- if (df != 0) ss / df else NA
  fVal <- if (!is.na(ms) && isTRUE(msError > 0)) ms / msError else NA
  pVal <- if (!is.na(fVal)) pf(fVal, df, errorDf, lower.tail = FALSE) else NA
  row  <- data.frame(df = df, ss = ss, ms = ms, f = fVal, p = pVal)
  colnames(row) <- colNames
  rownames(row) <- label
  return(row)
}

# Joint SS and df for a group of ANOVA term rows. Type I: sums of the sequential SS and df (these add up correctly).
# Type II/III: extra SS from dropping all terms of the group at once, mirroring car::Anova for single terms;
# df is the rank difference of the two compared models, so aliased columns are not counted.
.doeAnovaGroupSumOfSquares <- function(anovaFit, rowIndices, fit, ssType) {
  if (length(rowIndices) == 0)
    return(list(ss = 0, df = 0))
  if (ssType == "type1")
    return(list(ss = sum(anovaFit$`Sum Sq`[rowIndices]), df = sum(anovaFit$Df[rowIndices])))

  termLabels      <- attr(terms(fit), "term.labels")
  cleanTermLabels <- unname(sapply(gsub(" ", "", termLabels, fixed = TRUE), .gsubIdentityFunction))
  groupTerms      <- match(rownames(anovaFit)[rowIndices], cleanTermLabels)
  if (anyNA(groupTerms))
    return(list(ss = NA, df = sum(anovaFit$Df[rowIndices])))

  modelMatrix <- model.matrix(fit)
  termAssign  <- attr(modelMatrix, "assign")
  y           <- model.response(model.frame(fit))
  reducedFit <- function(dropTerms) {
    keep    <- !(termAssign %in% dropTerms)
    lmFit   <- lm.fit(modelMatrix[, keep, drop = FALSE], y)
    list(rss = sum(lmFit$residuals^2), rank = lmFit$rank)
  }
  groupTest <- function(smaller, larger)
    list(ss = smaller[["rss"]] - larger[["rss"]], df = larger[["rank"]] - smaller[["rank"]])

  if (ssType == "type3")
    return(groupTest(reducedFit(groupTerms), reducedFit(integer(0))))

  # type II: adjust for all terms except the group and its higher-order relatives (terms containing a group term)
  factors    <- attr(terms(fit), "factors") > 0
  contains   <- function(outer, inner) all(!(factors[, inner] & !factors[, outer]))
  otherTerms <- setdiff(seq_along(termLabels), groupTerms)
  relatives  <- otherTerms[vapply(otherTerms, function(j) any(vapply(groupTerms, function(i) contains(j, i), logical(1))), logical(1))]
  return(groupTest(reducedFit(c(groupTerms, relatives)), reducedFit(relatives)))
}

# Model terms with aliased columns (NA coefficients): "full" when all columns of the term are aliased, "partial" when
# only some are (the term keeps its estimable columns, with fewer df).
.doeAliasedTerms <- function(fit) {
  termLabels <- attr(stats::terms(fit), "term.labels")
  aliased    <- is.na(stats::coef(fit))
  nColumns   <- vapply(seq_along(termLabels), function(j) sum(fit[["assign"]] == j), numeric(1))
  nAliased   <- vapply(seq_along(termLabels), function(j) sum(aliased[fit[["assign"]] == j]), numeric(1))
  list(full    = termLabels[nColumns > 0 & nAliased == nColumns],
       partial = termLabels[nAliased > 0 & nAliased < nColumns])
}

# For each removed term, the other terms of the model its columns are aliased with (linear combinations of their columns; the
# intercept counts as "the intercept"), as a text ("" if none is found). Needs the fit of the full model, in coded units, so that
# the columns of the removed terms are not also combinations of the lower-order terms through the factor locations.
# The weights are computed on the model matrix with columns scaled to unit length, so that a partner is found whatever
# its units (covariates are not coded); stats::alias() drops weights below 1e-6 in absolute terms.
.doeAliasedWith <- function(fit, removedTerms) {
  if (length(removedTerms) == 0)
    return(character(0))
  complete <- tryCatch(.doeCompleteAliasWeights(fit), error = function(e) NULL)
  if (is.null(complete))
    return(rep("", length(removedTerms)))
  termOfCoefficient <- stats::setNames(c(NA, attr(stats::terms(fit), "term.labels"))[fit[["assign"]] + 1], names(stats::coef(fit))) # intercept: NA
  vapply(removedTerms, function(term) {
    rows         <- intersect(names(termOfCoefficient)[which(termOfCoefficient == term)], rownames(complete))
    partners     <- colnames(complete)[colSums(abs(complete[rows, , drop = FALSE]) > 1e-6) > 0] # ignores rounding noise
    partnerTerms <- unique(termOfCoefficient[partners])
    paste(c(.doeFormatTermLabels(partnerTerms[!is.na(partnerTerms)]), if (anyNA(partnerTerms)) gettext("the intercept")), collapse = ", ")
  }, character(1), USE.NAMES = FALSE)
}

# Weights of the aliased columns (rows) on the estimable columns (columns) of the model matrix, as in stats::alias(fit)$Complete,
# but with all columns scaled to unit length, so the weights do not depend on the units of the columns.
.doeCompleteAliasWeights <- function(fit) {
  modelMatrix <- stats::model.matrix(fit)
  aliased     <- is.na(stats::coef(fit))
  if (!any(aliased))
    return(NULL)
  # Scale by the largest entry first so squaring cannot overflow or underflow the column norm.
  columnMaxima <- apply(abs(modelMatrix), 2, max)
  columnMaxima[columnMaxima == 0] <- 1
  scaled  <- sweep(modelMatrix, 2, columnMaxima, "/")
  scaled  <- sweep(scaled, 2, pmax(1, sqrt(colSums(scaled^2))), "/")
  weights <- qr.coef(qr(scaled[, !aliased, drop = FALSE]), scaled[, aliased, drop = FALSE])
  weights[is.na(weights)] <- 0
  t(weights)
}

.doeFormatTermLabels <- function(termLabels) {
  if (length(termLabels) == 0)
    return(character(0))
  gsubInteractionSymbol(unname(vapply(gsub(" ", "", termLabels, fixed = TRUE), .gsubIdentityFunction, character(1))))
}

# Discrete factors with a level whose runs are exactly the runs of a level of another of these factors, e.g., center
# points entered as a level of each factor. The columns of these levels are aliased with each other.
.doeFactorsWithSharedLevels <- function(dataset, factorVars) {
  levelRuns <- lapply(stats::setNames(factorVars, factorVars), function(v) {
    x <- as.character(dataset[[v]])
    lapply(unique(x), function(level) which(x == level))
  })
  shared <- vapply(factorVars, function(v) {
    otherRuns <- unlist(levelRuns[setdiff(factorVars, v)], recursive = FALSE)
    any(vapply(levelRuns[[v]], function(runs) any(vapply(otherRuns, identical, logical(1), runs)), logical(1)))
  }, logical(1))
  factorVars[shared]
}

# Alias notes of a fit for the table footnotes: terms removed from the model (all their columns aliased), terms of
# the fit with all or some columns aliased (possible in coded units only, or after removal), and discrete factors of
# the model whose levels share runs.
.doeAliasNotes <- function(fit, removedTerms, dataset, multiLevelVars, removedTermsAliasedWith) {
  aliased   <- .doeAliasedTerms(fit)
  modelVars <- all.vars(stats::delete.response(stats::terms(fit)))
  list(
    removedTerms            = .doeFormatTermLabels(removedTerms),
    removedTermsAliasedWith = removedTermsAliasedWith,
    notEstimatedTerms       = .doeFormatTermLabels(aliased[["full"]]),
    partiallyAliasedTerms   = .doeFormatTermLabels(aliased[["partial"]]),
    sharedLevelFactors      = if (length(aliased[["partial"]]) > 0) .doeFactorsWithSharedLevels(dataset, intersect(multiLevelVars, modelVars))
  )
}

# S, R², adjusted and predictive R² of a fit. A saturated fit has no error, so only R² (1) is defined.
.doeModelSummaryValues <- function(fit, fitSummary) {
  if (fit[["df.residual"]] == 0)
    return(list(s = NA, rsq = 1, adjrsq = NA, predrsq = NA))
  list(s       = fitSummary[["sigma"]],
       rsq     = fitSummary[["r.squared"]],
       adjrsq  = fitSummary[["adj.r.squared"]], # shown when negative: the model explains less than its terms cost
       predrsq = .pred_r_squared(fit))
}

# Model matrix columns scaled to length 1 (all-zero columns are kept as they are), so that rank and null space
# decisions do not depend on the units of the predictors
.doeColumnScales <- function(x) {
  norms <- sqrt(colSums(x^2))
  replace(norms, norms == 0, 1)
}

# Null space of the model matrix of a fit with aliased (NA) coefficients, on columns scaled by .doeColumnScales: an
# orthonormal basis and the column scales; NULL without aliasing. A linear combination of the coefficients, such as a
# prediction, has a unique estimate (does not depend on which aliased columns lm() left out) only when it lies in the
# row space of the model matrix, i.e. when (scaled) it is orthogonal to this null space.
.doeNullSpace <- function(fit) {
  modelMatrix <- stats::model.matrix(fit)
  if (fit[["rank"]] == ncol(modelMatrix))
    return(NULL)
  scales <- .doeColumnScales(modelMatrix)
  basis  <- svd(sweep(modelMatrix, 2, scales, "/"), nu = 0, nv = ncol(modelMatrix))[["v"]][, -seq_len(fit[["rank"]]), drop = FALSE]
  list(basis = basis, scales = scales)
}

# Null space of a fit, stored on the fit by .doeAnalysisMakeState so that the optimizer does not recompute it
.doeFitNullSpace <- function(fit) {
  if ("nullSpace" %in% names(fit)) fit[["nullSpace"]][["value"]] else .doeNullSpace(fit)
}

# Whether each row of x (rows of the model matrix of the fit, over all its columns including the aliased ones) has a
# unique estimate: the part of the scaled row in the null space is negligible relative to the row
.doeEstimable <- function(fit, x) {
  nullSpace <- .doeFitNullSpace(fit)
  if (is.null(nullSpace))
    return(rep(TRUE, nrow(x)))
  scaled <- sweep(x, 2, nullSpace[["scales"]], "/")
  sqrt(rowSums((scaled %*% nullSpace[["basis"]])^2)) <= 1e-7 * sqrt(rowSums(scaled^2))
}

# Whether two model matrices (same rows) span the same column space, i.e. are the same model whatever the response
.doeSameColumnSpace <- function(x1, x2) {
  rank <- function(x) qr(sweep(x, 2, .doeColumnScales(x), "/"), tol = 1e-7)[["rank"]]
  rank1 <- rank(x1)
  rank1 == rank(x2) && rank(cbind(x1, x2)) == rank1
}

# Whether each coefficient of the fit has a unique estimate; FALSE for the aliased (NA) coefficients
.doeEstimableCoefficients <- function(fit) {
  .doeEstimable(fit, diag(length(stats::coef(fit))))
}

# Whether the contour or surface plot of a pair of variables has a unique prediction everywhere. Like rsm::contour.lm,
# the other numeric variables are held at their mean and the predictions are averaged over the levels of the factors.
.doeContourEstimable <- function(fit, dataset, variablePair, nPoints = 5) {
  if (is.null(.doeFitNullSpace(fit)))
    return(TRUE)
  modelTerms <- stats::delete.response(stats::terms(fit))
  slice      <- lapply(stats::setNames(nm = all.vars(modelTerms)), function(v) {
    x <- dataset[[v]]
    if (v %in% variablePair) seq(min(x), max(x), length.out = nPoints) else if (is.factor(x)) factor(levels(x), levels = levels(x)) else mean(x)
  })
  newdata <- do.call(expand.grid, slice)
  x       <- stats::model.matrix(modelTerms, stats::model.frame(modelTerms, newdata, xlev = fit[["xlevels"]]),
                                 contrasts.arg = fit[["contrasts"]])
  x       <- rowsum(x, interaction(newdata[variablePair], drop = TRUE)) # sum over the factor levels (estimable as the average)
  all(.doeEstimable(fit, x))
}

.gsubIdentityFunction <- function(term) {
  splitTerm <- unlist(strsplit(term, "")) # split into individual letters
  if (all(splitTerm[c(1,2, length(splitTerm))] == c("I", "(", ")"))) {
    cleanTerm <- paste0(splitTerm[-c(1,2, length(splitTerm))], collapse = "") # remove the first two and the last element
    return(cleanTerm)
  } else {
    return(term)
  }
}

# Factorial effect: change in mean response from the -1 to the +1 setting of a term, i.e., 2 * coefficient.
# Holds for main effects and interactions of any order, as long as the predictors are on a -1/+1 scale
# (coded numeric predictors or 2-level factors with sum-to-zero contrasts).
# NA for the intercept, squared terms, terms with a factor of more than 2 levels, and terms with excluded variables (blocks, covariates).
.doeCoefficientEffects <- function(regressionFit, excludeVars = character(0)) {
  termFactors <- attr(stats::terms(regressionFit), "factors") # variables x terms
  if (length(termFactors) == 0) # intercept-only model
    return(rep(NA_real_, length(stats::coef(regressionFit))))
  modelFrame  <- regressionFit[["model"]]
  noEffectVar <- vapply(rownames(termFactors), function(v) {
    x <- modelFrame[[v]]
    (is.factor(x) && nlevels(x) > 2) || grepl("^I\\(.*\\^2\\)$", v) || v %in% excludeVars
  }, logical(1))
  noEffectTerm <- colSums(termFactors[noEffectVar, , drop = FALSE]) > 0
  termIndex    <- regressionFit[["assign"]] # maps each coefficient to its term, 0 = intercept

  effects <- 2 * unname(stats::coef(regressionFit))
  effects[termIndex == 0] <- NA
  effects[termIndex > 0][noEffectTerm[termIndex[termIndex > 0]]] <- NA
  return(effects)
}

# Standard error of each effect (2 * standard error of the coefficient), aligned with .doeCoefficientEffects().
# NA where no effect is defined, and for all terms when the model has no error degrees of freedom.
.doeEffectStandardErrors <- function(regressionFit, effects) {
  coefs     <- stats::coef(regressionFit)
  se        <- rep(NA_real_, length(coefs))
  if (length(coefs) != length(effects)) # effects of mismatched terms are not shown either
    return(rep(NA_real_, length(effects)))
  if (regressionFit[["df.residual"]] > 0)
    se[!is.na(coefs)] <- summary(regressionFit)[["coefficients"]][, "Std. Error"]
  se        <- 2 * se
  se[is.na(effects)] <- NA
  return(se)
}

# Lower and upper confidence limits for estimates with t-based standard errors; NA without error degrees of freedom.
.doeConfidenceLimits <- function(estimates, se, df, level) {
  tCrit <- if (isTRUE(df > 0)) stats::qt((1 + level) / 2, df) else NA_real_
  list(lower = estimates - tCrit * se, upper = estimates + tCrit * se)
}

# Lack of fit and pure error rows that split the error of an ANOVA table. Pure error is the variation between runs
# with identical settings of all variables in the model (replicates, e.g. center points). NULL when there is no
# pure error or no lack of fit to test (no replicates, or one model coefficient per distinct setting).
# The runs are grouped on the variables in `data` (the data the model was fitted on), not on the model frame columns:
# with I(A^2) but not A in the model, the runs at A = -1 and A = +1 are distinct settings, not replicates.
# Without `data`, the runs are grouped on the model frame columns, which are the variables when no term transforms them.
.doeAnovaLackOfFitRows <- function(fit, colNames, data = NULL) {
  modelFrame  <- stats::model.frame(fit)
  y           <- stats::model.response(modelFrame)
  runData     <- if (is.null(data)) {
    modelFrame[-1]
  } else {
    data[rownames(modelFrame), all.vars(stats::delete.response(stats::terms(fit))), drop = FALSE] # rows the model was fitted on
  }
  if (ncol(runData) == 0) # intercept-only model
    return(NULL)
  settings    <- do.call(paste, c(lapply(runData, as.character), sep = "\r"))
  pureErrorDf <- length(y) - length(unique(settings))
  lackOfFitDf <- fit[["df.residual"]] - pureErrorDf
  if (pureErrorDf == 0 || lackOfFitDf <= 0)
    return(NULL)

  pureErrorSS <- sum((y - stats::ave(y, settings))^2)
  lackOfFitSS <- max(0, sum(stats::residuals(fit)^2) - pureErrorSS) # max(): guard against rounding below zero
  pureErrorMS <- pureErrorSS / pureErrorDf

  lackOfFitRow <- .doeAnovaRow(lackOfFitSS, lackOfFitDf, pureErrorMS, pureErrorDf, colNames, sprintf("\u00A0 %s", gettext("Lack of fit")))
  pureErrorRow <- data.frame(df = pureErrorDf, ss = pureErrorSS, ms = pureErrorMS, f = NA, p = NA)
  colnames(pureErrorRow) <- colNames
  rownames(pureErrorRow) <- sprintf("\u00A0 %s", gettext("Pure error"))
  return(rbind(lackOfFitRow, pureErrorRow))
}

.createHighestOrderInteractionFormula <- function(dependentVariable, independentVariables, interactionOrder) {
  # Create a formula string with main effects
  formulaStr <- paste(independentVariables, collapse = " + ")

  # Add interaction terms up to the specified order
  if (interactionOrder > 1 & length(independentVariables) > 1) {
    for (i in 2:interactionOrder) {
      interactions <- combn(independentVariables, i, simplify = FALSE)
      interaction_terms <- sapply(interactions, function(x) paste(x, collapse = ":"))
      formulaStr <- paste(formulaStr, "+", paste(interaction_terms, collapse = " + "))
    }
  }

  # Construct and return the formula
  return(paste(dependentVariable, "~", formulaStr))
}

.doeAnalysisSummaryTable <- function(jaspResults, dependent, options, ready, coded) {
  for (dep in dependent) {
    if (!is.null(jaspResults[[dep]][["tableSummary"]])) {
      return()
    }
    tb <- createJaspTable(gettext("Model Summary"))
    tb$addColumnInfo(name = "s", title = "S", type = "number")
    tb$addColumnInfo(name = "rsq", title = "R\u00B2", type = "number")
    tb$addColumnInfo(name = "adjrsq", title = gettextf("Adjusted %s", "R\u00B2"), type = "number")
    tb$addColumnInfo(name = "predrsq", title = gettextf("Predictive %s", "R\u00B2"), type = "number")
    tb$dependOn(options = .doeAnalysisBaseDependencies())
    tb$position <- 1
    jaspResults[[dep]][["tableSummary"]] <- tb
    if (!ready || is.null(jaspResults[[dep]][["doeResult"]]) || jaspResults[[dep]]$getError()) {
      next
    }
    result <- if (coded) jaspResults[[dep]][["doeResultCoded"]]$object[["regression"]] else jaspResults[[dep]][["doeResult"]]$object[["regression"]]
    row <- data.frame(
      s = result[["s"]], rsq = result[["rsq"]], adjrsq = result[["adjrsq"]], predrsq = result[["predrsq"]]
    )
    tb$addRows(row)
    .doeAddAliasFootnotes(tb, result[["aliasNotes"]])
    .doeAddRunsLeftOutFootnotes(tb, result[["runsLeftOut"]], dep)
  }
}

.doeAddAliasFootnotes <- function(table, aliasNotes) {
  if (length(aliasNotes[["removedTerms"]]) > 0) {
    removed <- ifelse(aliasNotes[["removedTermsAliasedWith"]] == "", aliasNotes[["removedTerms"]],
                      vapply(seq_along(aliasNotes[["removedTerms"]]), function(i)
                        gettextf("%1$s (aliased with %2$s)", aliasNotes[["removedTerms"]][i], aliasNotes[["removedTermsAliasedWith"]][i]), ""))
    table$addFootnote(gettextf("The following aliased terms were removed; their effects are assumed to be zero: %s.", paste(removed, collapse = ", ")))
  }
  if (length(aliasNotes[["notEstimatedTerms"]]) > 0)
    table$addFootnote(gettextf("The following terms are aliased and were not estimated: %s.", paste(aliasNotes[["notEstimatedTerms"]], collapse = ", ")))
  if (length(aliasNotes[["partiallyAliasedTerms"]]) > 0)
    table$addFootnote(gettextf("Some contrasts of the following terms are aliased and were not estimated: %s.",
                               paste(aliasNotes[["partiallyAliasedTerms"]], collapse = ", ")))
  if (length(aliasNotes[["sharedLevelFactors"]]) > 0)
    table$addFootnote(gettextf("Each of these factors has a level that only occurs in the same runs as a level of another of these factors (e.g., center points entered as a factor level): %s. To estimate one effect per factor, enter these factors as continuous predictors.",
                               paste(aliasNotes[["sharedLevelFactors"]], collapse = ", ")))
}

.doeAnalysisAnovaTable <- function(jaspResults, dependent, options, ready, coded) {
  for (dep in dependent) {
    if (!is.null(jaspResults[[dep]][["tableAnova"]])) {
      next
    }

    tb <- createJaspTable(gettext("Analysis of Variance"))
    tb$addColumnInfo(name = "terms", title = gettext("Source"), type = "string")
    tb$addColumnInfo(name = "adjss", title = gettext("Sum of squares"), type = "number")
    tb$addColumnInfo(name = "df",    title = gettext("df"), type = "integer")
    tb$addColumnInfo(name = "adjms", title = gettext("Mean square"), type = "number")
    tb$addColumnInfo(name = "fval",  title = "F", type = "number")
    tb$addColumnInfo(name = "pval",  title = "p", type = "pvalue")
    tb$dependOn(options = c("curvatureTest", .doeAnalysisBaseDependencies()))
    tb$position <- 2
    jaspResults[[dep]][["tableAnova"]] <- tb
    if (!ready || is.null(jaspResults[[dep]][["doeResult"]]) || jaspResults[[dep]]$getError()) {
      next
    }
    result <- if (coded) jaspResults[[dep]][["doeResultCoded"]]$object[["anova"]] else jaspResults[[dep]][["doeResult"]]$object[["anova"]]
    rows <- data.frame(
      terms = result[["terms"]], adjss = result[["adjss"]], df = result[["df"]],
      adjms = result[["adjms"]], fval = result[["F"]], pval = result[["p"]]
    )
    tb$addRows(rows)

    ssFootnote <- if (result[["saturated"]]) {
      gettext("Type I (sequential) sums of squares, whatever type is selected: the model has no degrees of freedom for error, so there are no F-tests.")
    } else if (result[["ssTypeFallback"]]) {
      gettext("Type II sums of squares instead of the selected Type III: Type III sums of squares are not available when some coefficients are aliased.")
    } else {
      switch (result[["ssType"]],
              "type1" = gettext("Type I sums of squares."),
              "type2" = gettext("Type II sums of squares."),
              "type3" = gettext("Type III sums of squares."))
    }
    tb$addFootnote(paste(ssFootnote, result[["codingNote"]]))
    if (result[["factorialContinuous"]] && !.doeCurvatureTestShown(jaspResults[[dep]][["doeResult"]]$object, options))
      tb$addFootnote(gettext("Center-point curvature is not modeled automatically."))
    if (length(result[["omittedVars"]]) > 0 &&
        gettext("Pure error") %in% trimws(gsub("\u00a0", " ", result[["terms"]], fixed = TRUE)))
      tb$addFootnote(gettextf("Pure error assumes that omitted predictors (%s) have no effect.", paste(result[["omittedVars"]], collapse = ", ")))

  }
}

# Display non-identity coding, including the scale used by ANOVA when coefficients are shown in original units.
.doeAnalysisCodingTable <- function(jaspResults, dependent, options) {
  for (dep in dependent) {
    if (is.null(jaspResults[[dep]][["doeResult"]]) || jaspResults[[dep]]$getError())
      next
    coding <- jaspResults[[dep]][["doeResult"]]$object[["regression"]][["coding"]]
    if (is.null(coding))
      next
    coding <- coding[coding$low != "-1" | coding$high != "1", , drop = FALSE]
    if (nrow(coding) == 0)
      next
    table <- createJaspTable(gettext("Factor Coding"))
    table$position <- 2
    table$dependOn(options = .doeAnalysisBaseDependencies())
    jaspResults[[dep]][["tableCoding"]] <- table
    table$addColumnInfo(name = "factor", title = gettext("Factor"), type = "string")
    table$addColumnInfo(name = "low", title = gettext("Low (−1)"), type = "string")
    table$addColumnInfo(name = "high", title = gettext("High (+1)"), type = "string")
    table$setData(coding)
  }
}

.doeAnalysisCoefficientsTable <- function(jaspResults, dependent, options, ready, coded) {
  for (dep in dependent) {
    if (!is.null(jaspResults[[dep]][["tableCoefficients"]])) {
      return()
    }
    codedString <- ifelse(options[["codeFactors"]], gettext("Coded"), gettext("Uncoded"))
    tb <- createJaspTable(gettextf("%s Coefficients", codedString))
    if (options[["tableAlias"]])
      tb$addColumnInfo(name = "alias", title = gettext("Alias"), type = "string")
    tb$addColumnInfo(name = "terms", title = gettext("Term"), type = "string")
    showCi  <- options[["tableCoefficientsCi"]]
    ciLevel <- options[["tableCoefficientsCiLevel"]]
    tb$addColumnInfo(name = "effects", title = gettext("Effect"), type = "number")
    if (showCi) {
      effectCiTitle <- gettextf("%s%% CI for effect", 100 * ciLevel)
      tb$addColumnInfo(name = "effectsLower", title = gettext("Lower"), type = "number", overtitle = effectCiTitle)
      tb$addColumnInfo(name = "effectsUpper", title = gettext("Upper"), type = "number", overtitle = effectCiTitle)
    }
    tb$addColumnInfo(name = "coef", title = gettext("Coefficient"), type = "number")
    if (showCi) {
      coefCiTitle <- gettextf("%s%% CI for coefficient", 100 * ciLevel)
      tb$addColumnInfo(name = "coefLower", title = gettext("Lower"), type = "number", overtitle = coefCiTitle)
      tb$addColumnInfo(name = "coefUpper", title = gettext("Upper"), type = "number", overtitle = coefCiTitle)
    }
    tb$addColumnInfo(name = "se", title = gettext("Standard error"), type = "number")
    tb$addColumnInfo(name = "tval", title = "t", type = "number")
    tb$addColumnInfo(name = "pval", title = "p", type = "pvalue")
    tb$addColumnInfo(name = "vif", title = "VIF", type = "number")
    tb$dependOn(options = c("tableEquation", "tableAlias", "tableCoefficientsCi", "tableCoefficientsCiLevel", .doeAnalysisBaseDependencies()))
    tb$position <- 3
    jaspResults[[dep]][["tableCoefficients"]] <- tb
    if (!ready || is.null(jaspResults[[dep]][["doeResult"]]) || jaspResults[[dep]]$getError()) {
      next
    }
    resultRegression <- if (coded) jaspResults[[dep]][["doeResultCoded"]]$object[["regression"]] else jaspResults[[dep]][["doeResult"]]$object[["regression"]]
    result <- resultRegression[["coefficients"]]
    effectNote <- if (coded) {
      gettext("Effect = 2 \u00D7 coefficient: the change in the response when a term goes from its \u22121 to its +1 setting.")
    } else {
      gettext("Effect = 2 \u00D7 coefficient with continuous predictors in coded (\u22121/+1) units. For discrete predictors the sign follows the level shown in the Discrete Predictor Levels table, which has contrast +1; the other level has contrast \u22121.")
    }
    tb$addFootnote(paste(effectNote, gettext("Not shown for squared terms, discrete predictors with more than two levels, blocks, and covariates."),
                         if (!coded) gettext("SE, t and p refer to the uncoded coefficients.")))
    levelsWithoutRuns <- resultRegression[["levelsWithoutRuns"]]
    if (length(levelsWithoutRuns) > 0) {
      levelsText <- paste0(names(levelsWithoutRuns), " (", vapply(levelsWithoutRuns, paste, character(1), collapse = ", "), ")", collapse = "; ")
      tb$addFootnote(gettextf("Levels without runs are left out of the model: %s.", levelsText))
    }
    rows <- data.frame(
      terms = result[["terms"]], effects = result[["effects"]], coef = result[["est"]],
      se = result[["se"]], tval = result[["t"]], pval = result[["p"]], vif = result[["vif"]]
    )
    if (options[["tableAlias"]]) {
      rows["alias"] <- result[["termsAliased"]]
      if (!is.null(.doeAliasLegend(resultRegression[["factorAliases"]])))
        tb$addFootnote(.doeAliasLegend(resultRegression[["factorAliases"]]))
    }
    if (showCi) {
      effectLimits <- .doeConfidenceLimits(result[["effects"]], result[["effectsSe"]], result[["effectsDf"]], ciLevel)
      coefLimits   <- .doeConfidenceLimits(result[["est"]], result[["se"]], resultRegression[["object"]][["df.residual"]], ciLevel)
      rows[["effectsLower"]] <- effectLimits[["lower"]]
      rows[["effectsUpper"]] <- effectLimits[["upper"]]
      rows[["coefLower"]]    <- coefLimits[["lower"]]
      rows[["coefUpper"]]    <- coefLimits[["upper"]]
      if (resultRegression[["saturated"]])
        tb$addFootnote(gettext("Confidence intervals cannot be calculated: the model has no degrees of freedom for error."))
    }
    tb$addRows(rows)
    if (!all(result[["unique"]]))
      tb$addFootnote(.doeNonUniqueCoefficientsNote())
    if (isTRUE(result[["effectsOtherModel"]])) # only set for the uncoded table
      tb$addFootnote(gettext("Effects are not shown: coding the continuous predictors changes this model (e.g., an interaction or squared term without its main effects)."))
    if (anyNA(stats::coef(resultRegression[["object"]])) && any(!is.na(result[["vif"]])))
      tb$addFootnote(gettext("VIF is calculated without the aliased coefficients."))

    # coded: only discrete factors with more than 2 levels have level-specific terms that need a legend
    result2 <- if (coded) jaspResults[[dep]][["doeResultCoded"]]$object[["regression"]][["factorLevels"]] else jaspResults[[dep]][["doeResult"]]$object[["regression"]][["factorLevels"]]
    if ((length(options[["fixedFactorsFactorial"]]) > 0 | length(options[["fixedFactorsResponseSurface"]])) && (!coded || length(result2[["factorNames"]]) > 0)) {
      tb2 <- createJaspTable(gettext("Discrete Predictor Levels"))
      tb2$addColumnInfo(name = "factorName", title = gettext("Name"), type = "string")
      tb2$addColumnInfo(name = "factorLevel", title = gettext("Level"), type = "string")
      tb$dependOn(options = c("codeFactors", "codeFactorsManualTable", "codeFactorsMethod", "tableEquation", "tableAlias", .doeAnalysisBaseDependencies()))
      tb2$position <- 4
      jaspResults[[dep]][["tableCoefficientsLegend"]] <- tb2
      factorName <- if (options[["tableAlias"]]) result2[["factorNamesAliased"]] else result2[["factorNames"]]
      if (length(factorName) > 0) {
        rows2 <- data.frame(
          factorName = factorName,
          factorLevel = result2[["levels"]]
        )

        tb2$addRows(rows2)
      }
    }
  }
}

.doeAnalysisEquationTable <- function(jaspResults, dependent, options, ready, coded) {
  for (dep in dependent) {
    if (!is.null(jaspResults[[dep]][["tableEquation"]]) || !options[["tableEquation"]]) {
      return()
    }
    codedString <- ifelse(options[["codeFactors"]], gettext("Coded"), gettext("Uncoded"))
    tb <- createJaspTable(gettextf("Regression equation in %s Units", codedString))
    tb$addColumnInfo(name = "formula", title = "", type = "string")
    tb$dependOn(options = c("tableEquation", "tableAlias", .doeAnalysisBaseDependencies()))
    tb$position <- 4
    jaspResults[[dep]][["tableEquation"]] <- tb
    if (!ready || is.null(jaspResults[[dep]][["doeResult"]]) || jaspResults[[dep]]$getError()) {
      next
    }
    result <- if (coded) jaspResults[[dep]][["doeResultCoded"]]$object[["regression"]] else jaspResults[[dep]][["doeResult"]]$object[["regression"]]
    # with coefficients that are not unique, any equation would be an arbitrary one of several (same fitted values at the
    # runs, but different predictions at settings without runs), so none is shown
    if (!all(result[["coefficients"]][["unique"]])) {
      tb$addFootnote(gettext("Not shown: some contrasts of the model are aliased, so the coefficients of the equation are not unique (see the coefficients table)."))
      next
    }
    row <- data.frame(formula = if (options[["tableAlias"]]) result[["filledFormulaAliased"]] else result[["filledFormula"]])
    tb$addRows(row)
    if (options[["tableAlias"]] && !is.null(.doeAliasLegend(result[["factorAliases"]])))
      tb$addFootnote(.doeAliasLegend(result[["factorAliases"]]))
  }
}

.doeNonUniqueCoefficientsNote <- function() {
  gettext("Some contrasts of the model are aliased. Values left empty depend on which aliased contrasts are left out (e.g., on the order of the factor levels), so they are not shown.")
}

.doeNoUniqueEffectsError <- function() {
  gettext("No effects to plot: some contrasts of the model are aliased, so no effect has a unique estimate.")
}

# Error of an effect plot without effects (after leaving out blocks and covariates, which can have unique estimates):
# because of aliased contrasts, or because the model has no effect terms
.doeNoEffectsError <- function(result) {
  if (all(result[["coefficients"]][["unique"]]))
    return(gettext("There are no effects to plot."))
  return(.doeNoUniqueEffectsError())
}

.doeAnalysisStepwiseTable <- function(jaspResults, dependent, options, ready, coded, stepwiseMethod) {
  for (dep in dependent) {

    if (stepwiseMethod == "enter" || !is.null(jaspResults[[dep]][["stepwiseTable"]])) {
      return()
    }

    tb <- createJaspTable(gettext("Stepwise results"))

    tb$addColumnInfo(name = "stepNr",  title = gettext("Step"), type = "string", combine = TRUE)
    if (stepwiseMethod == "backwardPValue") {
      tb$addColumnInfo(name = "removed", title = gettext("Removed term"), type = "string")
      tb$addColumnInfo(name = "p",       title = "p", type = "pvalue")
    }
    tb$addColumnInfo(name = "AIC",     title = "AIC", type = "number")
    tb$addColumnInfo(name = "formula", title =  gettext("Formula"), type = "string")

    tb$dependOn(options = .doeAnalysisBaseDependencies())
    tb$position <- 4

    jaspResults[[dep]][["stepwiseTable"]] <- tb

    if (!ready || is.null(jaspResults[[dep]][["doeResult"]]) || jaspResults[[dep]]$getError()) {
      next
    }

    result <- jaspResults[[dep]][["doeResult"]]$object[["stepwiseResult"]]

    tb$setData(result[["stepwiseResult"]])
    if (stepwiseMethod == "backwardPValue") {
      tb$addFootnote(gettextf("Backward elimination by p-value in coded units: each step removes the term with the largest p-value (partial F-test) among the terms whose removal keeps the model hierarchical, as long as that p-value is at least %1$s. Tests and intervals do not account for model selection.",
                              format(options[["stepwiseAlphaToRemove"]])))
    } else {
      tb$addFootnote(gettext("AIC selection in coded units. Tests and intervals do not account for model selection."))
    }

    excludedVars <- result[["excludedVars"]]
    if (stepwiseMethod == "backwardPValue") {
      if (length(result[["aliasedTerms"]]) > 0)
        tb$addFootnote(sprintf(ngettext(length(result[["aliasedTerms"]]),
                                        "The following term was removed before the selection because all its columns are aliased: %1$s.",
                                        "The following terms were removed before the selection because all their columns are aliased: %1$s."),
                               paste(result[["aliasedTerms"]], collapse = ", ")))
      if (length(excludedVars) > 0)
        tb$addFootnote(sprintf(ngettext(length(excludedVars),
                                        "The following term was removed by the selection: %1$s.",
                                        "The following terms were removed by the selection: %1$s."),
                               paste(excludedVars, collapse = ", ")))
    } else if (length(excludedVars) > 0) {
      message <- sprintf(ngettext(length(excludedVars),
                                  "The following covariate was considered but not included: %1$s.",
                                  "The following covariates were considered but not included: %1$s."),
                         paste(excludedVars, collapse=", "))
      tb$addFootnote(message)
    }

    forcedMainEffects <- result[["forcedMainEffects"]]
    if (length(forcedMainEffects) > 0) {
      message <- sprintf(ngettext(length(forcedMainEffects),
                                  "The main effect %1$s was retained to respect marginality (its squared term is in the model).",
                                  "The main effects %1$s were retained to respect marginality (their squared terms are in the model)."),
                         paste(forcedMainEffects, collapse=", "))
      tb$addFootnote(message)
    }

  }
}


# Terms and values for the Pareto and normal effect plots: t-values, or the effects when the model is saturated
# (no error df), without the intercept, blocks, covariates and coefficients that are not unique (aliased contrasts)
.doeEffectPlotData <- function(result, options, blocks, covariates) {
  coefs     <- result[["coefficients"]]
  saturated <- result[["saturated"]]
  plotData  <- data.frame(value  = if (saturated) coefs[["effects"]] else result[["objectSummary"]]$coefficients[, "t value"],
                          terms  = coefs[["terms"]],
                          # decoded here: JASP decodes plot text only after the layout is made, which then has room
                          # for the much longer encoded names and squeezes the plot
                          fac    = jaspBase::decodeColNames(if (options[["tableAlias"]]) coefs[["termsAliased"]] else coefs[["terms"]]),
                          pValue = coefs[["p"]])
  plotData <- plotData[c(FALSE, coefs[["unique"]][-1]), , drop = FALSE]
  if (length(blocks) > 0 && !identical(blocks, ""))
    plotData <- plotData[!grepl(blocks, plotData$terms), , drop = FALSE]
  if (length(covariates) > 0 && !identical(covariates, ""))
    plotData <- plotData[!plotData$terms %in% unlist(covariates), , drop = FALSE]
  return(plotData)
}

# Set the effect plot and reserve extra height for its alias legend, decoded like the term labels (see .doeEffectPlotData).
.doeSetEffectPlot <- function(plot, p, result, options) {
  legend <- if (options[["tableAlias"]]) .doeAliasLegend(result[["factorAliases"]], decode = TRUE)
  if (!is.null(legend)) {
    # wrap between the entries only: the spaces around "=" are non-breaking while wrapping
    captionLines <- strwrap(gsub(" = ", "\u00A0=\u00A0", legend), width = 55)
    caption <- gsub("\u00A0", " ", paste(captionLines, collapse = "\n"))
    # Allow 24 pixels per 13-point caption line, including spacing, to preserve the plotting area.
    plot$height <- plot$height + 24 * length(captionLines)
    p <- p + ggplot2::labs(caption = caption) +
      ggplot2::theme(plot.caption = ggplot2::element_text(hjust = 0, size = 13))
  }
  plot$plotObject <- p
}

# Lenth's (1989) pseudo standard error (PSE) and margin of error (ME) of the effects of an unreplicated two-level design,
# with m / 3 degrees of freedom for m effects. NULL when it cannot be computed: no effects, or PSE = 0 (a PSE up to
# zeroTolerance, the rounding error of the effects, counts as 0).
.doeLenthMarginOfError <- function(effects, zeroTolerance = 0, alpha = 0.05) {
  absEffects <- abs(effects)
  if (length(absEffects) == 0)
    return(NULL)
  s0  <- 1.5 * stats::median(absEffects)
  pse <- 1.5 * stats::median(absEffects[absEffects < 2.5 * s0])
  if (!is.finite(pse) || pse <= zeroTolerance)
    return(NULL)
  df <- length(absEffects) / 3
  return(list(pse = pse, df = df, me = stats::qt(1 - alpha / 2, df) * pse))
}

# Lenth's method for the effect plots of a saturated model. Like Minitab, only for two-level factorial terms (Minitab
# draws no effect plots for saturated response surface or general full factorial models). Returns the PSE and ME, or an
# error message.
.doeLenthEffects <- function(result, plotData) {
  if (isTRUE(result[["coefficients"]][["effectsOtherModel"]])) # only set for the uncoded fit
    return(gettext("The model is saturated (no error degrees of freedom) and its effects are not available in uncoded units, because coding changes the model."))
  if (anyNA(plotData$value))
    return(gettext("The model is saturated (no error degrees of freedom). Lenth's method for assessing its effects applies to two-level factorial terms only, but the model has squared terms or terms of discrete factors with more than two levels."))
  fit <- result[["object"]]
  effectColumns <- which(!is.na(result[["coefficients"]][["effects"]]) & result[["coefficients"]][["unique"]])
  x <- stats::model.matrix(fit)[, !is.na(stats::coef(fit)), drop = FALSE][, effectColumns, drop = FALSE]
  covariance <- result[["objectSummary"]][["cov.unscaled"]][effectColumns, effectColumns, drop = FALSE]
  variances <- diag(covariance)
  if (any(abs(abs(x) - 1) > 1e-7) ||
      any(abs(variances - mean(variances)) > 1e-7 * max(variances)) ||
      any(abs(stats::cov2cor(covariance) - diag(ncol(covariance))) > 1e-7))
    return(gettext("Lenth's method requires orthogonal two-level effects with equal precision."))
  # rounding error of the effects is of the order of n * eps * max|y|; a PSE below 100 times that counts as 0
  response      <- result[["object"]][["model"]][[1]]
  zeroTolerance <- 100 * length(response) * .Machine$double.eps * max(abs(response))
  lenth <- .doeLenthMarginOfError(plotData$value, zeroTolerance)
  if (is.null(lenth))
    return(gettext("The model is saturated (no error degrees of freedom) and Lenth's pseudo standard error of its effects is zero, so the effects cannot be assessed."))
  return(lenth)
}

.doeAnalysisPlotPareto <- function(jaspResults, dependent, options, blocks, covariates, ready) {
  for (dep in dependent) {
    if (!is.null(jaspResults[[dep]][["plotPareto"]]) || !options[["plotPareto"]]) {
      return()
    }
    plot <- createJaspPlot(title = gettext("Pareto Chart of Standardized Effects (α = .05)"), width = 600, height = 400)
    plot$dependOn(options = c("plotPareto", "tableAlias", .doeAnalysisBaseDependencies()))
    plot$position <- 6
    jaspResults[[dep]][["plotPareto"]] <- plot
    if (!ready || is.null(jaspResults[[dep]][["doeResult"]]) || jaspResults[[dep]]$getError()) {
      next
    }
    result <- jaspResults[[dep]][["doeResultCoded"]]$object[["regression"]]
    if (result[["saturated"]])
      plot$title <- gettext("Pareto Chart of Effects (Lenth screening, α = .05)")
    plotData <- .doeEffectPlotData(result, options, blocks, covariates)
    if (nrow(plotData) == 0) {
      plot$setError(.doeNoEffectsError(result))
      next
    }

    if (result[["saturated"]]) {
      # no error df for t-values: absolute effects against Lenth's margin of error
      lenth <- .doeLenthEffects(result, plotData)
      if (is.character(lenth)) {
        plot$setError(lenth)
        next
      }
      crit       <- lenth[["me"]]
      critLabel  <- gettextf("ME = %s", trimws(formatC(crit, digits = 4, format = "fg"))) # effects are in response units, so significant digits
      valueLabel <- gettext("Effect")
    } else {
      crit       <- abs(qt(0.025, result[["objectSummary"]]$df[2]))
      critLabel  <- sprintf("t = %.2f", crit)
      valueLabel <- gettext("Standardized Effect")
    }

    t <- abs(plotData[["value"]])
    fac_t <- cbind.data.frame(fac = plotData[["fac"]], t)
    fac_t <- cbind(fac_t[order(fac_t$t), ], y = seq_len(length(t)))
    xBreaks <- jaspGraphs::getPrettyAxisBreaks(c(0, t, crit))
    critLabelDf <- data.frame(x = 0, y = crit, label = critLabel)
    p <- ggplot2::ggplot(data = fac_t, mapping = ggplot2::aes(y = t, x = y)) +
      ggplot2::geom_bar(stat = "identity") +
      ggplot2::geom_hline(yintercept = crit, linetype = "dashed", color = "red") +
      ggplot2::geom_label(data = critLabelDf, mapping = ggplot2::aes(x = x, y = y, label = label), col = "red", size = 5) +
      ggplot2::scale_x_continuous(name = gettext("Term"), breaks = fac_t$y, labels = fac_t$fac) +
      ggplot2::scale_y_continuous(name = valueLabel, breaks = xBreaks, limits = range(xBreaks)) +
      ggplot2::coord_flip() +
      jaspGraphs::geom_rangeframe() +
      jaspGraphs::themeJaspRaw()
    .doeSetEffectPlot(plot, p, result, options)
  }
}

.doeAnalysisPlotEffectNormalDistribution <- function(jaspResults, dependent, options, blocks, covariates, ready) {
  for (dep in dependent) {
    if (!is.null(jaspResults[[dep]][["normalEffectsPlot"]]) || !options[["normalEffectsPlot"]]) {
      return()
    }
    plot <- createJaspPlot(title = gettext("Normal Plot of Standardized Effects (α = .05)"), width = 600, height = 600)
    plot$dependOn(options = c("normalEffectsPlot", "tableAlias", .doeAnalysisBaseDependencies()))
    plot$position <- 11
    jaspResults[[dep]][["normalEffectsPlot"]] <- plot
    if (!ready || is.null(jaspResults[[dep]][["doeResult"]]) || jaspResults[[dep]]$getError()) {
      next
    }
    result <- jaspResults[[dep]][["doeResultCoded"]]$object[["regression"]]
    if (result[["saturated"]])
      plot$title <- gettext("Normal Plot of Effects (Lenth screening, α = .05)")
    tDf <- .doeEffectPlotData(result, options, blocks, covariates)
    if (nrow(tDf) == 0) {
      plot$setError(.doeNoEffectsError(result))
      next
    }

    if (result[["saturated"]]) {
      # no error df for t-values (Daniel plot): effects against N(0, PSE), significant when |effect| > Lenth's ME
      lenth <- .doeLenthEffects(result, tDf)
      if (is.character(lenth)) {
        plot$setError(lenth)
        next
      }
      referenceSd <- lenth[["pse"]]
      tDf$significant <- ifelse(abs(tDf$value) > lenth[["me"]], "S", "N")
      valueLabel <- gettext("Effect")
    } else {
      referenceSd <- 1
      tDf$significant <- ifelse(tDf$pValue < 0.05, "S", "N")
      valueLabel <- gettext("Standardized Effect")
    }

    # median rank order function
    n <- nrow(tDf)
    tDf$percentile <- (rank(tDf$value) - 0.3) / (n + 0.4)

    tDf$labelYPos <- stats::pnorm(stats::qnorm(tDf$percentile) + 0.2) # offset the label by a small amount (0.2) so it is displayed above the point
    yLabels <- c(0.1, 1, 5, seq(10, 90, 10), 95, 99, 99.9)
    yBreaks <- yLabels/100
    yLimits <- c(0.0001, 0.9999)
    xBreaks <- jaspGraphs::getPrettyAxisBreaks(c(tDf$value, -3 * referenceSd, 3 * referenceSd))
    xLimits <- range(c(tDf$value, xBreaks))

    # Reference line N(0, referenceSd), drawn only between the percent limits: far in the right tail pnorm() is exactly 1,
    # which the probit scale would draw along the top of the panel. The line is straight on the probit scale, so its end
    # points suffice; the y scale keeps them when rounding puts them just outside the limits.
    lineX  <- pmin(pmax(referenceSd * stats::qnorm(yLimits), xLimits[1]), xLimits[2])
    lineDf <- data.frame(value = lineX, percentile = stats::pnorm(lineX, sd = referenceSd))

    # Create the ggplot with probit transformation
    p <- ggplot2::ggplot(data = tDf, mapping = ggplot2::aes(x = value, y = percentile)) +
      ggplot2::geom_line(data = lineDf, linewidth = 1) +
      jaspGraphs::geom_point(mapping = ggplot2::aes(fill = significant), size = 4) +
      ggplot2::scale_y_continuous(trans = 'probit', labels = yLabels, breaks = yBreaks, name = gettext("Percent"), limits = yLimits,
                                  oob = function(x, range) x) +
      ggplot2::scale_x_continuous(name = valueLabel, breaks = xBreaks, limits = xLimits) +
      ggplot2::scale_fill_manual(values = c("S" = "darkred", "N" = "grey"), name = NULL, labels = c(gettext("Significant"), gettext("Not Significant")), breaks = c("S", "N")) +
      ggplot2::geom_label(mapping = ggplot2::aes(label = fac, y = labelYPos), size = 4) +
      jaspGraphs::themeJaspRaw() +
      jaspGraphs::geom_rangeframe() +
      ggplot2::theme(legend.position = "right")

    .doeSetEffectPlot(plot, p, result, options)
  }
}

# Backward elimination by p-value, in coded units like the AIC methods (the selection is part of the analysis, not a
# display choice). Starting from the full model, each step removes the term with the largest p-value of its partial
# F-test (the current model against the model without the term, as drop1(test = "F")) among the terms that can leave
# the model without breaking its hierarchy (no interaction or squared term that contains them remains, see
# .doeMissingLowerTerms), as long as that p-value is at least alpha. The terms in fixedTerms (blocks) are never removed.
# Terms with all their columns aliased in the full model are removed before the selection (they have no test, but
# would keep their lower-order terms in the model); they are returned with their alias partners for the alias notes.
# Returns the final formula and the stepwise result in the shape of the AIC methods, with the removed term and its p.
.doeBackwardPValueSelection <- function(formula, data, alpha, fixedTerms = character(0)) {
  response   <- deparse1(formula[[2]])
  fitTerms   <- function(termLabels)
    stats::lm(stats::reformulate(if (length(termLabels) > 0) termLabels else "1", response = response), data = data)
  showTerm   <- function(term) gsub("I\\((.*)\\^2\\)", "\\1^2", term) # I(A^2) is shown as A^2, as for the AIC methods
  showFormula <- function(fit) paste(showTerm(names(stats::coef(fit))[-1]), collapse = " + ")
  stepRow    <- function(fit, removed, p)
    data.frame(stepNr = 0, removed = removed, p = p, AIC = stats::extractAIC(fit)[2], formula = showFormula(fit))

  fullFit      <- fitTerms(attr(stats::terms(formula), "term.labels"))
  aliasedTerms <- .doeAliasedTerms(fullFit)[["full"]]
  aliasedWith  <- .doeAliasedWith(fullFit, aliasedTerms)
  fit          <- fitTerms(setdiff(attr(stats::terms(formula), "term.labels"), aliasedTerms))
  if (fit[["df.residual"]] == 0)
    stop(gettext("Backward elimination by p-value needs degrees of freedom for error, but the full model has none (it is saturated)."), call. = FALSE)

  steps <- list(stepRow(fit, "", NA_real_))
  repeat {
    termLabels <- attr(stats::terms(fit), "term.labels")
    candidates <- termLabels[!termLabels %in% fixedTerms]
    candidates <- candidates[vapply(candidates, function(term) {
      remaining <- setdiff(termLabels, term)
      length(remaining) == 0 || length(.doeMissingLowerTerms(stats::reformulate(remaining, response = response))) == 0
    }, logical(1))]
    if (length(candidates) == 0)
      break
    pValues <- vapply(candidates, function(term) stats::anova(fitTerms(setdiff(termLabels, term)), fit)[["Pr(>F)"]][2], numeric(1))
    if (all(is.na(pValues)) || max(pValues, na.rm = TRUE) < alpha)
      break
    removed <- which.max(pValues)
    fit     <- fitTerms(setdiff(termLabels, candidates[removed]))
    steps[[length(steps) + 1]] <- stepRow(fit, showTerm(candidates[removed]), unname(pValues[removed]))
  }

  stepwiseResult <- do.call(rbind, steps)
  stepwiseResult[["stepNr"]] <- seq_len(nrow(stepwiseResult))
  list(formula        = stats::formula(fit),
       aliasedTerms   = aliasedTerms,
       aliasedWith    = aliasedWith,
       stepwiseResult = list(excludedVars      = stepwiseResult[["removed"]][-1], # in the order of removal
                             stepwiseResult    = stepwiseResult,
                             forcedMainEffects = character(0),
                             aliasedTerms      = .doeFormatTermLabels(aliasedTerms)))
}

# Center-point curvature test of a two-level factorial design (Montgomery, 2020, ch. 6). Center runs have all continuous
# factors at the middle of their low and high levels (0 in coded units), whatever the levels of the discrete factors and
# blocks; factorial runs have all continuous factors at their low or high level. The test adds an indicator of the center
# runs to the model (in coded units) and tests its extra sum of squares against the error mean square of the model with
# the indicator. With a full factorial model and balanced runs, this sum of squares is the single-df contrast
# nF * nC * (mean of factorial runs - mean of center runs)^2 / (nF + nC), and the error is the pure error. The indicator
# is not part of the reported model. Returns the test, or a list with an error message when it cannot be done.
.doeCurvatureTest <- function(formula, dataCoded, continuousVars, response, tolerance = 1e-8) {
  continuousVars <- continuousVars[continuousVars != ""]
  if (length(continuousVars) == 0)
    return(list(error = gettext("The curvature test needs continuous factors: center runs are the runs with all continuous factors at the middle of their low and high levels.")))
  settings    <- as.matrix(dataCoded[continuousVars])
  isCenter    <- rowSums(abs(settings) > tolerance) == 0
  isFactorial <- rowSums(abs(abs(settings) - 1) > tolerance) == 0
  if (any(!isCenter & !isFactorial))
    return(list(error = gettext("The curvature test applies to two-level designs with center runs, but some runs have continuous factors at other settings than their low, high and middle levels (e.g., axial runs, or runs with only some factors at the middle). Analyse such designs as a response surface design, with squared terms.")))
  if (!any(isCenter))
    return(list(error = gettext("The design has no center runs (all continuous factors at the middle of their low and high levels), so curvature cannot be tested.")))

  dataCoded[["doeCenterRunIndicator"]] <- as.numeric(isCenter)
  fitWithout <- stats::lm(formula, data = dataCoded)
  fitWith    <- stats::lm(stats::update(formula, . ~ . + doeCenterRunIndicator), data = dataCoded)
  if (is.na(stats::coef(fitWith)[["doeCenterRunIndicator"]]))
    return(list(error = gettext("The center runs cannot be separated from the terms of the model (e.g., they are the only runs of a block), so curvature cannot be tested.")))

  y        <- dataCoded[[response]]
  nF       <- sum(isFactorial)
  nC       <- sum(isCenter)
  ss       <- stats::deviance(fitWithout) - stats::deviance(fitWith)
  df       <- fitWithout[["df.residual"]] - fitWith[["df.residual"]]
  dfError  <- fitWith[["df.residual"]]
  f        <- if (dfError > 0) (ss / df) / (stats::deviance(fitWith) / dfError) else NA_real_
  contrast <- nF * nC * (mean(y[isFactorial]) - mean(y[isCenter]))^2 / (nF + nC)
  list(nFactorial    = nF,
       nCenter       = nC,
       meanFactorial = mean(y[isFactorial]),
       meanCenter    = mean(y[isCenter]),
       ss            = ss,
       df            = df,
       f             = f,
       p             = if (dfError > 0) stats::pf(f, df, dfError, lower.tail = FALSE) else NA_real_,
       dfError       = dfError,
       adjusted      = abs(ss - contrast) > 1e-8 * max(1, abs(contrast)))
}

# Whether the center-point curvature test of a response is shown (and not an error), so that the ANOVA table need not
# say that curvature is not modeled
.doeCurvatureTestShown <- function(result, options) {
  options[["designType"]] == "factorialDesign" && options[["curvatureTest"]] &&
    !is.null(result[["curvature"]]) && is.null(result[["curvature"]][["error"]])
}

.doeAnalysisCurvatureTable <- function(jaspResults, dependent, options, ready) {
  if (options[["designType"]] != "factorialDesign" || !options[["curvatureTest"]])
    return()
  for (dep in dependent) {
    if (!is.null(jaspResults[[dep]][["tableCurvature"]]))
      next
    tb <- createJaspTable(gettext("Center-Point Curvature Test"))
    tb$addColumnInfo(name = "nFactorial",    title = gettext("Factorial"),      type = "integer", overtitle = gettext("Runs"))
    tb$addColumnInfo(name = "nCenter",       title = gettext("Center"),         type = "integer", overtitle = gettext("Runs"))
    tb$addColumnInfo(name = "meanFactorial", title = gettext("Factorial"),      type = "number",  overtitle = gettext("Mean"))
    tb$addColumnInfo(name = "meanCenter",    title = gettext("Center"),         type = "number",  overtitle = gettext("Mean"))
    tb$addColumnInfo(name = "ss",            title = gettext("Sum of squares"), type = "number")
    tb$addColumnInfo(name = "df",            title = gettext("df"),             type = "integer")
    tb$addColumnInfo(name = "f",             title = "F",                       type = "number")
    tb$addColumnInfo(name = "p",             title = "p",                       type = "pvalue")
    tb$dependOn(options = c("curvatureTest", .doeAnalysisBaseDependencies()))
    tb$addCitation("Montgomery, D. C. (2020). Design and Analysis of Experiments (10th ed.). Hoboken, NJ: Wiley.")
    tb$position <- 2 # positions are integers: directly after the ANOVA table, which has the same position and is created before it
    jaspResults[[dep]][["tableCurvature"]] <- tb
    if (!ready || is.null(jaspResults[[dep]][["doeResult"]]) || jaspResults[[dep]]$getError())
      next
    curvature <- jaspResults[[dep]][["doeResult"]]$object[["curvature"]]
    if (!is.null(curvature[["error"]])) {
      tb$setError(curvature[["error"]])
      next
    }
    tb$addRows(as.data.frame(curvature[c("nFactorial", "nCenter", "meanFactorial", "meanCenter", "ss", "df", "f", "p")]))
    if (curvature[["dfError"]] > 0) {
      tb$addFootnote(gettextf("Curvature is tested by adding an indicator of the center runs to the model (in coded units); the F-test uses the error mean square of the model with this indicator (%1$d df). The indicator is not part of the other results.",
                              as.integer(curvature[["dfError"]])))
    } else {
      tb$addFootnote(gettext("Curvature is tested by adding an indicator of the center runs to the model (in coded units). There is no F-test: the model with this indicator has no degrees of freedom for error. Remove model terms or add replicated runs."))
    }
    if (curvature[["adjusted"]])
      tb$addFootnote(gettext("The sum of squares is adjusted for the terms of the model (e.g., blocks, covariates or unbalanced runs), so it differs from the contrast between the two means."))
  }
}

# Signed effects (2 x coefficient in coded units, as in the coefficients table), largest absolute effect on top, like the
# Pareto chart. Terms without an effect (squared terms, discrete factors with more than two levels) are left out.
.doeAnalysisPlotEffectsBar <- function(jaspResults, dependent, options, blocks, covariates, ready) {
  if (!options[["effectsBarPlot"]])
    return()
  for (dep in dependent) {
    if (!is.null(jaspResults[[dep]][["effectsBarPlot"]]))
      next
    plot <- createJaspPlot(title = gettext("Bar Chart of Effects"), width = 600, height = 400)
    plot$dependOn(options = c("effectsBarPlot", "tableAlias", .doeAnalysisBaseDependencies()))
    plot$position <- 11 # after the normal plot of effects (same position, created after it)
    jaspResults[[dep]][["effectsBarPlot"]] <- plot
    if (!ready || is.null(jaspResults[[dep]][["doeResult"]]) || jaspResults[[dep]]$getError())
      next
    result   <- jaspResults[[dep]][["doeResultCoded"]]$object[["regression"]]
    plotData <- .doeEffectPlotData(result, options, blocks, covariates)
    if (nrow(plotData) == 0) {
      plot$setError(.doeNoEffectsError(result))
      next
    }
    coefs          <- result[["coefficients"]]
    plotData$value <- coefs[["effects"]][match(plotData$terms, coefs[["terms"]])]
    plotData       <- plotData[!is.na(plotData$value), , drop = FALSE]
    if (nrow(plotData) == 0) {
      plot$setError(gettext("There are no effects to plot: effects are defined for main effects and interactions of continuous factors and of discrete factors with two levels, not for squared terms or terms of discrete factors with more than two levels."))
      next
    }
    plotData   <- plotData[order(abs(plotData$value)), , drop = FALSE]
    plotData$y <- seq_len(nrow(plotData))
    yBreaks    <- jaspGraphs::getPrettyAxisBreaks(c(0, plotData$value))
    p <- ggplot2::ggplot(data = plotData, mapping = ggplot2::aes(x = y, y = value)) +
      ggplot2::geom_bar(stat = "identity") +
      ggplot2::geom_hline(yintercept = 0) +
      ggplot2::scale_x_continuous(name = gettext("Term"), breaks = plotData$y, labels = plotData$fac) +
      ggplot2::scale_y_continuous(name = gettext("Effect"), breaks = yBreaks, limits = range(yBreaks)) +
      ggplot2::coord_flip() +
      jaspGraphs::geom_rangeframe() +
      jaspGraphs::themeJaspRaw()
    .doeSetEffectPlot(plot, p, result, options)
  }
}

# Design factors of the means plots: the discrete, then the continuous factors (the order of the alias letters)
.doeMeansPlotFactors <- function(continuousPredictors, discretePredictors) {
  factors <- c(unlist(discretePredictors), unlist(continuousPredictors))
  factors[factors != ""]
}

# Mean of the response at each level of a factor (each distinct value of a continuous factor), from the runs of the
# response as they are, not from the model. Labels of continuous levels are rounded to 4 significant digits, unless that
# gives distinct levels the same label (factor() would merge them): then the levels are shown in full.
.doeLevelMeans <- function(y, x, by = NULL) {
  levelsOf <- function(v) if (is.factor(v)) levels(droplevels(v)) else sort(unique(v))
  labelsOf <- function(v) {
    if (is.factor(v))
      return(levelsOf(v))
    labels <- as.character(signif(levelsOf(v), 4))
    if (anyDuplicated(labels)) as.character(levelsOf(v)) else labels
  }
  groups   <- list(x = factor(x, levels = levelsOf(x), labels = labelsOf(x)))
  if (!is.null(by))
    groups[["by"]] <- factor(by, levels = levelsOf(by), labels = labelsOf(by))
  means <- stats::aggregate(list(mean = y), groups, mean) # combinations without runs are left out
  means[do.call(order, unname(as.list(means[names(groups)]))), , drop = FALSE]
}

.doeAnalysisPlotMainEffects <- function(jaspResults, dependent, dataset, options, continuousPredictors, discretePredictors, ready) {
  if (!options[["mainEffectsPlot"]])
    return()
  factors <- .doeMeansPlotFactors(continuousPredictors, discretePredictors)
  for (dep in dependent) {
    if (!is.null(jaspResults[[dep]][["mainEffectsPlot"]]))
      next
    nColumns <- min(length(factors), 4)
    nRows    <- ceiling(length(factors) / 4)
    plot <- createJaspPlot(title = gettext("Main Effects Plot"), width = max(400, 250 * nColumns), height = 300 * max(1, nRows))
    plot$dependOn(options = c("mainEffectsPlot", .doeAnalysisBaseDependencies()))
    plot$position <- 11 # after the bar chart of effects (same position, created after it)
    jaspResults[[dep]][["mainEffectsPlot"]] <- plot
    if (!ready || is.null(jaspResults[[dep]][["doeResult"]]) || jaspResults[[dep]]$getError())
      next
    runs  <- dataset[!is.na(dataset[[dep]]), , drop = FALSE]
    # one panel per factor; the levels are keyed by factor so that each panel keeps the order of its own levels
    means <- do.call(rbind, lapply(seq_along(factors), function(i) {
      levelMeans <- .doeLevelMeans(runs[[dep]], runs[[factors[i]]])
      data.frame(factor = jaspBase::decodeColNames(factors[i]), key = paste0(i, "\r", levelMeans$x), mean = levelMeans$mean)
    }))
    means$factor <- factor(means$factor, levels = unique(means$factor))
    means$key    <- factor(means$key, levels = unique(means$key))
    yBreaks <- jaspGraphs::getPrettyAxisBreaks(c(means$mean, mean(runs[[dep]])))
    p <- ggplot2::ggplot(data = means, mapping = ggplot2::aes(x = key, y = mean, group = factor)) +
      ggplot2::geom_hline(yintercept = mean(runs[[dep]]), linetype = "dashed", color = "grey") +
      jaspGraphs::geom_line() +
      jaspGraphs::geom_point() +
      ggplot2::facet_wrap(~ factor, ncol = nColumns, scales = "free_x") +
      ggplot2::scale_x_discrete(name = gettext("Level"), labels = function(keys) sub("^[0-9]+\r", "", keys)) +
      ggplot2::scale_y_continuous(name = gettextf("Mean of %s", jaspBase::decodeColNames(dep)), breaks = yBreaks, limits = range(yBreaks)) +
      jaspGraphs::geom_rangeframe() +
      jaspGraphs::themeJaspRaw() +
      ggplot2::theme(strip.text = ggplot2::element_text(size = jaspGraphs::graphOptions("fontsize")))
    if (.doeMainEffectsLabelsOverlap(means, panelWidth = (max(400, 250 * nColumns) - 60) / nColumns))
      p <- p + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1))
    plot$plotObject <- p
  }
}

# Whether the level labels of a factor in the main effects plot overlap on one row: the levels are equally spaced over the
# panel (pixels), and the widest label plus two characters of space, at about 0.55 font size per character, must fit its slot
# (the labels are then rotated; a rotation is also kept by the interactive plots, unlike labels on two rows)
.doeMainEffectsLabelsOverlap <- function(means, panelWidth) {
  labels    <- sub("^[0-9]+\r", "", as.character(means$key))
  slotWidth <- tapply(nchar(labels), means$factor, function(n) length(n) * (max(n) + 2))
  any(slotWidth * 0.55 * jaspGraphs::graphOptions("fontsize") > panelWidth)
}

# With more factors than this, the interaction plots show only the pairs whose two-factor interaction is in the model
.doeMaxFactorsAllInteractionPlots <- 6

.doeAnalysisPlotInteractions <- function(jaspResults, dependent, dataset, options, continuousPredictors, discretePredictors, ready) {
  if (!options[["interactionPlot"]])
    return()
  factors <- .doeMeansPlotFactors(continuousPredictors, discretePredictors)
  for (dep in dependent) {
    if (!is.null(jaspResults[[dep]][["interactionPlot"]]))
      next
    container <- createJaspContainer(title = gettext("Interaction Plots"))
    container$dependOn(options = c("interactionPlot", .doeAnalysisBaseDependencies()))
    container$position <- 11 # after the main effects plot (same position, created after it)
    jaspResults[[dep]][["interactionPlot"]] <- container
    if (!ready || is.null(jaspResults[[dep]][["doeResult"]]) || jaspResults[[dep]]$getError()) {
      container[["plot"]] <- createJaspPlot(title = gettext("Interaction plot"))
      next
    }
    if (length(factors) < 2) {
      plot <- createJaspPlot(title = gettext("Interaction plot"))
      container[["plot"]] <- plot
      plot$setError(gettext("Interaction plots need at least two factors."))
      next
    }
    runs  <- dataset[!is.na(dataset[[dep]]), , drop = FALSE]
    pairs <- utils::combn(factors, 2, simplify = FALSE)
    if (length(factors) > .doeMaxFactorsAllInteractionPlots) {
      # all pairs would be too many plots: only those whose two-factor interaction is in the model
      modelTerms <- attr(stats::terms(jaspResults[[dep]][["doeResult"]]$object[["regression"]][["formula"]]), "term.labels")
      pairs      <- Filter(function(pair) any(vapply(strsplit(modelTerms, ":", fixed = TRUE), setequal, logical(1), y = pair)), pairs)
      if (length(pairs) == 0) {
        plot <- createJaspPlot(title = gettext("Interaction plot"))
        container[["plot"]] <- plot
        plot$setError(gettextf("With more than %1$d factors, interaction plots are shown only for the pairs of factors whose two-factor interaction is in the model, and the model has no two-factor interactions.",
                               .doeMaxFactorsAllInteractionPlots))
        next
      }
      container[["note"]] <- createJaspHtml(text = gettextf("With more than %1$d factors, only the pairs of factors whose two-factor interaction is in the model are shown.",
                                                            .doeMaxFactorsAllInteractionPlots), elementType = "p")
      container[["note"]]$position <- 0
    }
    means <- lapply(pairs, function(pair) .doeLevelMeans(runs[[dep]], runs[[pair[1]]], by = runs[[pair[2]]]))
    # one y axis for all pairs, so that the plots can be compared
    yBreaks <- jaspGraphs::getPrettyAxisBreaks(unlist(lapply(means, `[[`, "mean")))
    for (i in seq_along(pairs)) {
      pair      <- pairs[[i]]
      traceName <- jaspBase::decodeColNames(pair[2])
      plot <- createJaspPlot(title = paste(jaspBase::decodeColNames(pair[1]), "\u273B", traceName), width = 500, height = 350)
      plot$position <- i
      container[[paste(pair, collapse = "_")]] <- plot
      plot$plotObject <- ggplot2::ggplot(data = means[[i]], mapping = ggplot2::aes(x = x, y = mean, group = by)) +
        jaspGraphs::geom_line(mapping = ggplot2::aes(linetype = by)) +
        jaspGraphs::geom_point(mapping = ggplot2::aes(fill = by)) +
        ggplot2::scale_x_discrete(name = jaspBase::decodeColNames(pair[1])) +
        ggplot2::scale_y_continuous(name = gettextf("Mean of %s", jaspBase::decodeColNames(dep)), breaks = yBreaks, limits = range(yBreaks)) +
        jaspGraphs::scale_JASPfill_discrete(name = traceName) +
        ggplot2::scale_linetype_discrete(name = traceName) +
        jaspGraphs::geom_rangeframe() +
        jaspGraphs::themeJaspRaw(legend.position = "right")
    }
  }
}

.doeAnalysisPlotQQResiduals <- function(jaspResults, dependent, options, ready) {
  for (dep in dependent) {
    if (!is.null(jaspResults[[dep]][["plotNorm"]]) || !options[["plotNorm"]]) {
      return()
    }
    plot <- createJaspPlot(title = gettext("Normal Probability Plot of Residuals"), width = 500, height = 500)
    plot$dependOn(options = c("plotNorm", .doeAnalysisBaseDependencies()))
    plot$position <- 7
    jaspResults[[dep]][["plotNorm"]] <- plot
    if (!ready || is.null(jaspResults[[dep]][["doeResult"]]) || jaspResults[[dep]]$getError()) {
      next
    }
    result <- jaspResults[[dep]][["doeResult"]]$object[["regression"]]
    plot$plotObject <- jaspGraphs::plotQQnorm(resid(result[["object"]]), abline = TRUE) +
      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.1), name = gettext("Theoretical quantiles")) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.1), name = gettext("Observed quantiles"))
  }
}

.doeAnalysisPlotHistResiduals <- function(jaspResults, dependent, options, ready) {
  for (dep in dependent) {
    if (!is.null(jaspResults[[dep]][["plotHist"]]) || !options[["plotHist"]]) {
      return()
    }
    plot <- createJaspPlot(title = gettext("Histogram of Residuals"), width = 500, height = 500)
    plot$dependOn(options = c("plotHist", "histogramBinWidthType", "histogramManualNumberOfBins", .doeAnalysisBaseDependencies()))
    plot$position <- 8
    jaspResults[[dep]][["plotHist"]] <- plot
    if (!ready || is.null(jaspResults[[dep]][["doeResult"]]) || jaspResults[[dep]]$getError()) {
      next
    }
    result <- jaspResults[[dep]][["doeResult"]]$object[["regression"]]
    plot$plotObject <- jaspGraphs::jaspHistogram(resid(result[["object"]]), gettext("Residuals"), binWidthType = options[["histogramBinWidthType"]],
                                                 numberOfBins = options[["histogramManualNumberOfBins"]])
  }
}

.doeAnalysisPlotFittedVsResiduals <- function(jaspResults, dependent, options, ready) {
  for (dep in dependent) {
    if (!is.null(jaspResults[[dep]][["plotFitted"]]) || !options[["plotFitted"]]) {
      return()
    }
    plot <- createJaspPlot(title = gettext("Residuals versus Fitted Values"), width = 500, height = 500)
    plot$dependOn(options = c("plotFitted", .doeAnalysisBaseDependencies()))
    plot$position <- 9
    jaspResults[[dep]][["plotFitted"]] <- plot
    if (!ready || is.null(jaspResults[[dep]][["doeResult"]]) || jaspResults[[dep]]$getError()) {
      next
    }
    result <- jaspResults[[dep]][["doeResult"]]$object[["regression"]]
    plot$plotObject <- .doeAnalysisPlotFittedVsResidualsPlotObject(result, options)
  }
}

.doeAnalysisPlotFittedVsResidualsPlotObject <- function(result, options) {
  plotData <- data.frame(x = fitted(result[["object"]]), y = resid(result[["object"]]))
  xBreaks <- jaspGraphs::getPrettyAxisBreaks(plotData[["x"]])
  yBreaks <- jaspGraphs::getPrettyAxisBreaks(plotData[["y"]])
  p <- ggplot2::ggplot(plotData, ggplot2::aes(x = x, y = y)) +
    ggplot2::geom_hline(yintercept = 0, color = "grey", linetype = "dashed") +
    jaspGraphs::geom_point() +
    ggplot2::scale_x_continuous(name = gettext("Fitted values"), breaks = xBreaks, limits = range(xBreaks)) +
    ggplot2::scale_y_continuous(name = gettext("Residuals"), breaks = yBreaks, limits = range(yBreaks)) +
    jaspGraphs::geom_rangeframe() +
    jaspGraphs::themeJaspRaw()
  return(p)
}

.doeAnalysisPlotResidualsVsOrder <- function(jaspResults, dependent, dataset, options, ready) {
  for (dep in dependent) {
    if (!is.null(jaspResults[[dep]][["plotRunOrder"]]) || !options[["plotRunOrder"]]) {
      return()
    }
    plot <- createJaspPlot(title = gettext("Residuals versus Run Order"), width = 500, height = 500)
    plot$dependOn(options = c("plotRunOrder", .doeAnalysisBaseDependencies()))
    plot$position <- 10
    jaspResults[[dep]][["plotRunOrder"]] <- plot
    if (!ready || is.null(jaspResults[[dep]][["doeResult"]]) || jaspResults[[dep]]$getError()) {
      next
    }
    result <- jaspResults[[dep]][["doeResult"]]$object[["regression"]]
    p <- .doeAnalysisPlotResidualsVsOrderPlotObject(result, dataset, options)
    plot$plotObject <- p
  }
}

.doeAnalysisPlotResidualsVsOrderPlotObject <- function(result, dataset, options) {
  residuals <- resid(result[["object"]])
  runOrder  <- attr(dataset, "originalRunOrder")
  if (is.null(runOrder))
    runOrder <- seq_len(nrow(dataset))
  runOrder  <- runOrder[match(names(residuals), rownames(dataset))] # exclude missing responses without renumbering runs
  plotData  <- data.frame(x = runOrder, y = residuals)
  xBreaks <- jaspGraphs::getPrettyAxisBreaks(plotData$x)
  yBreaks <- jaspGraphs::getPrettyAxisBreaks(plotData$y)
  p <- ggplot2::ggplot(data = plotData, ggplot2::aes(x = x, y = y)) +
    jaspGraphs::geom_line() +
    jaspGraphs::geom_point() +
    ggplot2::geom_hline(yintercept = 0, color = "grey", linetype = "dashed") +
    ggplot2::scale_x_continuous(name = gettext("Run order"), breaks = xBreaks, limits = range(xBreaks)) +
    ggplot2::scale_y_continuous(name = gettext("Residuals"), breaks = yBreaks, limits = range(yBreaks)) +
    jaspGraphs::geom_rangeframe() +
    jaspGraphs::themeJaspRaw()
  return(p)
}

.doeAnalysisPlotMatrixResidualPlot <- function(jaspResults, dependent, dataset, options, ready) {
  for (dep in dependent) {
    if (!is.null(jaspResults[[dep]][["fourInOneResidualPlot"]]) || !options[["fourInOneResidualPlot"]]) {
      return()
    }
    plot <- createJaspPlot(title = gettext("Matrix residual plot"), width = 1000, height = 1000)
    plot$dependOn(options = c("histogramBinWidthType", "histogramManualNumberOfBins",
                              "fourInOneResidualPlot", .doeAnalysisBaseDependencies()))
    plot$position <- 11
    jaspResults[[dep]][["fourInOneResidualPlot"]] <- plot
    if (!ready || is.null(jaspResults[[dep]][["doeResult"]]) || jaspResults[[dep]]$getError()) {
      next
    }
    result <- jaspResults[[dep]][["doeResult"]]$object[["regression"]]
    plotMat <- matrix(list(), 2, 2)
    plotMat[[1, 1]] <- .doeAnalysisPlotResidualsVsOrderPlotObject(result, dataset, options)
    plotMat[[2, 1]] <- .doeAnalysisPlotFittedVsResidualsPlotObject(result, options)
    plotMat[[1, 2]] <- jaspGraphs::jaspHistogram(resid(result[["object"]]), gettext("Residuals"), binWidthType = options[["histogramBinWidthType"]],
                                                 numberOfBins = options[["histogramManualNumberOfBins"]])
    plotMat[[2, 2]] <- jaspGraphs::plotQQnorm(resid(result[["object"]]), abline = TRUE) +
      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.1), name = gettext("Theoretical quantiles")) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.1), name = gettext("Observed quantiles"))
    plot$plotObject <- jaspGraphs::ggMatrixPlot(plotMat)
  }
}

.doeAnalysisCheckErrors <- function(dataset, options, continuousPredictors, discretePredictors, blocks, covariates, dependent, ready) {
  if (!ready) {
    return()
  }

  factorLevels.target <- c(blocks, discretePredictors)[c(blocks, discretePredictors) != ""]
  variance.target <- c(continuousPredictors, covariates)[c(continuousPredictors, covariates) != ""]

  .hasErrors(
    dataset              = dataset,
    type                 = c("infinity", "factorLevels", "variance"),
    infinity.target      = c(dependent, continuousPredictors, discretePredictors, blocks, covariates),
    factorLevels.target  = factorLevels.target,
    factorLevels.amount  = "< 2",
    variance.target      = variance.target,
    variance.equalTo     = 0,
    exitAnalysisIfErrors = TRUE
  )
}

.doeAnalysisPlotContourSurface <- function(jaspResults, dataset, options, dependent, ready) {
  for (dep in dependent) {
    if (!is.null(jaspResults[[dep]][["contourSurfacePlot"]]) || !options[["contourSurfacePlot"]]) {
      return()
    }
    plotType <- options[["contourSurfacePlotType"]]
    plotTypeString <- ifelse(plotType == "contourPlot", gettext("Contour plot"), gettext("Surface plot"))
    containerTitle <- ifelse(plotType == "contourPlot", gettext("Contour plots"), gettext("Surface plots"))
    container <- createJaspContainer(title = containerTitle)
    container$dependOn(options = c("contourSurfacePlot", "contourSurfacePlotType",
                                   "contourSurfacePlotVariables",
                                   "contourSurfacePlotResponseDivision", "surfacePlotVerticalRotation",
                                   "surfacePlotHorizontalRotation", .doeAnalysisBaseDependencies(),
                                   .doeContourSliceDependencies()))
    container$position <- 12
    jaspResults[[dep]][["contourSurfacePlot"]] <- container

    if (!ready || is.null(jaspResults[[dep]][["doeResult"]]) || jaspResults[[dep]]$getError() ||
        length(options[["contourSurfacePlotVariables"]]) < 2) {
      plot <- createJaspPlot(title = plotTypeString)
      jaspResults[[dep]][["contourSurfacePlot"]][["plot"]] <- plot
      next
    }

    variables <- unlist(options[["contourSurfacePlotVariables"]])
    variablePairs <- t(utils::combn(variables, 2))
    nPlots <- nrow(variablePairs)

    slice      <- .doeContourSlice(jaspResults, dep, options, variables)
    sliceNote  <- createJaspHtml(text = "", elementType = "p") # filled in below, from the plots that are drawn
    jaspResults[[dep]][["contourSurfacePlot"]][["sliceNote"]] <- sliceNote
    plotSlices <- list()

    for (i in seq_len(nPlots)) {
      variablePair <- variablePairs[i, ]
      variablePairString <- paste(variablePair, collapse = gettext(" and "))
      plotTitle <- gettextf("%1$s of %2$s vs %3$s", plotTypeString, dep, variablePairString)
      plot <- createJaspPlot(title = plotTitle, width = 560, height = 460)
      plot$position <- i
      result <- jaspResults[[dep]][["doeResult"]]$object[["regression"]]
      modelVars <- all.vars(attr(stats::terms(result[["object"]]), "variables"))
      missingVars <- setdiff(variablePair, modelVars)
      if (length(missingVars) > 0) {
        plot$setError(gettextf(
          "Could not plot because the following selected variable(s) were not included in the final model: %1$s. They might have been removed during model selection.",
          paste(missingVars, collapse = ", ")
        ))
        jaspResults[[dep]][["contourSurfacePlot"]][[plotTitle]] <- plot
        next
      }
      if (!.doeContourEstimable(result[["object"]], .doeResponseRuns(dataset, !is.na(dataset[[dep]])), variablePair)) {
        plot$setError(gettext("Could not plot: some contrasts of the model are aliased, so the data cannot estimate the predicted response over this plot (averaged over the levels of the discrete predictors)."))
        jaspResults[[dep]][["contourSurfacePlot"]][[plotTitle]] <- plot
        next
      }
      plotSlice <- .doePlotSlice(result[["object"]], slice, variablePair, options)
      if (!is.null(plotSlice[["error"]])) {
        plot$setError(plotSlice[["error"]])
        jaspResults[[dep]][["contourSurfacePlot"]][[plotTitle]] <- plot
        next
      }
      plotSlices[[length(plotSlices) + 1]] <- plotSlice
      if (plotType == "contourPlot") {
        plot$plotObject <- .doeContourPlotObject(result, options, dep, variablePair, slice, plotSlice)
      } else if (plotType == "surfacePlot") {
        plot$plotObject <- function(){.doeContourSurfacePlotObject(result, options, dep, variablePair, slice, plotSlice)}
      }
      jaspResults[[dep]][["contourSurfacePlot"]][[plotTitle]] <- plot
    }
    noteText <- .doeContourSliceNote(jaspResults[[dep]][["doeResult"]]$object[["regression"]][["object"]], slice, plotSlices, options)
    if (noteText == "")
      jaspResults[[dep]][["contourSurfacePlot"]][["sliceNote"]] <- NULL
    else
      sliceNote$text <- noteText
  }
}

# States which slice of the model the drawn plots show. rsm::contour.lm and persp.lm hold the continuous predictors that are not
# on the axes at the values of .doeContourSlice (the plots label them, "Slice at ...") and average the prediction over the
# levels of the discrete factors (and blocks). A selected variable is also off the axes in the plots of the other pairs.
# plotSlices: .doePlotSlice of each drawn plot.
.doeContourSliceNote <- function(fit, slice, plotSlices, options) {
  if (length(plotSlices) == 0)
    return("")
  data       <- fit[["data"]]
  predictors <- all.vars(stats::delete.response(stats::terms(fit)))
  discrete   <- predictors[!vapply(predictors, function(variable) is.numeric(data[[variable]]), logical(1))]
  held       <- intersect(names(slice[["holdValues"]]), unique(unlist(lapply(plotSlices, function(plotSlice) names(plotSlice[["held"]])))))
  covariates <- intersect(slice[["covariates"]], held)
  factors    <- setdiff(held, covariates)
  values     <- function(vars) { # a mean that is zero up to rounding error is shown as 0
    x <- slice[["holdValues"]][vars]
    x[abs(x) < 1e-10 * vapply(vars, function(variable) diff(range(data[[variable]])), numeric(1))] <- 0
    paste0(vars, " = ", .doeFormatOptimizerValue(x), collapse = ", ")
  }
  heldNote <- if (length(held) == 0) {
    NULL
  } else if (slice[["holdAt"]] == "mean") {
    gettextf("Continuous predictors that are not on the axes of a plot are held at their mean: %s.", values(held))
  } else {
    c(if (length(factors) > 0 && slice[["holdAt"]] == "optimum")
        gettextf("Continuous factors that are not on the axes of a plot are held at the stationary point of the fitted surface: %s.", values(factors)),
      if (length(factors) > 0 && slice[["holdAt"]] == "custom")
        gettextf("Continuous factors that are not on the axes of a plot are held at the entered values: %s.", values(factors)),
      if (length(covariates) > 0)
        gettextf("Covariates are held at their mean: %s.", values(covariates)))
  }
  outside <- intersect(factors, unique(unlist(lapply(plotSlices, `[[`, "outside"))))

  # design points: only in contour plots that hold factors (otherwise all runs are in the slice)
  pairLabel   <- function(plotSlice) gettextf("%1$s and %2$s", plotSlice[["pair"]][1], plotSlice[["pair"]][2])
  holding     <- Filter(function(plotSlice) !is.null(plotSlice[["points"]]) && length(plotSlice[["factorsHeld"]]) > 0, plotSlices)
  withPoints  <- Filter(function(plotSlice) nrow(plotSlice[["points"]]) > 0, holding)
  noPoints    <- Filter(function(plotSlice) nrow(plotSlice[["points"]]) == 0, holding)

  notes <- c(
    heldNote,
    if (length(outside) > 0)
      gettextf("These held values lie outside the range of the runs, so the plots extrapolate there: %s.", values(outside)),
    if (length(discrete) > 0)
      gettextf("The prediction is averaged over the levels of the discrete factors and blocks (%s).", paste(discrete, collapse = ", ")),
    if (length(withPoints) > 0 && length(discrete) == 0)
      gettext("The points are the runs whose held factors are at the held values (within 0.1% of their observed range)."),
    if (length(withPoints) > 0 && length(discrete) > 0)
      gettext("The points are the runs whose held factors are at the held values (within 0.1% of their observed range), at all levels of the discrete factors and blocks."),
    if (length(noPoints) > 0 && length(noPoints) == length(holding))
      gettext("No run lies in the plotted slice, so no points are shown."),
    if (length(noPoints) > 0 && length(noPoints) < length(holding))
      gettextf("No run lies in the plotted slice of these plots, so they show no points: %s.",
               paste(vapply(noPoints, pairLabel, character(1)), collapse = "; ")),
    if (slice[["showOptimum"]] && !is.null(slice[["optimumError"]]))
      gettextf("The stationary point is not marked, because canonical analysis is not available: %s", slice[["optimumError"]]),
    if (slice[["showOptimum"]] && is.null(slice[["optimumError"]]) && is.null(slice[["optimum"]]))
      gettext("The stationary point is not marked, because the fitted surface has no stationary point (rising or falling ridge)."),
    if (slice[["showOptimum"]] && !is.null(slice[["optimum"]]))
      gettext("The diamond marks the stationary point of the fitted surface where it lies within the plotted range. It lies on the plotted slice only when the other continuous factors are held at the stationary point.")
  )
  return(paste(notes, collapse = " "))
}

.doeContourSliceDependencies <- function() {
  c("contourSurfacePlotShowDesignPoints", "contourSurfacePlotShowOptimum", "contourSurfacePlotHoldAt", "contourSurfacePlotHoldValues")
}

# The values at which the continuous predictors of the model are held in the contour and surface plots when they are not on
# the axes (holdValues: mean, stationary point or entered values; covariates always at their mean), and the stationary point to
# mark (uncoded units). invalid: factors without a valid entered value. error: why factors cannot be held at the stationary point.
.doeContourSlice <- function(jaspResults, dep, options, plotVariables) {
  fit           <- jaspResults[[dep]][["doeResult"]]$object[["regression"]][["object"]]
  data          <- fit[["data"]]
  predictors    <- all.vars(stats::delete.response(stats::terms(fit)))
  continuous    <- predictors[vapply(predictors, function(variable) is.numeric(data[[variable]]), logical(1))]
  factors       <- intersect(continuous, .doeCanonicalPredictors(options)[["continuous"]]) # the others are covariates
  # the stationary point options are disabled for other than response surface designs, where they keep their last value
  surfaceDesign <- options[["designType"]] == "responseSurfaceDesign"
  holdAt        <- if (!surfaceDesign && options[["contourSurfacePlotHoldAt"]] == "optimum") "mean" else options[["contourSurfacePlotHoldAt"]]
  showOptimum   <- surfaceDesign && options[["contourSurfacePlotShowOptimum"]] && options[["contourSurfacePlotType"]] == "contourPlot"
  slice <- list(holdAt = holdAt, covariates = setdiff(continuous, factors), showOptimum = showOptimum, invalid = character(0),
                holdValues = vapply(stats::setNames(continuous, continuous), function(variable) mean(data[[variable]]), numeric(1)))

  if (holdAt == "optimum" || showOptimum) {
    analysis <- .doeCanonicalForResponse(jaspResults, dep, options)
    if (!is.null(analysis[["error"]]))
      slice[["optimumError"]] <- analysis[["error"]]
    else if (!anyNA(analysis[["stationary"]][["x0"]]))
      slice[["optimum"]] <- analysis[["stationary"]][["x0Uncoded"]]
  }

  if (holdAt == "optimum") {
    if (!is.null(slice[["optimumError"]]))
      slice[["error"]] <- gettextf("The factors cannot be held at the stationary point, because canonical analysis is not available: %s", slice[["optimumError"]])
    else if (is.null(slice[["optimum"]]))
      slice[["error"]] <- gettext("The factors cannot be held at the stationary point, because the fitted surface has no stationary point (rising or falling ridge).")
    else
      slice[["holdValues"]][names(slice[["optimum"]])] <- slice[["optimum"]]
  } else if (holdAt == "custom") {
    entered <- options[["contourSurfacePlotHoldValues"]]
    values  <- vapply(entered, function(row) suppressWarnings(as.numeric(trimws(as.character(row[["value"]]))))[1], numeric(1))
    names(values) <- vapply(entered, function(row) as.character(row[["variable"]]), character(1))
    valid   <- factors[factors %in% names(values[is.finite(values)])]
    slice[["invalid"]] <- setdiff(factors, valid)
    slice[["holdValues"]][valid] <- values[valid]
  }
  return(slice)
}

# The slice of one plot: held values of the continuous predictors that are not on its axes, the factors among them whose values
# lie outside the range of the runs, the runs in the slice (contour plots with design points), or error: why it cannot be drawn.
.doePlotSlice <- function(fit, slice, variablePair, options) {
  heldVars    <- setdiff(names(slice[["holdValues"]]), variablePair)
  factorsHeld <- setdiff(heldVars, slice[["covariates"]])
  invalid     <- intersect(factorsHeld, slice[["invalid"]])
  if (length(invalid) > 0)
    return(list(error = gettextf("Enter a number as the value at which to hold %s (Hold other continuous factors at: Custom values).",
                                 paste(invalid, collapse = ", "))))
  if (!is.null(slice[["error"]]) && length(factorsHeld) > 0)
    return(list(error = slice[["error"]]))

  data    <- fit[["data"]][row.names(fit[["data"]]) %in% row.names(fit[["model"]]), , drop = FALSE] # the runs used in the fit
  held    <- slice[["holdValues"]][heldVars]
  outside <- factorsHeld[vapply(factorsHeld, function(variable) {
    tolerance <- 1e-3 * diff(range(data[[variable]]))
    held[[variable]] < min(data[[variable]]) - tolerance || held[[variable]] > max(data[[variable]]) + tolerance
  }, logical(1))]
  points <- NULL
  if (options[["contourSurfacePlotType"]] == "contourPlot" && options[["contourSurfacePlotShowDesignPoints"]]) {
    inSlice <- rep(TRUE, nrow(data))
    for (variable in factorsHeld) # covariates are not set by the design, so runs at any covariate value are shown
      inSlice <- inSlice & abs(data[[variable]] - held[[variable]]) <= 1e-3 * diff(range(data[[variable]]))
    points <- unique(data.frame(x = data[[variablePair[1]]][inSlice], y = data[[variablePair[2]]][inSlice]))
  }
  list(pair = variablePair, held = held, factorsHeld = factorsHeld, outside = outside, points = points)
}

# Design points in the plotted slice and the stationary point, as layers on a contour plot
.doeContourPointLayers <- function(plotData, slice, plotSlice) {
  xVar   <- plotData[["labs"]][["x"]]
  yVar   <- plotData[["labs"]][["y"]]
  layers <- list()
  runs   <- plotSlice[["points"]]
  if (!is.null(runs) && nrow(runs) > 0) {
    if (!identical(c(xVar, yVar), plotSlice[["pair"]])) # rsm puts the variables on the axes in this order
      runs <- data.frame(x = runs[["y"]], y = runs[["x"]])
    layers <- c(layers, list(ggplot2::geom_point(data = runs, mapping = ggplot2::aes(x = x, y = y), inherit.aes = FALSE,
                                                 shape = 21, size = 3, fill = "white", colour = "black")))
  }
  optimum <- slice[["optimum"]]
  if (slice[["showOptimum"]] && !is.null(optimum) && all(c(xVar, yVar) %in% names(optimum))) {
    point <- data.frame(x = optimum[[xVar]], y = optimum[[yVar]])
    if (point$x >= min(plotData$x) && point$x <= max(plotData$x) && point$y >= min(plotData$y) && point$y <= max(plotData$y))
      layers <- c(layers, list(ggplot2::geom_point(data = point, mapping = ggplot2::aes(x = x, y = y), inherit.aes = FALSE,
                                                   shape = 23, size = 4, fill = "red", colour = "black")))
  }
  return(layers)
}

.doeContourPlotObject <- function(result, options, dependent, variablePair, slice, plotSlice) {
  regressionFit       <- result[["object"]]
  formula             <- as.formula(paste0("~", paste0(variablePair, collapse = " + ")))
  nResponsePartitions <- options[["contourSurfacePlotResponseDivision"]]
  at                  <- .doeContourAt(slice, plotSlice)

  plotData <- if (is.null(at)) rsm::contour.lm(regressionFit, formula, plot.it = FALSE)[[1]] else
    rsm::contour.lm(regressionFit, formula, at = at, plot.it = FALSE)[[1]]

  df      <- expand.grid(x = plotData$x, y = plotData$y)
  df$z    <- as.vector(plotData$z)
  zBreaks <- seq(min(df$z), max(df$z), length.out = nResponsePartitions + 1)
  df$zBin <- cut(df$z, breaks = zBreaks, include.lowest = TRUE)
  # format legend labels "(a,b]" -> "a – b" and keep all N partitions (restores pre-ggplot behavior)
  levels(df$zBin) <- gsub(",", " – ", gsub("[][()]", "", levels(df$zBin)))

  ggplot2::ggplot(df, ggplot2::aes(x = x, y = y, fill = zBin)) +
    ggplot2::geom_raster() +
    ggplot2::scale_fill_viridis_d(name = dependent, direction = -1, drop = FALSE) +
    ggplot2::scale_x_continuous(name = plotData$labs[1]) +
    ggplot2::scale_y_continuous(name = plotData$labs[2]) +
    jaspGraphs::geom_rangeframe() +
    jaspGraphs::themeJaspRaw(legend.position = "right") +
    .doeContourPointLayers(plotData, slice, plotSlice)
}

# The at argument of rsm::contour.lm and persp.lm: NULL holds the predictors that are not on the axes at their mean (rsm's default)
.doeContourAt <- function(slice, plotSlice) {
  held <- plotSlice[["held"]]
  if (slice[["holdAt"]] == "mean" || length(held) == 0)
    return(NULL)
  as.list(held)
}

.doeContourSurfacePlotObject <- function(result, options, dependent, variablePair, slice, plotSlice) {
  regressionFit       <- result[["object"]]
  formula             <- as.formula(paste0("~", paste0(variablePair, collapse = " + ")))
  nResponsePartitions <- options[["contourSurfacePlotResponseDivision"]]
  colorSet            <- heat.colors(nResponsePartitions)
  theta               <- options[["surfacePlotHorizontalRotation"]]
  phi                 <- options[["surfacePlotVerticalRotation"]]

  at                  <- .doeContourAt(slice, plotSlice)

  if (is.null(at))
    rsm::persp.lm(regressionFit, formula, theta = theta, phi = phi, zlab = dependent, col = colorSet)
  else
    rsm::persp.lm(regressionFit, formula, at = at, theta = theta, phi = phi, zlab = dependent, col = colorSet)
}

#### Canonical and ridge analysis of a second-order response surface ####
# The analysis uses the fit in coded units, yhat(x) = b0 + x'b + x'Bx in the coded continuous factors x (Myers, Montgomery &
# Anderson-Cook, 2016, ch. 6). Discrete factors and blocks are averaged over their levels with equal weights (as in the
# contour plots) and covariates are held at their mean, so the analysis is over the continuous factors only.

.doeCanonicalEigenvalueZero  <- 1e-8 # |eigenvalue| below this fraction of the largest |eigenvalue|: B is singular
.doeCanonicalEigenvalueSmall <- 0.05 # |eigenvalue| below this fraction of the largest |eigenvalue|: nearly a ridge

# Continuous and discrete predictors of the design type
.doeCanonicalPredictors <- function(options) {
  factorial  <- options[["designType"]] == "factorialDesign"
  continuous <- unlist(if (factorial) options[["continuousFactorsFactorial"]] else options[["continuousFactorsResponseSurface"]])
  discrete   <- unlist(if (factorial) options[["fixedFactorsFactorial"]] else options[["fixedFactorsResponseSurface"]])
  list(continuous = continuous[continuous != ""], discrete = discrete[discrete != ""])
}

# The quadratic surface of a coded fit in its continuous factors, or list(error = reason) when there is none
.doeCanonicalSurface <- function(fit, continuousPredictors, discretePredictors, coefficientsUnique) {
  modelTerms <- stats::delete.response(stats::terms(fit))
  termLabels <- attr(modelTerms, "term.labels")
  modelVars  <- all.vars(modelTerms)
  factors    <- intersect(continuousPredictors, modelVars)
  isSquare   <- function(x) grepl("^I\\(.+\\^2\\)$", x)
  squareOf   <- function(x) sub("^I\\((.+)\\^2\\)$", "\\1", x)
  components <- strsplit(termLabels, ":", fixed = TRUE)
  degree     <- vapply(components, function(x) sum(ifelse(isSquare(x), 2 * (squareOf(x) %in% factors), x %in% factors)), numeric(1))

  if (!any(isSquare(termLabels) & squareOf(termLabels) %in% factors))
    return(list(error = gettext("the model has no squared terms of continuous factors, so it does not describe a second-order surface.")))
  if (any(degree > 2))
    return(list(error = gettextf("the model has terms of higher than second order in the continuous factors (%s).",
                                 paste(.doeFormatTermLabels(termLabels[degree > 2]), collapse = ", "))))
  if (anyNA(stats::coef(fit)) || !all(coefficientsUnique))
    return(list(error = gettext("some contrasts of the model are aliased, so the fitted surface is not unique.")))

  # second-order terms of the factors that the model leaves out (their coefficients are zero in the analysis)
  sortedLabel <- function(x) paste(sort(x), collapse = ":")
  present     <- vapply(components, sortedLabel, character(1))
  pairs       <- if (length(factors) > 1) utils::combn(factors, 2, simplify = FALSE) else list()
  missingTerms <- c(sprintf("I(%s^2)", factors)[!sprintf("I(%s^2)", factors) %in% termLabels],
                    vapply(Filter(function(x) !sortedLabel(x) %in% present, pairs), paste, character(1), collapse = ":"))

  # equal-weight average over the levels of factors and blocks (2-level discrete factors are coded -1/1), mean of covariates
  data      <- fit[["model"]]
  others    <- setdiff(modelVars, factors)
  otherGrid <- if (length(others) == 0) data.frame(row.names = 1L) else
    expand.grid(stats::setNames(lapply(others, function(var) {
      if (is.factor(data[[var]])) factor(levels(data[[var]]), levels = levels(data[[var]]))
      else if (var %in% discretePredictors) sort(unique(data[[var]]))
      else mean(data[[var]])
    }), others), KEEP.OUT.ATTRS = FALSE)
  modelRows <- function(x) {
    x <- matrix(x, ncol = length(factors))
    t(apply(x, 1, function(point) {
      newData <- otherGrid
      for (i in seq_along(factors))
        newData[[factors[i]]] <- point[i]
      colMeans(stats::model.matrix(modelTerms, newData, contrasts.arg = fit[["contrasts"]], xlev = fit[["xlevels"]]))
    }))
  }
  beta       <- unname(stats::coef(fit))
  covariance <- if (fit[["df.residual"]] > 0) unname(stats::vcov(fit)) else NULL
  predict    <- function(x) {
    rows <- modelRows(x)
    list(fit = drop(rows %*% beta),
         se  = if (is.null(covariance)) rep(NA_real_, nrow(rows)) else sqrt(pmax(0, rowSums((rows %*% covariance) * rows))))
  }

  # the surface is quadratic in the factors, so its coefficients follow exactly from its values at a few points
  k     <- length(factors)
  unit  <- diag(k)
  b0    <- predict(rep(0, k))[["fit"]]
  plus  <- predict(unit)[["fit"]]
  minus <- predict(-unit)[["fit"]]
  b     <- (plus - minus) / 2
  B     <- diag((plus + minus) / 2 - b0, nrow = k)
  for (i in seq_len(k - 1)) {
    for (j in seq.int(i + 1, length.out = k - i)) {
      both    <- predict(unit[i, ] + unit[j, ])[["fit"]]
      B[i, j] <- B[j, i] <- (both - plus[i] - plus[j] + b0) / 2
    }
  }
  dimnames(B) <- list(factors, factors)
  names(b)    <- factors

  isDiscrete <- vapply(others, function(var) is.factor(data[[var]]) || var %in% discretePredictors, logical(1))
  list(factors = factors, b0 = b0, b = b, B = B, predict = predict, missingTerms = missingTerms,
       discrete = others[isDiscrete], covariates = others[!isDiscrete],
       codedRange = vapply(factors, function(var) range(data[[var]]), numeric(2)),
       runRadius  = max(sqrt(rowSums(as.matrix(data[factors])^2))))
}

# Stationary point, eigenanalysis and type of the surface
.doeCanonicalStationaryPoint <- function(surface) {
  b       <- surface[["b"]]
  eigenB  <- eigen(surface[["B"]], symmetric = TRUE) # eigenvalues in decreasing order
  lambda  <- eigenB[["values"]]
  vectors <- eigenB[["vectors"]]
  scale   <- max(abs(lambda))
  zero    <- abs(lambda) <= .doeCanonicalEigenvalueZero * scale
  a       <- drop(crossprod(vectors, b)) # linear coefficients along the eigenvectors

  if (!any(zero)) {
    x0   <- drop(vectors %*% (-a / (2 * lambda)))
    type <- if (all(lambda < 0)) "maximum" else if (all(lambda > 0)) "minimum" else "saddle"
  } else if (all(abs(a[zero]) <= .doeCanonicalEigenvalueZero * max(sqrt(sum(b^2)), scale, .Machine$double.xmin))) {
    # a line or plane of stationary points: the one closest to the design center
    x0   <- drop(vectors %*% ifelse(zero, 0, -a / (2 * lambda)))
    type <- "stationaryRidge"
  } else {
    x0   <- rep(NA_real_, length(b))
    type <- "risingRidge"
  }
  names(x0) <- surface[["factors"]]

  prediction <- if (anyNA(x0)) list(fit = NA_real_, se = NA_real_) else surface[["predict"]](x0)
  range      <- surface[["codedRange"]]
  tolerance  <- 1e-8 * (range[2, ] - range[1, ])
  list(x0 = x0, type = type, eigenvalues = lambda, eigenvectors = vectors, zero = zero,
       small = !zero & abs(lambda) < .doeCanonicalEigenvalueSmall * scale,
       fit = prediction[["fit"]], se = prediction[["se"]],
       outside = !anyNA(x0) && any(x0 < range[1, ] - tolerance | x0 > range[2, ] + tolerance))
}

# Ridge analysis: for each radius R, the point x with x'x = R^2 where the surface is highest (maximize) or lowest
# (minimize). It solves (B - mu I) x = -b / 2 with mu above the largest eigenvalue of B (maximize) or below the smallest
# (minimize, which is maximizing -yhat). nonUnique marks radii where the optimum is one of several equally good points.
.doeRidgePath <- function(surface, radii, goal) {
  sign    <- if (goal == "maximize") 1 else -1
  eigenB  <- eigen(sign * surface[["B"]], symmetric = TRUE)
  lambda  <- eigenB[["values"]]
  vectors <- eigenB[["vectors"]]
  a       <- drop(crossprod(vectors, sign * surface[["b"]]))
  k       <- length(a)
  top     <- lambda >= lambda[1] - .doeCanonicalEigenvalueZero * max(abs(lambda), .Machine$double.xmin)
  aNorm   <- sqrt(sum(a^2))
  aTop    <- sqrt(sum(a[top]^2))
  hasTop  <- aTop > .doeCanonicalEigenvalueZero * max(aNorm, abs(lambda)) # otherwise the optimum can lie on the top eigenvector
  if (!hasTop)
    a[top] <- 0
  zFor <- function(mu) ifelse(a == 0, 0, a / (2 * (mu - lambda)))

  nonUnique <- logical(length(radii))
  points    <- matrix(0, nrow = length(radii), ncol = k, dimnames = list(NULL, surface[["factors"]]))
  for (i in seq_along(radii)) {
    r <- radii[i]
    if (r <= 0)
      next
    upper <- lambda[1] + aNorm / (2 * r)
    if (hasTop) {
      lower <- lambda[1] + aTop / (2 * r)
    } else {
      zRest <- zFor(lambda[1])
      if (sum(zRest^2) < r^2) {
        z <- zRest
        z[which(top)[1]] <- sqrt(r^2 - sum(zRest^2))
        points[i, ]  <- drop(vectors %*% z)
        nonUnique[i] <- TRUE
        next
      }
      lower <- lambda[1]
    }
    distance <- function(mu) sqrt(sum(zFor(mu)^2)) - r
    mu <- if (distance(lower) <= 0) {
      lower
    } else if (distance(upper) >= 0) {
      upper
    } else {
      stats::uniroot(distance, c(lower, upper), tol = 1e-12 * max(1, abs(lower), abs(upper)), maxiter = 1000)[["root"]]
    }
    points[i, ] <- drop(vectors %*% zFor(mu))
  }
  prediction <- surface[["predict"]](points)
  list(radius = radii, x = points, fit = prediction[["fit"]], se = prediction[["se"]], nonUnique = nonUnique)
}

# Coded to uncoded units of the continuous factors, from the low (-1) and high (+1) levels of the factor coding
.doeCanonicalUncode <- function(x, coding, factors) {
  rows <- match(factors, coding[["factor"]])
  low  <- as.numeric(coding[["low"]][rows])
  high <- as.numeric(coding[["high"]][rows])
  x    <- matrix(x, ncol = length(factors))
  sweep(sweep(x, 2, (high - low) / 2, `*`), 2, (high + low) / 2, `+`)
}

# Canonical analysis of a response: the surface, its stationary point in coded and uncoded units, or list(error = reason)
.doeCanonicalForResponse <- function(jaspResults, dep, options) {
  resultCoded <- jaspResults[[dep]][["doeResultCoded"]]$object[["regression"]]
  coding      <- jaspResults[[dep]][["doeResult"]]$object[["regression"]][["coding"]]
  predictors  <- .doeCanonicalPredictors(options)
  surface     <- .doeCanonicalSurface(resultCoded[["object"]], predictors[["continuous"]], predictors[["discrete"]],
                                      resultCoded[["coefficients"]][["unique"]])
  if (!is.null(surface[["error"]]))
    return(surface)
  stationary <- .doeCanonicalStationaryPoint(surface)
  stationary[["x0Uncoded"]] <- stats::setNames(drop(.doeCanonicalUncode(stationary[["x0"]], coding, surface[["factors"]])),
                                               surface[["factors"]])
  list(surface = surface, stationary = stationary, coding = coding,
       notInModel = setdiff(predictors[["continuous"]], surface[["factors"]]))
}

.doeCanonicalTypeLabel <- function(type) {
  switch(type,
         "maximum"         = gettext("Maximum"),
         "minimum"         = gettext("Minimum"),
         "saddle"          = gettext("Saddle point"),
         "stationaryRidge" = gettext("Stationary ridge"),
         "risingRidge"     = gettext("Rising or falling ridge"))
}

.doeCanonicalCitation <- function() {
  "Myers, R. H., Montgomery, D. C., & Anderson-Cook, C. M. (2016). Response surface methodology: Process and product optimization using designed experiments (4th ed.). Wiley."
}

# Adds one column per factor, in coded and in uncoded units
.doeCanonicalFactorColumns <- function(table, factors, prefixes = c("coded", "uncoded")) {
  overtitles <- c(coded = gettext("Coded units"), uncoded = gettext("Uncoded units"))
  for (prefix in prefixes)
    for (i in seq_along(factors))
      table$addColumnInfo(name = paste0(prefix, i), title = factors[i], type = "number", overtitle = overtitles[[prefix]])
}

# Factor columns of .doeCanonicalFactorColumns from a vector (one row) or a matrix with one column per factor
.doeCanonicalFactorValues <- function(x, prefix) {
  if (!is.matrix(x))
    x <- matrix(x, nrow = 1)
  stats::setNames(as.data.frame(unname(x)), paste0(prefix, seq_len(ncol(x))))
}

.doeAnalysisCanonicalTables <- function(jaspResults, dependent, options, ready) {
  if (options[["designType"]] != "responseSurfaceDesign" || !options[["canonicalAnalysis"]])
    return()
  for (dep in dependent) {
    if (!is.null(jaspResults[[dep]][["canonicalAnalysis"]]))
      next
    container <- createJaspContainer(title = gettext("Canonical Analysis"))
    container$dependOn(options = c("canonicalAnalysis", "ridgeAnalysis", "ridgeAnalysisMaxRadius", "ridgeAnalysisStep", "ridgeAnalysisGoal",
                                   .doeAnalysisBaseDependencies()))
    container$position <- 5
    jaspResults[[dep]][["canonicalAnalysis"]] <- container

    stationaryTable <- createJaspTable(gettext("Stationary Point"))
    stationaryTable$position <- 1
    stationaryTable$addCitation(.doeCanonicalCitation())
    container[["stationaryPoint"]] <- stationaryTable
    if (!ready || is.null(jaspResults[[dep]][["doeResultCoded"]]) || jaspResults[[dep]]$getError())
      next

    analysis <- .doeCanonicalForResponse(jaspResults, dep, options)
    if (!is.null(analysis[["error"]])) {
      stationaryTable$setError(gettextf("Canonical analysis is not available: %s", analysis[["error"]]))
      next
    }
    .doeCanonicalStationaryTable(stationaryTable, analysis)
    .doeCanonicalEigenTable(container, analysis)
    if (options[["ridgeAnalysis"]])
      .doeRidgeAnalysisTable(container, analysis, options)
  }
}

.doeCanonicalStationaryTable <- function(table, analysis) {
  surface    <- analysis[["surface"]]
  stationary <- analysis[["stationary"]]
  factors    <- surface[["factors"]]

  table$addColumnInfo(name = "type", title = gettext("Type"), type = "string")
  .doeCanonicalFactorColumns(table, factors)
  table$addColumnInfo(name = "fit", title = gettext("Predicted response"), type = "number")
  table$addColumnInfo(name = "se",  title = gettext("Standard error"), type = "number")

  row <- cbind(data.frame(type = .doeCanonicalTypeLabel(stationary[["type"]])),
               .doeCanonicalFactorValues(stationary[["x0"]], "coded"),
               .doeCanonicalFactorValues(stationary[["x0Uncoded"]], "uncoded"),
               data.frame(fit = stationary[["fit"]], se = stationary[["se"]]))
  table$setData(row)

  table$addFootnote(gettext("The stationary point is where all first derivatives of the fitted second-order surface are zero. All eigenvalues negative: maximum; all positive: minimum; mixed signs: saddle point (see the eigenanalysis)."))
  if (stationary[["type"]] == "stationaryRidge")
    table$addFootnote(gettext("An eigenvalue is zero: the stationary points form a line or plane (stationary ridge). The one closest to the design center is shown."))
  if (stationary[["type"]] == "risingRidge")
    table$addFootnote(gettext("An eigenvalue is zero and the surface has no stationary point: the response keeps rising or falling along the corresponding eigenvector (rising or falling ridge). Use the ridge analysis or the contour plots to explore the surface."))
  if (stationary[["outside"]])
    table$addFootnote(gettext("The stationary point lies outside the range of the runs for at least one factor, so its location and predicted response are extrapolations."),
                      symbol = gettext("Warning:"))
  if (any(stationary[["small"]]))
    table$addFootnote(gettext("At least one eigenvalue is close to zero (see the eigenanalysis): the location of the stationary point is poorly determined."))
  if (is.na(stationary[["se"]]) && !is.na(stationary[["fit"]]))
    table$addFootnote(gettext("The standard error cannot be calculated: the model has no degrees of freedom for error."))
  .doeCanonicalModelFootnotes(table, analysis)
}

.doeCanonicalModelFootnotes <- function(table, analysis) {
  surface <- analysis[["surface"]]
  if (length(surface[["missingTerms"]]) > 0)
    table$addFootnote(gettextf("The model does not contain all squared terms and two-factor interactions of the continuous factors. The analysis describes the fitted surface, in which these terms are zero: %s.",
                               paste(.doeFormatTermLabels(surface[["missingTerms"]]), collapse = ", ")))
  if (length(analysis[["notInModel"]]) > 0)
    table$addFootnote(gettextf("Continuous factors that are not in the model do not change the fitted response and are left out: %s.",
                               paste(analysis[["notInModel"]], collapse = ", ")))
  if (length(surface[["discrete"]]) > 0)
    table$addFootnote(gettextf("The analysis is over the continuous factors. The predicted response is averaged over the levels of the discrete factors and blocks (%s).",
                               paste(surface[["discrete"]], collapse = ", ")))
  if (length(surface[["covariates"]]) > 0)
    table$addFootnote(gettextf("Covariates are held at their mean (%s).", paste(surface[["covariates"]], collapse = ", ")))
}

.doeCanonicalEigenTable <- function(container, analysis) {
  stationary <- analysis[["stationary"]]
  factors    <- analysis[["surface"]][["factors"]]
  table <- createJaspTable(gettext("Eigenanalysis"))
  table$position <- 2
  table$addCitation(.doeCanonicalCitation())
  container[["eigenanalysis"]] <- table

  table$addColumnInfo(name = "axis", title = gettext("Canonical axis"), type = "string")
  table$addColumnInfo(name = "eigenvalue", title = gettext("Eigenvalue"), type = "number")
  for (i in seq_along(factors))
    table$addColumnInfo(name = paste0("vector", i), title = factors[i], type = "number", overtitle = gettext("Eigenvector (coded units)"))

  axes <- paste0("w", seq_along(factors))
  rows <- cbind(data.frame(axis = axes, eigenvalue = stationary[["eigenvalues"]]),
                stats::setNames(as.data.frame(t(stationary[["eigenvectors"]])), paste0("vector", seq_along(factors))))
  table$setData(rows)

  if (stationary[["type"]] == "risingRidge")
    table$addFootnote(gettext("Each eigenvalue is the curvature of the fitted surface along its eigenvector, in coded units: negative curves down, positive curves up and zero means no curvature. The sign of an eigenvector is arbitrary."))
  else
    table$addFootnote(gettext("Canonical form of the fitted surface: predicted response = predicted response at the stationary point + \u03A3 eigenvalue \u00D7 w\u00B2, where w is the distance from the stationary point along the eigenvector, in coded units. The size of an eigenvalue shows how fast the response changes along its axis. The sign of an eigenvector is arbitrary."))
  if (any(stationary[["small"]]))
    table$addFootnote(gettextf("The eigenvalue of %1$s is close to zero (below %2$s of the largest absolute eigenvalue): the surface is nearly flat along this axis (ridge system).",
                               paste(axes[stationary[["small"]]], collapse = ", "), paste0(100 * .doeCanonicalEigenvalueSmall, "%")))
}

.doeRidgeAnalysisTable <- function(container, analysis, options) {
  surface <- analysis[["surface"]]
  factors <- surface[["factors"]]
  goal    <- options[["ridgeAnalysisGoal"]]
  table   <- createJaspTable(gettext("Ridge Analysis"))
  table$position <- 3
  table$dependOn(options = c("ridgeAnalysis", "ridgeAnalysisMaxRadius", "ridgeAnalysisStep", "ridgeAnalysisGoal"))
  table$addCitation(.doeCanonicalCitation())
  container[["ridgeAnalysis"]] <- table

  table$addColumnInfo(name = "radius", title = gettext("Radius"), type = "number")
  .doeCanonicalFactorColumns(table, factors)
  table$addColumnInfo(name = "fit", title = gettext("Predicted response"), type = "number")
  table$addColumnInfo(name = "se",  title = gettext("Standard error"), type = "number")

  maxRadius <- options[["ridgeAnalysisMaxRadius"]]
  radii     <- seq(0, maxRadius, by = options[["ridgeAnalysisStep"]])
  if (maxRadius - radii[length(radii)] > 1e-8 * maxRadius)
    radii <- c(radii, maxRadius)
  path <- .doeRidgePath(surface, radii, goal)

  rows <- cbind(data.frame(radius = path[["radius"]]),
                .doeCanonicalFactorValues(path[["x"]], "coded"),
                .doeCanonicalFactorValues(.doeCanonicalUncode(path[["x"]], analysis[["coding"]], factors), "uncoded"),
                data.frame(fit = path[["fit"]], se = path[["se"]]))
  table$setData(rows)

  table$addFootnote(if (goal == "maximize") {
    gettext("For each radius, the factor settings with the highest predicted response on the sphere of that radius around the design center (0 in coded units). The radius is measured in coded units.")
  } else {
    gettext("For each radius, the factor settings with the lowest predicted response on the sphere of that radius around the design center (0 in coded units). The radius is measured in coded units.")
  })
  runRadius <- surface[["runRadius"]]
  if (any(path[["radius"]] > runRadius * (1 + 1e-8)))
    table$addFootnote(gettextf("Radii larger than %s, the largest distance of a run from the design center, extrapolate beyond the experimental region.",
                               .doeFormatOptimizerValue(runRadius)), symbol = gettext("Warning:"))
  if (any(path[["nonUnique"]]))
    table$addFootnote(gettext("At some radii the optimum is not unique: other points on the sphere give the same predicted response. One of them is shown."))
  if (all(is.na(path[["se"]])))
    table$addFootnote(gettext("Standard errors cannot be calculated: the model has no degrees of freedom for error."))
}

# the two functions below are taken from https://rpubs.com/RatherBit/102428

.PRESS <- function(linear.model) {
  #' calculate the predictive residuals
  pr <- residuals(linear.model) / (1 - lm.influence(linear.model)$hat)
  #' calculate the PRESS
  PRESS <- sum(pr^2)

  return(PRESS)
}

.pred_r_squared <- function(linear.model) {
  #' Use anova() to get the sum of squares for the linear model
  lm.anova <- anova(linear.model)
  #' Calculate the total sum of squares
  tss <- sum(lm.anova$"Sum Sq")
  # Calculate the predictive R^2
  pred.r.squared <- 1 - .PRESS(linear.model) / (tss)
  pred.r.squared <- max(0, pred.r.squared) # no negative values

  return(pred.r.squared)
}

# The function below are duplicates from jaspAnova

.reorderModelTerms <- function(options) {
  if (length(options$modelTerms) > 0) {
    fixedFactors <- list()
    continuousFactorsFactorial <- list()

    k <- 1
    l <- 1

    for (i in 1:length(options$modelTerms)) {
      if (sum(unlist(options$modelTerms[[i]]$components) %in% options$continuousFactorsFactorial) > 0) {
        continuousFactorsFactorial[[k]] <- options$modelTerms[[i]]
        k <- k + 1
      } else {
        fixedFactors[[l]] <- options$modelTerms[[i]]
        l <- l + 1
      }
    }

    if (length(continuousFactorsFactorial) > length(options$continuousFactorsFactorial)) {
      modelTerms <- options$modelTerms
      interactions <- TRUE
    } else {
      modelTerms <- c(fixedFactors, continuousFactorsFactorial)
      modelTerms <- modelTerms[match(modelTerms, options$modelTerms)]
      interactions <- FALSE
    }
  } else {
    modelTerms <- list()
    interactions <- FALSE
  }

  list(modelTerms = modelTerms, interactions = interactions)
}

.modelFormula <- function(modelTerms, options, dependent) {
  dependent.normal <- dependent
  dependent.base64 <- dependent

  terms.base64 <- c()
  terms.normal <- c()

  for (term in modelTerms) {
    components <- unlist(term$components)
    term.base64 <- paste(components, collapse = ":", sep = "")
    term.normal <- paste(components, collapse = " \u273B ", sep = "")

    terms.base64 <- c(terms.base64, term.base64)
    terms.normal <- c(terms.normal, term.normal)
  }

  model.def <- paste(dependent.base64, "~", paste(terms.base64, collapse = "+"))

  list(model.def = model.def, terms.base64 = terms.base64, terms.normal = terms.normal)
}
