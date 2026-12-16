#
# Copyright (C) 2013-2025 University of Amsterdam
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

# This is a generated file. Don't change it!

#' Create Optimal Worksheet
#'
#' An optimal (computer-generated) design is chosen by an algorithm from a list of candidate runs, so that a given model can be estimated well with a given number of runs. Use it when no standard design fits the problem: an unusual number of runs, a mix of continuous and discrete factors, factor combinations that cannot be run (constraints), or a special model. Specify the factors, the model that will be fitted, the number of runs and the optimality criterion. The candidate runs are all combinations of the candidate levels of the factors that satisfy the constraints; the design is found with Fedorov's exchange algorithm (R package AlgDesign). Analyse the results with 'Analyse Design'.
#'
#' @param actualExporter, Check to save the selected design to the specified file.
#'    Defaults to \code{FALSE}.
#' @param allowRepeatedRuns, Allow a candidate point to occur more than once in the design. Repeated runs estimate the pure error, and an optimal design often repeats some points instead of using poorer ones. Without repeated runs, the number of runs cannot exceed the number of candidate points.
#'    Defaults to \code{TRUE}.
#' @param candidateConstraints, Linear constraints that remove candidate points that cannot or should not be run. Write each constraint as a linear combination of continuous factor names (as entered in the factor table) compared with a number, e.g. 'A + B <= 1.5' or '2*A - C >= 0', and separate several constraints with a semicolon. Constraints use the units of the factor table (low and high levels) and can use <=, >=, < and >. Leave empty for no constraints.
#' @param categoricalNoLevels, Set the maximum number of levels of the discrete factors. If a discrete factor has fewer levels, leave the remaining level cells empty.
#' @param categoricalVariables, Set the names of the discrete factors and give the values for each level. Every level is a candidate level.
#' @param codedOutput, Display the factor levels in coded units instead of the given units.
#'    Defaults to \code{FALSE}.
#' @param continuousVariables, Set the name, the low and high level and the number of candidate levels of each continuous factor. The candidate levels are equally spaced from low to high; in coded units low is -1 and high is 1. Use 2 levels when the factor only needs a linear effect, and at least 3 levels for a quadratic model: squared terms are only included for factors with at least 3 candidate levels. More levels give the algorithm more choice, but make the candidate set larger.
#' @param displayDesign, Display the design table in the output. If a design table is shown in the options, one of its designs needs to be selected first.
#'    Defaults to \code{TRUE}.
#' @param exportDesignFile, Option to save the design as a .csv file. Specify a name and path for the file or use the browse option.
#' @param modelOrder, The model that will be fitted to the results. The design is optimized for this model, so choose the most complex model you expect to need.
#' \itemize{
#'   \item \code{"linear"}: Intercept and main effects.
#'   \item \code{"interactions"}: Intercept, main effects and all two-factor interactions.
#'   \item \code{"quadratic"}: Full second-order model: intercept, main effects, all two-factor interactions and the squared terms of the continuous factors with at least 3 candidate levels.
#' }
#' @param numberOfCategorical, Set the number of discrete factors, i.e. factors with a fixed set of named levels.
#' @param numberOfContinuous, Set the number of continuous factors, i.e. factors that can be set to any value between a low and a high level.
#' @param numberOfRuns, The number of runs of the design. It must be at least the number of model parameters (shown in the design summary); a few more runs allow the error variance and lack of fit to be estimated.
#' @param optimalityCriterion, The criterion that the design optimizes. See the background section below.
#' \itemize{
#'   \item \code{"dOptimal"}: Precise estimates of the model coefficients (smallest joint confidence region). Recommended for screening and for estimating effects.
#'   \item \code{"aOptimal"}: Smallest average variance of the coefficient estimates.
#'   \item \code{"iOptimal"}: Smallest average prediction variance over the candidate points. Recommended when the model will be used for prediction and optimization, e.g. in response surface studies.
#' }
#' @param optimizationRepeats, The number of times the exchange algorithm is started from a random design; the best design is kept. More starts make it more likely to find the best design, but take longer; very large searches are refused.
#' @param runOrder, Whether to sort the runs in the design by run order or standard order.
#' \itemize{
#'   \item \code{"runOrderRandom"}: Sort the runs in the randomized order in which they should be carried out.
#'   \item \code{"runOrderStandard"}: Sort the runs in standard (non-randomized) order.
#' }
#' @param ... options that are not an argument of this function: the options of an older version of the
#'   analysis, to be used together with `version`. They are upgraded to the options of this version.
#' @export
doeOptimalDesign <- function(
          data = NULL,
          version = "1",
          actualExporter = FALSE,
          allowRepeatedRuns = TRUE,
          candidateConstraints = "",
          categoricalNoLevels = 2,
          categoricalVariables = list(list(levels = list(), name = "data 1", values = list()), list(levels = list(), name = "data 2", values = list()), list(levels = list(), name = "data 3", values = list())),
          codedOutput = FALSE,
          continuousVariables = list(list(levels = list("Row 0", "Row 1", "Row 2"), name = "data 1", values = list("A", "B", "C")), list(levels = list("Row 0", "Row 1", "Row 2"), name = "data 2", values = list(-1, -1, -1)), list(levels = list("Row 0", "Row 1", "Row 2"), name = "data 3", values = list(1, 1, 1)), list(levels = list("Row 0", "Row 1", "Row 2"), name = "data 4", values = list(3, 3, 3))),
          displayDesign = TRUE,
          exportDesignFile = "",
          modelOrder = "quadratic",
          numberOfCategorical = 0,
          numberOfContinuous = 3,
          numberOfRuns = 15,
          optimalityCriterion = "dOptimal",
          optimizationRepeats = 10,
          plotHeight = 320,
          plotWidth = 480,
          randomSeed = 362966,
          runOrder = "runOrderRandom",
          seed = 1,
          setSeed = FALSE,
          ...) {

   options <- mget(setdiff(names(formals(sys.function())), "..."), envir = environment(), inherits = FALSE)
   options <- c(options, list(...))
   if (!all(nzchar(names(options))) || anyDuplicated(names(options)))
      stop("The extra options given to doeOptimalDesign must be named, each name once.")
   if (...length() > 0L && missing(version))
      stop("doeOptimalDesign has no option ", paste(names(list(...)), collapse = ", "), ". Options of an older version need the `version` they were written for.")
   options[["data"]] <- NULL
   options[["version"]] <- NULL


   if (!jaspBase::jaspResultsCalledFromJasp() && !is.null(data)) {
      jaspBase::storeDataSet(data)
   }

   optionsWithFormula <- c("categoricalVariables", "continuousVariables")
   for (name in optionsWithFormula) {
      if ((name %in% optionsWithFormula) && inherits(options[[name]], "formula")) options[[name]] = jaspBase::jaspFormula(options[[name]], data)   }

   # Options not given in the call get their default from the form, which can depend on the other options.
   options <- options[names(options) %in% names(match.call())[-1L]]
   return(jaspBase::runWrappedAnalysis("jaspQualityControl", "doeOptimalDesign", "doeOptimalDesign.qml", options, version, FALSE))
}