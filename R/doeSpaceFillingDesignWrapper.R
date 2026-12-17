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

#' Create Space-Filling Worksheet
#'
#' A space-filling design spreads a given number of runs evenly over the whole range of every factor. It is the design of choice for computer experiments, in which a deterministic simulation (for example a finite element, flow or process simulation) replaces the physical experiment, and for any study in which the response is expected to be strongly non-linear. This analysis creates a Latin hypercube design: the range of every factor is split into as many intervals of equal width as there are runs, and every interval of every factor contains exactly one run. The design can be displayed, checked with space-filling criteria and a plot, and saved as a worksheet. The results of the runs are typically analysed with a Kriging (Gaussian process) model.
#'
#' @param actualExporter, Check to save the design to the specified file.
#'    Defaults to \code{FALSE}.
#' @param codedOutput, Show and save the factor levels on the unit interval from 0 (low) to 1 (high), instead of in the units of the factors. Note that these are not the coded levels −1 and +1 of factorial designs. Applies to the design table, the space-filling plot and the saved worksheet.
#'    Defaults to \code{FALSE}.
#' @param designCriteriaTable, Show the smallest Euclidean distance between two runs and the largest absolute correlation between two factors, both computed with every factor scaled to the unit interval [0, 1]. A good space-filling design has a large minimum distance and correlations near 0. For a maximin design, the values of the random Latin hypercube from which the search started are shown as well.
#'    Defaults to \code{TRUE}.
#' @param displayDesign, Display the design table in the output.
#'    Defaults to \code{TRUE}.
#' @param exportDesignFile, Option to save the design as a .csv file with the run order, the standard order, one column per factor (with the factor names) and an empty response column. Specify a name and path for the file or use the browse option.
#' @param factors, Set the names and the low and high values of the factors. The low value must be smaller than the high value.
#' @param lhsPointPosition, Select where the run lies within its interval of each factor.
#' \itemize{
#'   \item \code{"random"}: A random position within the interval, as in Latin hypercube sampling.
#'   \item \code{"midpoint"}: The midpoint of the interval (centred Latin hypercube). The factor levels are then the N equally spaced values (i − 0.5) / N on the unit interval [0, 1], which are easier to set.
#' }
#' @param lhsType, Select how the Latin hypercube is constructed.
#' \itemize{
#'   \item \code{"random"}: A random Latin hypercube (McKay, Beckman, & Conover, 1979): every factor gets an independent random permutation of the N intervals.
#'   \item \code{"maximin"}: Start from a random Latin hypercube and increase the smallest distance between two runs (maximin criterion; Johnson, Moore, & Ylvisaker, 1990). In every iteration, the values of two runs are swapped in one factor, which keeps the design a Latin hypercube; a swap is kept if it increases the smallest distance, or keeps it and reduces the number of pairs of runs at or near that distance (the φp criterion of Morris & Mitchell, 1995). The smallest distance never gets worse than that of the random start.
#' }
#' @param maximinIterations, Number of swaps that are tried. More iterations give a better spread, but take longer for designs with many runs.
#' @param numberOfFactors, Set the number of continuous factors (inputs) in the design.
#' @param numberOfRuns, Set the number of runs N. The range of every factor is split into N intervals of equal width, each of which contains exactly one run. About 10 runs per factor is a common starting point.
#' @param runOrder, Whether to sort the runs by run order or by standard order, in the design table and in the saved worksheet.
#' \itemize{
#'   \item \code{"runOrderRandom"}: Sort the runs in the order in which they were generated, which is random by construction. For a deterministic simulation the order in which the runs are carried out does not matter.
#'   \item \code{"runOrderStandard"}: Sort the runs by increasing level of the first factor.
#' }
#' @param spaceFillingPlot, Scatter plot of the runs for pairs of factors. The dashed lines are the boundaries of the N intervals of each factor, so every row and every column of the grid contains exactly one run. With more than 50 runs, only the limits of the factors are drawn, as the grid would hide the runs.
#'    Defaults to \code{TRUE}.
#' @param spaceFillingPlotHorizontalFactor, Number of the factor on the horizontal axis.
#' @param spaceFillingPlotType, Select which pairs of factors are plotted.
#' \itemize{
#'   \item \code{"allPairs"}: A scatter-plot matrix with one panel for every pair of factors (up to 6 factors).
#'   \item \code{"selectedPair"}: One scatter plot of the two selected factors, given by their number in the factors table (1 for A, 2 for B, ...).
#' }
#' @param spaceFillingPlotVerticalFactor, Number of the factor on the vertical axis.
#' @param ... options that are not an argument of this function: the options of an older version of the
#'   analysis, to be used together with `version`. They are upgraded to the options of this version.
#' @export
doeSpaceFillingDesign <- function(
          data = NULL,
          version = "1",
          actualExporter = FALSE,
          codedOutput = FALSE,
          designCriteriaTable = TRUE,
          displayDesign = TRUE,
          exportDesignFile = "",
          factors = list(list(levels = list("Row 0", "Row 1"), name = "data 1", values = list("A", "B")), list(levels = list("Row 0", "Row 1"), name = "data 2", values = list(0, 0)), list(levels = list("Row 0", "Row 1"), name = "data 3", values = list(1, 1))),
          lhsPointPosition = "random",
          lhsType = "random",
          maximinIterations = 1000,
          numberOfFactors = 2,
          numberOfRuns = 10,
          plotHeight = 320,
          plotWidth = 480,
          randomSeed = 561307,
          runOrder = "runOrderRandom",
          seed = 1,
          setSeed = FALSE,
          spaceFillingPlot = TRUE,
          spaceFillingPlotHorizontalFactor = 1,
          spaceFillingPlotType = "allPairs",
          spaceFillingPlotVerticalFactor = 2,
          ...) {

   options <- mget(setdiff(names(formals(sys.function())), "..."), envir = environment(), inherits = FALSE)
   options <- c(options, list(...))
   if (!all(nzchar(names(options))) || anyDuplicated(names(options)))
      stop("The extra options given to doeSpaceFillingDesign must be named, each name once.")
   if (...length() > 0L && missing(version))
      stop("doeSpaceFillingDesign has no option ", paste(names(list(...)), collapse = ", "), ". Options of an older version need the `version` they were written for.")
   options[["data"]] <- NULL
   options[["version"]] <- NULL


   if (!jaspBase::jaspResultsCalledFromJasp() && !is.null(data)) {
      jaspBase::storeDataSet(data)
   }

   optionsWithFormula <- c("factors")
   for (name in optionsWithFormula) {
      if ((name %in% optionsWithFormula) && inherits(options[[name]], "formula")) options[[name]] = jaspBase::jaspFormula(options[[name]], data)   }

   # Options not given in the call get their default from the form, which can depend on the other options.
   options <- options[names(options) %in% names(match.call())[-1L]]
   return(jaspBase::runWrappedAnalysis("jaspQualityControl", "doeSpaceFillingDesign", "doeSpaceFillingDesign.qml", options, version, FALSE))
}