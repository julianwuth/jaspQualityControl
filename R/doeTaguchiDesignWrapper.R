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

#' Create Taguchi Worksheet
#'
#' A Taguchi design is a robust parameter design: the control factors are assigned to the columns of an orthogonal array (the inner array), and every run is measured several times, either as replicates or under the conditions of an outer array of noise factors. The settings of the control factors that make the response least sensitive to the noise are then found with the signal-to-noise ratios in 'Analyse Taguchi Design'. This worksheet lists the runs with empty response columns Y1, Y2, ... in which the measurements of each run are entered.
#'
#' @param actualExporter, Check to save the selected design to the specified file.
#'    Defaults to \code{FALSE}.
#' @param codedOutput, Display the factor levels in coded units instead of the given units.
#'    Defaults to \code{FALSE}.
#' @param displayDesign, Display the design table in the output. If a design table is shown in the options, one of its designs needs to be selected first.
#'    Defaults to \code{TRUE}.
#' @param exportDesignFile, Option to save the design as a .csv file. Specify a name and path for the file or use the browse option.
#' @param factors, Set the name of each control factor, the column of the array it is assigned to, and the label of each level, e.g. the factor settings. By default the factors are assigned to columns 1, 2, 3, ... Level 1 is the first level of the column in the array, level 2 the second, etc. In L18 only column 1 has two levels; the third level of a factor in that column is not used.
#' @param noiseArrayDesign, How the noise conditions are combined. The orthogonal array is the smallest orthogonal array of DoE.base that holds the noise factors, e.g. L4 for three two-level noise factors (a full factorial when there is no smaller array). The full factorial uses every combination of the noise levels.
#' @param noiseFactors, Set the names of the noise factors and the label of each level. Only used for an outer array of noise factors.
#' @param numberOfFactors, The number of control factors. The array must have at least this many columns.
#' @param numberOfNoiseFactors, The number of noise factors in the outer array.
#' @param numberOfNoiseLevels, The number of levels of every noise factor.
#' @param numberOfNoiseReplicates, The number of measurements of each run. Nominal-the-best signal-to-noise ratios need at least two.
#' @param outerArrayType, How each run of the inner array is measured. Every measurement gets its own response column Y1, Y2, ...
#' \itemize{
#'   \item \code{"replicates"}: Measure each run several times under the noise that occurs naturally.
#'   \item \code{"noiseArray"}: Measure each run under every condition of an outer array of noise factors, i.e. factors that vary in production or use but are controlled in the experiment (a crossed inner and outer array).
#' }
#' @param runOrder, Whether to sort the runs in the design by run order or standard order.
#' \itemize{
#'   \item \code{"runOrderRandom"}: Sort the runs in the randomized order in which they should be carried out.
#'   \item \code{"runOrderStandard"}: Sort the runs in standard (non-randomized) order.
#' }
#' @param taguchiArray, The orthogonal array to which the control factors are assigned (the inner array). The number gives the runs; the array must have at least as many columns as there are control factors. See the section on orthogonal arrays below.
#' @param ... options that are not an argument of this function: the options of an older version of the
#'   analysis, to be used together with `version`. They are upgraded to the options of this version.
#' @export
doeTaguchiDesign <- function(
          data = NULL,
          version = "1",
          actualExporter = FALSE,
          codedOutput = FALSE,
          displayDesign = TRUE,
          exportDesignFile = "",
          factors = list(list(levels = list("Row 0", "Row 1", "Row 2"), name = "data 1", values = list("A", "B", "C")), list(levels = list("Row 0", "Row 1", "Row 2"), name = "data 2", values = list("1", "2", "3")), list(levels = list("Row 0", "Row 1", "Row 2"), name = "data 3", values = list("1", "1", "1")), list(levels = list("Row 0", "Row 1", "Row 2"), name = "data 4", values = list("2", "2", "2"))),
          noiseArrayDesign = "orthogonalArray",
          noiseFactors = list(list(levels = list("Row 0", "Row 1"), name = "data 1", values = list("N1", "N2")), list(levels = list("Row 0", "Row 1"), name = "data 2", values = list("1", "1")), list(levels = list("Row 0", "Row 1"), name = "data 3", values = list("2", "2"))),
          numberOfFactors = 3,
          numberOfNoiseFactors = 2,
          numberOfNoiseLevels = 2,
          numberOfNoiseReplicates = 2,
          outerArrayType = "replicates",
          plotHeight = 320,
          plotWidth = 480,
          randomSeed = 698619,
          runOrder = "runOrderRandom",
          seed = 1,
          setSeed = FALSE,
          taguchiArray = "L8",
          ...) {

   options <- mget(setdiff(names(formals(sys.function())), "..."), envir = environment(), inherits = FALSE)
   options <- c(options, list(...))
   if (!all(nzchar(names(options))) || anyDuplicated(names(options)))
      stop("The extra options given to doeTaguchiDesign must be named, each name once.")
   if (...length() > 0L && missing(version))
      stop("doeTaguchiDesign has no option ", paste(names(list(...)), collapse = ", "), ". Options of an older version need the `version` they were written for.")
   options[["data"]] <- NULL
   options[["version"]] <- NULL


   if (!jaspBase::jaspResultsCalledFromJasp() && !is.null(data)) {
      jaspBase::storeDataSet(data)
   }

   optionsWithFormula <- c("factors", "noiseArrayDesign", "noiseFactors", "taguchiArray")
   for (name in optionsWithFormula) {
      if ((name %in% optionsWithFormula) && inherits(options[[name]], "formula")) options[[name]] = jaspBase::jaspFormula(options[[name]], data)   }

   # Options not given in the call get their default from the form, which can depend on the other options.
   options <- options[names(options) %in% names(match.call())[-1L]]
   return(jaspBase::runWrappedAnalysis("jaspQualityControl", "doeTaguchiDesign", "doeTaguchiDesign.qml", options, version, FALSE))
}