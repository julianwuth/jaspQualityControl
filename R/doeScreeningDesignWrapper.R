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

#' Create Screening Worksheet
#'
#' Create a screening design worksheet to identify the most influential factors from a large set with relatively few runs. Plackett-Burman designs screen two-level factors; definitive screening designs use three levels and can also detect curvature.
#' 
#' Which design fits depends on the number of factors, the expected shape of the response and where the experiment runs:
#' - Many factors (about 6 to 20 or more) and a mainly linear response: screen with a fractional factorial or Plackett-Burman design.
#' - Many factors and possible curvature: screen with a definitive screening design.
#' - Few factors (2 to 5) with curvature and an optimum to find: a central composite design if the extreme settings are safe, a Box-Behnken design if runs with all factors at their extremes must be avoided (see Create Response Surface Worksheet).
#' - A process that must be insensitive to strong noise: a Taguchi orthogonal array (robust parameter design).
#' - A computer simulation with a highly non-linear response: a space-filling Latin hypercube design.
#' 
#' Check 'Design selection guide' to get this recommendation for the entered number of factors.
#'
#' @param actualExporter, Check to save the selected design to the specified file.
#'    Defaults to \code{FALSE}.
#' @param categoricalFactors, Set the names and the two levels of the categorical factors. Level 1 is coded −1, level 2 is coded +1.
#' @param centerpoints, Number of centre runs added to each replicate (all continuous factors halfway between their low and high level). In a Plackett-Burman design they allow a test for curvature; a definitive screening design already has one centre run, and additional ones estimate the pure error. Not available with categorical factors.
#' @param codedOutput, Display the factor levels in coded units instead of the given units.
#'    Defaults to \code{FALSE}.
#' @param continuousFactors, Set the names and the low and high levels of the continuous factors. The centre level is halfway between them.
#' @param correlationMapPlot, Heat map of the absolute correlations between the columns of the main effects, the two-factor interactions and (for definitive screening designs) the squared terms, in coded units of the base design. A value of 0 means two effects are estimated independently, a value of 1 that they are completely aliased. For more than 12 factors only the main effects are shown.
#'    Defaults to \code{FALSE}.
#' @param designSelectionGuide, Show a table that recommends a design family for the entered number of factors (continuous and categorical together), the expected shape of the response and the environment of the experiment.
#'    Defaults to \code{FALSE}.
#' @param displayDesign, Display the design table in the output. If a design table is shown in the options, one of its designs needs to be selected first.
#'    Defaults to \code{TRUE}.
#' @param experimentEnvironment, Where the experiment runs: physical experiments in which the extreme factor settings are safe, physical experiments in which runs with all factors at their extremes must be avoided, physical experiments with strong noise where the process must be made robust, or deterministic computer simulations.
#' @param exportDesignFile, Option to save the design as a .csv file. Specify a name and path for the file or use the browse option.
#' @param numberOfFactors, Number of continuous factors. In a Plackett-Burman design they have two levels; in a definitive screening design three levels (low, centre and high), from 4 to 12 factors.
#' @param numberOfTwoLevelFactors, Number of categorical factors with two levels, such as two suppliers or two machine types. A definitive screening design takes up to 4 of them. Centre points cannot be added when there are categorical factors.
#' @param plackettBurmanRuns, Number of runs of the Plackett-Burman design: a multiple of 4 from 12 to 48 that is larger than the number of factors. Only the run sizes that fit the number of factors are offered. More runs than factors leave degrees of freedom to estimate the error.
#' @param replications, Number of replications of the whole design. Each replicate is randomized separately.
#' @param responseComplexity, The expected relation between the factors and the response: mainly linear (main effects, perhaps some interactions), with curvature and an optimum inside the region, or highly non-linear.
#' @param runOrder, Whether to sort the runs in the design by run order or standard order.
#' \itemize{
#'   \item \code{"runOrderRandom"}: Sort the runs in the randomized order in which they should be carried out.
#'   \item \code{"runOrderStandard"}: Sort the runs in standard (non-randomized) order.
#' }
#' @param screeningDesignType, Type of screening design: Plackett-Burman (two-level) or definitive screening (three-level).
#' \itemize{
#'   \item \code{"plackettBurman"}: Two-level design whose number of runs is a multiple of 4; estimates the main effects of up to one factor fewer than the number of runs. Run sizes that are a power of two (16 and 32) use non-regular designs (Box and Tyssedal for 16 runs, a cyclic design for 32 runs) instead of the regular fractional factorial; with up to 14 factors in 16 runs, no main effect is then completely aliased with a two-factor interaction. The regular fractions are available in Create Factorial Worksheet. The design summary shows how strongly the main effects of the chosen design are aliased with two-factor interactions.
#'   \item \code{"definitiveScreening"}: Three-level design with 4 to 12 continuous factors and 2k + 1 runs for an even number of factors k. For an odd number of factors, the design for one factor more is used without its last column, giving 2k + 3 runs, so that all main effects stay uncorrelated. Up to 4 two-level categorical factors can be added (Jones & Nachtsheim, 2013).
#' }
#' @param ... options that are not an argument of this function: the options of an older version of the
#'   analysis, to be used together with `version`. They are upgraded to the options of this version.
#' @export
doeScreeningDesign <- function(
          data = NULL,
          version = "1",
          actualExporter = FALSE,
          categoricalFactors = list(list(levels = list(), name = "data 1", values = list()), list(levels = list(), name = "data 2", values = list()), list(levels = list(), name = "data 3", values = list())),
          centerpoints = 0,
          codedOutput = FALSE,
          continuousFactors = list(list(levels = list("Row 0", "Row 1", "Row 2", "Row 3", "Row 4", "Row 5"), name = "data 1", values = list("A", "B", "C", "D", "E", "F")), list(levels = list("Row 0", "Row 1", "Row 2", "Row 3", "Row 4", "Row 5"), name = "data 2", values = list(-1, -1, -1, -1, -1, -1)), list(levels = list("Row 0", "Row 1", "Row 2", "Row 3", "Row 4", "Row 5"), name = "data 3", values = list(1, 1, 1, 1, 1, 1))),
          correlationMapPlot = FALSE,
          designSelectionGuide = FALSE,
          displayDesign = TRUE,
          experimentEnvironment = "physicalSafeExtremes",
          exportDesignFile = "",
          numberOfFactors = 6,
          numberOfTwoLevelFactors = 0,
          plackettBurmanRuns = "12",
          plotHeight = 320,
          plotWidth = 480,
          randomSeed = 440608,
          replications = 1,
          responseComplexity = "linear",
          runOrder = "runOrderRandom",
          screeningDesignType = "plackettBurman",
          seed = 1,
          setSeed = FALSE,
          ...) {

   options <- mget(setdiff(names(formals(sys.function())), "..."), envir = environment(), inherits = FALSE)
   options <- c(options, list(...))
   if (!all(nzchar(names(options))) || anyDuplicated(names(options)))
      stop("The extra options given to doeScreeningDesign must be named, each name once.")
   if (...length() > 0L && missing(version))
      stop("doeScreeningDesign has no option ", paste(names(list(...)), collapse = ", "), ". Options of an older version need the `version` they were written for.")
   options[["data"]] <- NULL
   options[["version"]] <- NULL


   if (!jaspBase::jaspResultsCalledFromJasp() && !is.null(data)) {
      jaspBase::storeDataSet(data)
   }

   optionsWithFormula <- c("categoricalFactors", "continuousFactors", "experimentEnvironment", "plackettBurmanRuns", "responseComplexity")
   for (name in optionsWithFormula) {
      if ((name %in% optionsWithFormula) && inherits(options[[name]], "formula")) options[[name]] = jaspBase::jaspFormula(options[[name]], data)   }

   # Options not given in the call get their default from the form, which can depend on the other options.
   options <- options[names(options) %in% names(match.call())[-1L]]
   return(jaspBase::runWrappedAnalysis("jaspQualityControl", "doeScreeningDesign", "doeScreeningDesign.qml", options, version, FALSE))
}