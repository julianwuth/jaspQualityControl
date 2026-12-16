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

#' Analyse Taguchi Design
#'
#' Analyses a Taguchi (robust parameter) design: an orthogonal array of control factors in which every run is measured several times, as replicates or under the conditions of an outer array of noise factors. For every run the measurements are summarized in a signal-to-noise (S/N) ratio, which is large when the response is on target and insensitive to the noise. Response tables and main effects plots show the effect of each control factor on the S/N ratio and on the mean, and the optimal level of each factor is the level with the largest mean S/N ratio.
#'
#' @param anovaTable, Analysis of variance of the S/N ratios with the main effects of the control factors, with the percentage contribution of each factor to the total sum of squares. When the factors use all degrees of freedom of the array (a saturated design), no error term is left and only the sums of squares and contributions are shown.
#'    Defaults to \code{FALSE}.
#' @param factors, The columns with the levels of the control factors (the inner array). Their values are used as levels, e.g. 1, 2, 3 or low, high.
#' @param mainEffectsPlotMeans, The mean response at each level, one panel per factor. The dashed line is the overall average.
#'    Defaults to \code{TRUE}.
#' @param mainEffectsPlotSignalToNoise, The mean S/N ratio at each level, one panel per factor. The dashed line is the overall average. The steeper the line, the larger the effect of the factor.
#'    Defaults to \code{TRUE}.
#' @param optimalLevelsTable, The level with the largest mean S/N ratio for each factor, and the S/N ratio and mean predicted at this combination of levels with the additive model.
#'    Defaults to \code{TRUE}.
#' @param responseTableMeans, The mean response at each level of each factor, with delta and rank.
#'    Defaults to \code{TRUE}.
#' @param responseTableSignalToNoise, The mean S/N ratio at each level of each factor, with delta (largest minus smallest level mean) and the rank of the factors by delta.
#'    Defaults to \code{TRUE}.
#' @param responses, The response columns: the measurements of each run, one column per replicate or noise condition (e.g. Y1, Y2, ... of the Taguchi worksheet). Each row is one run of the inner array.
#' @param runTable, For every run: the levels of the control factors, the S/N ratio, and the mean and standard deviation of its measurements.
#'    Defaults to \code{TRUE}.
#' @param signalToNoiseType, The goal for the response, which determines the S/N ratio. See the section on signal-to-noise ratios below.
#' \itemize{
#'   \item \code{"smallerTheBetter"}: −10 log10(Σy²/n): for responses with an ideal value of zero.
#'   \item \code{"largerTheBetter"}: −10 log10(Σ(1/y²)/n): for responses that should be as large as possible.
#'   \item \code{"nominalTheBest"}: 10 log10(ȳ²/s²): for responses with a target value when the standard deviation grows with the mean.
#'   \item \code{"nominalTheBestVarianceOnly"}: −10 log10(s²): for responses with a target value when the standard deviation does not depend on the mean.
#' }
#' @param ... options that are not an argument of this function: the options of an older version of the
#'   analysis, to be used together with `version`. They are upgraded to the options of this version.
#' @export
doeTaguchiAnalysis <- function(
          data = NULL,
          version = "1",
          anovaTable = FALSE,
          factors = list(types = list(), value = list()),
          mainEffectsPlotMeans = TRUE,
          mainEffectsPlotSignalToNoise = TRUE,
          optimalLevelsTable = TRUE,
          plotHeight = 320,
          plotWidth = 480,
          responseTableMeans = TRUE,
          responseTableSignalToNoise = TRUE,
          responses = list(types = list(), value = list()),
          runTable = TRUE,
          signalToNoiseType = "smallerTheBetter",
          ...) {

   options <- mget(setdiff(names(formals(sys.function())), "..."), envir = environment(), inherits = FALSE)
   options <- c(options, list(...))
   if (!all(nzchar(names(options))) || anyDuplicated(names(options)))
      stop("The extra options given to doeTaguchiAnalysis must be named, each name once.")
   if (...length() > 0L && missing(version))
      stop("doeTaguchiAnalysis has no option ", paste(names(list(...)), collapse = ", "), ". Options of an older version need the `version` they were written for.")
   options[["data"]] <- NULL
   options[["version"]] <- NULL


   if (!jaspBase::jaspResultsCalledFromJasp() && !is.null(data)) {
      jaspBase::storeDataSet(data)
   }

   optionsWithFormula <- c("factors", "responses")
   for (name in optionsWithFormula) {
      if ((name %in% optionsWithFormula) && inherits(options[[name]], "formula")) options[[name]] = jaspBase::jaspFormula(options[[name]], data)   }

   # Options not given in the call get their default from the form, which can depend on the other options.
   options <- options[names(options) %in% names(match.call())[-1L]]
   return(jaspBase::runWrappedAnalysis("jaspQualityControl", "doeTaguchiAnalysis", "doeTaguchiAnalysis.qml", options, version, FALSE))
}