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

#' Kriging and Bayesian Optimization
#'
#' Kriging and Bayesian optimization finds good settings of a simulator (computer experiment) or of an expensive process with few runs. A Kriging model (Gaussian process) is fitted to the runs in the data. It predicts the response at untried settings together with the uncertainty of that prediction. An acquisition function weighs a high predicted response against a high uncertainty and suggests the next run(s). Run the suggested settings, add the results as new rows to the data, and the analysis updates: the model is refitted and new runs are suggested. Start with a space-filling design, e.g. a Latin hypercube, of about 10 runs per input.
#' 
#' The inputs are scaled to [0, 1] over the search region before the model is fitted by maximum likelihood. The model can be checked by leave-one-out cross-validation: each run is predicted from the other runs. A common rule is to stop when the expected improvement of the suggested run is small compared with the range of the response, e.g. below 1%.
#'
#' @param acquisitionFunction, The criterion that selects the next run among all settings in the search region.
#' \itemize{
#'   \item \code{"expectedImprovement"}: The expected amount by which a run at that setting improves on the best value so far (Jones, Schonlau & Welch, 1998). The best value so far is taken over the runs inside the search region that satisfy the linear constraints; if there is no such run, the best predicted mean in the feasible part of the search region is used. The expected improvement is large where the predicted response is good or where the prediction is uncertain, and zero at the runs of a model without nugget.
#'   \item \code{"upperConfidenceBound"}: Predicted mean plus β times the prediction standard deviation (for minimization: the lower bound, mean minus β times the standard deviation, is minimized). Larger β favours exploration. β multiplies the standard deviation itself; some texts multiply it by the square root of β instead.
#' }
#' @param acquisitionPlot, The acquisition function over the plotted inputs, with the suggested run(s) as red diamonds. With more than two inputs, the plot shows the slice through the first suggestion. Settings that violate the constraints are greyed out. Further suggestions are chosen after updating the model, so they need not be at maxima of this surface.
#'    Defaults to \code{TRUE}.
#' @param candidatePoints, Number of points of a random Latin hypercube in the search region at which the acquisition function is evaluated; points that violate the linear constraints are left out. When fewer than 100 points satisfy the constraints, further random points are drawn. The best candidates are then refined by a local optimizer. More points search more thoroughly but take longer.
#' @param constrainedSpacePlot, The search region of the plotted inputs with the region that violates the linear constraints shaded and the constraint boundaries dashed. With more than two inputs, the plot shows the slice through the first suggestion, and the runs are projected onto it. Runs are coloured by whether they satisfy the constraints themselves. Needs linear constraints and two inputs.
#'    Defaults to \code{FALSE}.
#' @param convergencePlot, The observed response per row and the best response so far, among the runs inside the search region that satisfy the linear constraints; other runs are shown as open points (excluded runs). A curve that has stopped improving for several runs suggests that the optimization has converged.
#'    Defaults to \code{TRUE}.
#' @param covarianceType, How the correlation between two runs decreases with their distance. It determines how smooth the predicted surface is.
#' - **Matérn 5/2**: Twice differentiable surface; a good default for physical simulators.
#' - **Matérn 3/2**: Once differentiable, rougher surface.
#' - **Gaussian**: Squared exponential; infinitely smooth surface. Can be numerically unstable with many runs.
#' - **Exponential**: Continuous but not differentiable, very rough surface.
#' @param dashboardPlot, One figure with the predicted mean, the acquisition function, the infill path and the convergence plot.
#'    Defaults to \code{FALSE}.
#' @param eiExploration, Minimum improvement ξ, in units of the response, that counts as improvement. Choose it small compared with the range of the response, e.g. about 1% of it; 0 gives the plain expected improvement. Larger values favour exploration of uncertain regions over refinement near the best run.
#' @param goal, Whether the response should be maximized or minimized.
#' @param hyperparameterTable, The estimated range (length-scale) θ of each input, in original units and relative to the search region. A large range means that the response changes slowly along that input; a small range means the input has a strong or wiggly effect.
#'    Defaults to \code{TRUE}.
#' @param infillPathPlot, The runs in the plotted inputs, coloured as initial design or later runs (see Number of initial runs). Arrows connect the later runs in row order and end in the suggested next run(s). With one input, the vertical axis is the row number.
#'    Defaults to \code{FALSE}.
#' @param inputs, The continuous input variables (factors) of the simulator or process. Rows with a missing value of the response or an input are left out.
#' @param leaveOneOutTable, How well the model predicts each run from the other runs: root mean squared error (RMSE), Q² (like R², 1 is perfect) and a summary of the standardized residuals, which should look like a standard normal sample if the prediction uncertainty is realistic.
#'    Defaults to \code{FALSE}.
#' @param linearConstraints, Linear inequality constraints on the inputs that suggested runs must satisfy, e.g. settings that are not allowed together. Write each constraint with the input names, numbers, +, -, * and / and one comparison (<= or >=), and separate several constraints by semicolons, e.g. x1 + x2 <= 5; 2*x1 - x2 >= -1. Names with spaces or symbols, and names that are numbers, can be written between backticks, e.g. `Feed rate` <= 200. Use a point as decimal separator. Empty: no constraints.
#' @param nuggetEstimate, Estimate a nugget, the variance of random noise in the response, for noisy simulations or physical experiments; repeated runs are then possible. Without a nugget, the model passes exactly through the observed responses, as is appropriate for a deterministic simulator. With a nugget, the expected improvement is computed relative to the best predicted mean at the runs instead of the best observed response. A nugget also helps when the model cannot be fitted because runs lie very close to each other.
#'    Defaults to \code{FALSE}.
#' @param numberOfInitialRuns, Number of rows at the top of the data that form the initial design, e.g. a Latin hypercube; the later rows are runs added by the optimization. Used to distinguish them in the infill path and convergence plots. With 0, all runs are shown alike.
#' @param numberOfSuggestions, Number of runs to suggest at once, e.g. to run them in parallel. The first run maximizes the acquisition function. Each further run is found after adding the previous suggestion to the data with its predicted mean as response (kriging believer strategy). This lowers the uncertainty near the previous suggestion, which moves the expected improvement elsewhere; the confidence bound changes less, so its suggestions can lie close together. Suggestions keep a distance of at least 0.02 from the runs and from each other, in inputs scaled to [0, 1] over the search region, and fewer runs are suggested when no such setting is left.
#' @param observedVsPredictedPlot, Each run's observed response against its prediction from the other runs, with 95% intervals. Points close to the diagonal indicate a good model.
#'    Defaults to \code{FALSE}.
#' @param plotGridPoints, Number of points per axis at which the model is evaluated for the surface plots.
#' @param plotHorizontalInput, Input on the horizontal axis of the surface, acquisition, infill path and constraint plots.
#' @param plotOtherInputsAt, With more inputs than plot axes, the predicted mean and standard deviation plots show a slice of the model in which the other inputs are held at the settings of the best observed run (inside the search region and satisfying the constraints) or at the centre of the search region. The acquisition and constrained search space plots show the slice through the first suggested run. A note above the plots gives the values.
#' @param plotVerticalInput, Input on the vertical axis of the surface, acquisition, infill path and constraint plots. If it is the same as the input on the horizontal axis, the first other input is used. Not used with a single input, where the plots show curves.
#' @param predictedMeanPlot, The predicted response over the two plotted inputs, with the runs as white points. With one input: the predicted curve with a 95% band and the runs.
#'    Defaults to \code{TRUE}.
#' @param predictionSdPlot, The standard deviation of the predicted mean response, i.e. the uncertainty of the model. It is small near the runs and large in unexplored regions.
#'    Defaults to \code{FALSE}.
#' @param response, The measured or simulated outcome to optimize.
#' @param searchBounds, The search region in which runs are suggested: a lower and upper bound per input. Leave a field empty to use the smallest or largest observed value. The inputs are scaled to [0, 1] over this region.
#' @param trendType, The mean function of the model. With a constant trend (ordinary kriging), the model reverts to the overall mean far from the runs. With a linear trend in the inputs (universal kriging), it follows a plane; this needs one more run per input.
#' @param ucbBeta, Weight β of the prediction standard deviation in the confidence bound: mean ± β × SD.
#' @param ... options that are not an argument of this function: the options of an older version of the
#'   analysis, to be used together with `version`. They are upgraded to the options of this version.
#' @export
doeSurrogateOptimization <- function(
          data = NULL,
          version = "1",
          acquisitionFunction = "expectedImprovement",
          acquisitionPlot = TRUE,
          candidatePoints = 1000,
          constrainedSpacePlot = FALSE,
          convergencePlot = TRUE,
          covarianceType = "matern5_2",
          dashboardPlot = FALSE,
          eiExploration = 0.01,
          goal = "maximize",
          hyperparameterTable = TRUE,
          infillPathPlot = FALSE,
          inputs = list(types = list(), value = list()),
          leaveOneOutTable = FALSE,
          linearConstraints = "",
          nuggetEstimate = FALSE,
          numberOfInitialRuns = 0,
          numberOfSuggestions = 1,
          observedVsPredictedPlot = FALSE,
          plotGridPoints = 50,
          plotHeight = 320,
          plotHorizontalInput = list(types = "unknown", value = ""),
          plotOtherInputsAt = "bestObserved",
          plotVerticalInput = list(types = "unknown", value = ""),
          plotWidth = 480,
          predictedMeanPlot = TRUE,
          predictionSdPlot = FALSE,
          randomSeed = 555929,
          response = list(types = list(), value = ""),
          searchBounds = list(optionKey = "variable", types = list(), value = list()),
          seed = 1,
          setSeed = FALSE,
          trendType = "constant",
          ucbBeta = 2,
          ...) {

   options <- mget(setdiff(names(formals(sys.function())), "..."), envir = environment(), inherits = FALSE)
   options <- c(options, list(...))
   if (!all(nzchar(names(options))) || anyDuplicated(names(options)))
      stop("The extra options given to doeSurrogateOptimization must be named, each name once.")
   if (...length() > 0L && missing(version))
      stop("doeSurrogateOptimization has no option ", paste(names(list(...)), collapse = ", "), ". Options of an older version need the `version` they were written for.")
   options[["data"]] <- NULL
   options[["version"]] <- NULL


   if (!jaspBase::jaspResultsCalledFromJasp() && !is.null(data)) {
      jaspBase::storeDataSet(data)
   }

   optionsWithFormula <- c("covarianceType", "goal", "inputs", "plotHorizontalInput", "plotOtherInputsAt", "plotVerticalInput", "response", "searchBounds", "trendType")
   for (name in optionsWithFormula) {
      if ((name %in% optionsWithFormula) && inherits(options[[name]], "formula")) options[[name]] = jaspBase::jaspFormula(options[[name]], data)   }

   # Options not given in the call get their default from the form, which can depend on the other options.
   options <- options[names(options) %in% names(match.call())[-1L]]
   return(jaspBase::runWrappedAnalysis("jaspQualityControl", "doeSurrogateOptimization", "doeSurrogateOptimization.qml", options, version, FALSE))
}