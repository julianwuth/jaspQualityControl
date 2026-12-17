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

#' Analyse Design
#'
#' The purpose of analysing factorial and response surface designs is to identify influential factors and optimal response conditions. The analysis shows which factors significantly affect the response and how they interact. This allows to systematically optimize processes and improve product quality.
#'
#' @param blocksFactorial, The column corresponding to the blocks in the design. The difference between a block variable and a discrete factor is that the blocks will not be analysed for interaction effects and are excluded from effect plots.
#' @param blocksResponseSurface, The column corresponding to the blocks in the design. The difference between a block variable and a discrete factor is that the blocks will not be analysed for interaction effects and are excluded from effect plots.
#' @param canonicalAnalysis, Show the stationary point of the fitted surface, where all first derivatives are zero, in coded and uncoded units, with the predicted response and its standard error, and the eigenanalysis of the matrix B of the second-order coefficients (diagonal: squared terms; off-diagonal: half the two-factor interactions). All eigenvalues negative: the stationary point is a maximum; all positive: a minimum; mixed signs: a saddle point. An eigenvalue of zero means a ridge: a line or plane of stationary points (stationary ridge), or no stationary point at all (rising or falling ridge). Eigenvalues below 5% of the largest absolute eigenvalue are reported as close to zero: the surface is then nearly flat along that eigenvector and the stationary point is poorly determined. A note warns when the stationary point lies outside the range of the runs. Requires squared terms in the model; terms that the model leaves out count as zero, and models with terms of higher than second order in the continuous factors are not analysed.
#'    Defaults to \code{FALSE}.
#' @param codeFactors, Display the coefficients and equation in coded units. This means that the levels of continuous factors and of discrete factors with two levels are rescaled to lie between -1 and 1. Discrete factors with more than two levels are not rescaled: a factor with k levels enters the model with k-1 terms (sum-to-zero contrasts), as in uncoded units, and their low/high levels are not used. ANOVA, effect plots and model selection use coded units independently of this display option. Models must include the linear term for each square and all lower-order terms for each interaction.
#'    Defaults to \code{TRUE}.
#' @param codeFactorsManualTable, Enter the low and high level of each factor. Blocks and discrete factors with more than two levels are not rescaled to -1/1, so they have no low and high level ("Not available").
#' @param codeFactorsMethod, For the ordering of contrasts and to identify the alpha points in a response surface design, the low and high levels of all factors need to be specified. There are two options to handle this.
#' \itemize{
#'   \item \code{"automatic"}: Attempts to automatically detect the low and high levels by taking the minimum and maximum for continuous factors, and by ordering discrete factors alphabetically. For response surface designs, this might recognize alpha values as low/high levels. In this case, specify the cube levels manually. The Factor Coding table reports any non-identity coding used.
#'   \item \code{"manual"}: Shows all factors in the analysis to allow for manual specification of the low and high levels.
#' }
#' @param confirmationRuns, Compare confirmation runs, made at the best solution found (or at the manually set factor levels), with the model. For each response, the table shows the predicted response, the prediction interval for the mean of the m confirmation runs (variance σ²/m + SE(fit)²), m, the observed mean, the difference between the observed mean and the prediction, and whether the observed mean lies within the interval. An observed mean outside the interval suggests that the model does not predict the response well at these settings. Responses without observed values get the interval for a single run.
#'    Defaults to \code{FALSE}.
#' @param confirmationRunsValues, The observed values of the confirmation runs of each response, one value per run. Without a semicolon, commas or spaces separate the values and the decimal mark is a period (e.g., 449.5, 450.2); a comma between two digits (e.g., 449,5) is then ambiguous and gives an error. With a comma as the decimal mark, separate the values by semicolons; spaces also separate (e.g., 449,5; 450,2, or 449,5; for a single run). Thousands separators are not allowed. Leave the field empty for a response without confirmation runs.
#' @param continuousFactorsFactorial, The columns corresponding to the continuous factors in the design.
#' @param continuousFactorsResponseSurface, The columns corresponding to the continuous factors in the design.
#' @param contourSurfacePlot, Show contour (2D) or surface (3D) plots of the predicted response.
#'    Defaults to \code{FALSE}.
#' @param contourSurfacePlotHoldAt, The value at which continuous factors that are not on the axes of a plot are held (the slice of the surface that the plot shows). Covariates are always held at their mean; the prediction is averaged over the levels of the discrete factors and blocks.
#' \itemize{
#'   \item \code{"mean"}: The mean of the factor over the runs.
#'   \item \code{"optimum"}: Response surface designs only: the stationary point of the fitted second-order surface, in uncoded units (see Canonical analysis). It can lie outside the range of the runs; a note then says that the plots extrapolate.
#'   \item \code{"custom"}: Enter a value for each continuous factor, in uncoded units.
#' }
#' @param contourSurfacePlotHoldValues, The values at which the continuous factors are held, in uncoded units. A plot needs values for the factors that are not on its axes. A note says when a value lies outside the range of the runs.
#' @param contourSurfacePlotResponseDivision, Select the number of divisions of the response in the contour/surface plot.
#' @param contourSurfacePlotShowDesignPoints, Contour plots only: mark the runs of the design. When continuous factors are held at a value (the slice), only the runs whose held factors are at that value (within 0.1% of their range) are shown; runs at all levels of the discrete factors and blocks are shown.
#'    Defaults to \code{TRUE}.
#' @param contourSurfacePlotShowOptimum, Contour plots only: mark the stationary point of the fitted second-order surface (see Canonical analysis) with a diamond when it lies within the plotted range. It lies on the plotted slice only when the other continuous factors are held at the stationary point.
#'    Defaults to \code{FALSE}.
#' @param contourSurfacePlotType, Whether to show a 2D contour plot or a 3D surface plot.
#' \itemize{
#'   \item \code{"contourPlot"}: Two-dimensional plot with the predicted response shown as colored regions.
#'   \item \code{"surfacePlot"}: Three-dimensional plot of the predicted response.
#' }
#' @param contourSurfacePlotVariables, The continuous factors to plot. At least two are needed. A plot is shown for each pair of factors.
#' @param covariates, The columns corresponding to the covariates in the design. The difference between a covariate and a continuous factor is that the covariate will not be analysed for interaction effects and is excluded from effect plots.
#' @param curvatureTest, Factorial designs only. Tests whether the mean response at the center runs differs from what the factorial runs predict, which indicates curvature: at least one factor has a quadratic effect, but the test cannot tell which (Montgomery, 2020, Design and Analysis of Experiments, 10th ed., ch. 6). Center runs have all continuous factors at the middle of their low and high levels (0 in coded units), at any level of the discrete factors and blocks; the other runs must have all continuous factors at their low or high level. An indicator of the center runs is added to the model; its sum of squares (1 df) is tested against the error mean square of the model with the indicator. The table lists the number and mean response of the factorial and center runs. The indicator is not part of the other results. To estimate the quadratic effects, add axial runs and analyse the design as a response surface design.
#'    Defaults to \code{FALSE}.
#' @param dependentFactorial, The measured outcome variables of the process under investigation. Each response is analysed separately.
#' @param dependentResponseSurface, The measured outcome variables of the process under investigation. Each response is analysed separately.
#' @param designType, Select the type of experimental design you want to analyse.
#' - **Factorial design**: A factorial design is an experimental setup used to study the effects of multiple factors by varying them simultaneously. Each factor is tested at different levels and in different combinations with other factors. This design allows for the examination of both the main effects of each factor and the interactions between factors.
#' - **Response surface design**: A response surface design is an experimental framework used to optimize and understand the relationships between several explanatory variables and one or more response variables. Besides main effects and interactions, it allows to estimate squared terms, which describe the curvature of the response. This gives a detailed map of the response landscape, which helps to find optimal conditions.
#' @param effectsBarPlot, Show the effects of the model terms with their sign, as in the coefficients table: effect = 2 × coefficient in coded units, the change in the response when a term goes from its −1 to its +1 setting. Positive effects increase the response, negative effects decrease it. The terms are ordered by the size of their effect, as in the Pareto plot. Squared terms and terms of discrete factors with more than two levels have no effect and are not shown, nor are blocks and covariates. Also available for saturated models.
#'    Defaults to \code{FALSE}.
#' @param fixedFactorsFactorial, The columns corresponding to the discrete factors in the design.
#' @param fixedFactorsResponseSurface, The columns corresponding to the discrete factors in the design.
#' @param fourInOneResidualPlot, Show all of the above plots in a 2x2 matrix.
#'    Defaults to \code{FALSE}.
#' @param highestOrder, Include all main effects and all interactions up to the specified order. Uncheck to define the model terms manually.
#'    Defaults to \code{TRUE}.
#' @param histogramBinWidthType, Select the method used to calculate the bin widths of the residual histogram, or specify a manual number of bins.
#' @param histogramManualNumberOfBins, Number of bins when the bin width type is set to manual.
#' @param interactionPlot, Show one plot for each pair of factors: the mean of the response at each level of the first factor (horizontal axis), with one line per level of the second factor. Lines that are not parallel indicate an interaction. All plots share the response axis. The means are computed from the data, not from the model; level combinations without runs are left out, and center runs show up as a separate level and line (often a single point). The levels are shown equally spaced, whatever their values. With more than 6 factors, only the pairs of factors whose two-factor interaction is in the model are shown.
#'    Defaults to \code{FALSE}.
#' @param mainEffectsPlot, Show the mean of the response at each level of each factor (each distinct value of a continuous factor), with one panel per factor on a common response axis. The dashed line is the mean of all runs. The means are computed from the data, not from the model, so center runs show up as a separate level. In unbalanced designs, the means of a factor also reflect the levels of the other factors. The levels are shown equally spaced, whatever their values (e.g., the axial runs of a central composite design).
#'    Defaults to \code{FALSE}.
#' @param modelTerms, Allows manually defining the main effects and interactions in the model.
#' @param normalEffectsPlot, Show a normal probability plot of the standardized effects. The cutoff uses α = .05 independently of coefficient confidence intervals. For a saturated model (no error degrees of freedom) with orthogonal two-level effects of equal precision, the plot shows the effects with a reference line based on Lenth's (1989) approximate pseudo standard error, and effects larger than its margin of error are marked significant; other saturated models give an error.
#'    Defaults to \code{FALSE}.
#' @param optimizationDesirabilityHeatmap, Show a heatmap of the composite desirability over the search region of two continuous factors. The other factors are held at the best solution found, which is marked in red. Needs at least two continuous factors.
#'    Defaults to \code{FALSE}.
#' @param optimizationHeatmapGridPoints, Number of points per axis at which the composite desirability is calculated (10 to 200).
#' @param optimizationHeatmapHorizontalFactor, The continuous factor on the horizontal axis of the heatmap.
#' @param optimizationHeatmapVerticalFactor, The continuous factor on the vertical axis of the heatmap; it must differ from the factor on the horizontal axis.
#' @param optimizationIntervals, Predicted response at the selected (or manually set) factor levels, with the confidence interval for the mean response and the prediction interval for a single new run. Blocks are averaged out; covariates are held at their mean.
#'    Defaults to \code{FALSE}.
#' @param optimizationIntervalsLevel, Confidence level of the confidence and prediction intervals and of the intervals of the confirmation runs.
#' @param optimizationPlot, Show a matrix of plots with one column per factor. The top row shows the composite desirability, the other rows one per response. Each plot varies one factor while the other factors are held at the selected (or manually set) levels, which are marked in red.
#'    Defaults to \code{TRUE}.
#' @param optimizationPlotCustomParameters, Draw the optimization plot at manually entered factor levels instead of the best solution found. Enter a value for every factor; discrete factors need one of their observed levels.
#'    Defaults to \code{FALSE}.
#' @param optimizationPlotPredictionType, What the response rows of the optimization plot show: the predicted response or its individual desirability.
#' @param optimizationSearchRegion, Restrict the search of the continuous factors to a region, in the units of the data (uncoded). Enter a lower and an upper bound per factor; an empty bound is the observed minimum or maximum of the factor. Equal bounds hold the factor fixed at that value. Bounds outside the observed range are allowed, but the solution then extrapolates the model; a note says so. Each bound is one number. The decimal mark is a period, or a comma when the number has no period (e.g., 0,5). Thousands separators are not allowed: a number such as 1,000, whose comma could be either, gives an error. Discrete factors are always searched over all their levels.
#' @param optimizationSolutionTable, Show the optimizer settings per response and the best solution found: the factor levels with the highest composite desirability found, that desirability, and the predicted (fitted) responses at these levels.
#'    Defaults to \code{TRUE}.
#' @param order, The highest order of the interactions to include. For example, 2 includes all two-way interactions.
#' @param plotFitted, Show a plot of the residuals per fitted value.
#'    Defaults to \code{FALSE}.
#' @param plotHist, Show a histogram of the residuals.
#'    Defaults to \code{FALSE}.
#' @param plotNorm, Show a normal probability plot of the residuals.
#'    Defaults to \code{FALSE}.
#' @param plotPareto, Show a Pareto plot of the standardized effects. The cutoff uses α = .05 independently of coefficient confidence intervals. For a saturated model (no error degrees of freedom) with orthogonal two-level effects of equal precision, the plot shows the absolute effects with the margin of error based on Lenth's (1989) approximate pseudo standard error; other saturated models give an error.
#'    Defaults to \code{FALSE}.
#' @param plotRunOrder, Show a plot of the residuals per run order value.
#'    Defaults to \code{FALSE}.
#' @param responseOptimizerManualBounds, Use the entered lower and upper bounds instead of the minimum and maximum of the observed responses.
#'    Defaults to \code{FALSE}.
#' @param responseOptimizerManualTarget, Use the entered targets for the goals maximize and minimize instead of the maximum or minimum of the observed responses.
#'    Defaults to \code{FALSE}.
#' @param responsesResponseOptimizer, The responses to optimize. For each response, the individual desirability (between 0 and 1) is set by the goal, bounds, target and weight. The composite desirability is the weighted geometric mean of the individual desirabilities, with the importances (normalized to sum to 1) as weights.
#' @param ridgeAnalysis, For radii from 0 to the maximum radius in the given steps, show the factor settings on the sphere of that radius around the design center (in coded units) where the predicted response is highest or lowest, with the predicted response and its standard error. Useful when the stationary point is a saddle point or lies outside the experimental region. A note warns about radii beyond the run farthest from the design center.
#'    Defaults to \code{FALSE}.
#' @param ridgeAnalysisGoal, Whether to search for the highest (maximize) or lowest (minimize) predicted response on each sphere.
#' @param ridgeAnalysisMaxRadius, Largest radius of the ridge analysis, in coded units.
#' @param ridgeAnalysisStep, Increase of the radius from one row to the next, in coded units.
#' @param rsmPredefinedModel, Use one of the predefined models offered for analysing response surface designs. Uncheck to define the model terms manually.
#'    Defaults to \code{FALSE}.
#' @param rsmPredefinedTerms, The terms of the predefined model.
#' - **Linear**: Main effects only.
#' - **Linear and interaction terms**: Main effects and all two-way interactions.
#' - **Linear and squared terms**: Main effects and the squared terms of all continuous factors.
#' - **Full quadratic**: Main effects, all two-way interactions and the squared terms of all continuous factors.
#' @param squaredTerms, When analysing response surface designs, the continuous factors whose squared terms are included in the manually defined model.
#' @param squaredTermsCoded, Deprecated: ANOVA tests always use coded units. This option is retained for compatibility with saved analyses and has no effect.
#'    Defaults to \code{FALSE}.
#' @param stepwiseAlphaToRemove, Only used with the method Backward (p-value). Starting from the full model, each step removes the term with the largest p-value (partial F-test of the model with and without the term, in coded units), as long as that p-value is at least this alpha. The partial F-tests are used whatever sums of squares type the ANOVA table shows. A term is only removed when the model stays hierarchical: a main effect stays while an interaction or squared term that contains it is in the model, and lower-order interactions stay while a higher-order interaction contains them. Covariates can be removed; blocks always stay in the model. Terms whose columns are all aliased are removed before the selection. The full model needs degrees of freedom for error. The stepwise results table lists the removed terms with their p-values.
#' @param stepwiseMethodFactorial, Enter fits all specified terms. Backward, Forward and Stepwise select terms by AIC in coded units, independently of the coefficient display. Required linear terms are retained with squared terms. Backward (p-value) removes terms by their p-value, see 'Alpha to remove' in the Model section. The reported tests and intervals do not account for model selection.
#' \itemize{
#'   \item \code{"enter"} (default) : All predictors are entered into the model simultaneously.
#'   \item \code{"backward"}: Starting with the full model, predictors are removed sequentially based on AIC.
#'   \item \code{"backwardPValue"}: Starting with the full model, the term with the largest p-value is removed, one at a time, as long as that p-value is at least the alpha to remove.
#'   \item \code{"forward"}: Starting with the intercept-only model, predictors are entered sequentially based on AIC.
#'   \item \code{"both"}: Starting with the intercept-only model, predictors are entered or removed sequentially based on AIC, combining both forward addition and backward elimination at each step.
#' }
#' @param stepwiseMethodResponseSurface, Enter fits all specified terms. Backward, Forward and Stepwise select terms by AIC in coded units, independently of the coefficient display. Required linear terms are retained with squared terms. Backward (p-value) removes terms by their p-value, see 'Alpha to remove' in the Model section. The reported tests and intervals do not account for model selection.
#' \itemize{
#'   \item \code{"enter"} (default) : All predictors are entered into the model simultaneously.
#'   \item \code{"backward"}: Starting with the full model, predictors are removed sequentially based on AIC.
#'   \item \code{"backwardPValue"}: Starting with the full model, the term with the largest p-value is removed, one at a time, as long as that p-value is at least the alpha to remove.
#'   \item \code{"forward"}: Starting with the intercept-only model, predictors are entered sequentially based on AIC.
#'   \item \code{"both"}: Starting with the intercept-only model, predictors are entered or removed sequentially based on AIC, combining both forward addition and backward elimination at each step.
#' }
#' @param sumOfSquaresType, How the sum of squares of each term in the ANOVA table is calculated. The types differ in which other terms a term is adjusted for. In balanced designs with orthogonal (coded) terms, such as complete two-level factorial designs, all types give the same result. In unbalanced designs, e.g. with missing runs, covariates or squared terms, they can differ. The Model, Error and Total rows are the same for all types. See the description of the ANOVA table below.
#' - **Type I**: Sequential sums of squares: each term is adjusted only for the terms entered before it, so the results depend on the order of the terms. The term rows add up to the Model row.
#' - **Type II**: Each term is adjusted for all other terms, except for higher-order terms that contain it. For example, A is adjusted for B, but not for A✻B.
#' - **Type III**: Each term is adjusted for all other terms in the model, i.e. it measures what the term adds when it is entered last. Results for lower-order terms depend on how the factors are coded. When some coefficients are aliased, Type II sums of squares are shown instead.
#' @param surfacePlotHorizontalRotation, Rotation of the surface plot in the horizontal plane, in degrees.
#' @param surfacePlotVerticalRotation, Rotation of the surface plot in the vertical plane, in degrees.
#' @param tableAlias, Assign alias letters to the factors. Useful when factors have long names. The letters follow the order of the factors in the discrete and continuous factor lists, whatever the model terms. A factor named by a single capital letter keeps it, and no factor gets a letter that is the name of another column. The tables and effect plots list the aliases.
#'    Defaults to \code{TRUE}.
#' @param tableCoefficientsCi, Add confidence intervals for the effects and the coefficients to the coefficients table, based on the t-distribution with the error degrees of freedom. The interval for an effect is twice the interval for its coefficient in coded units. Standard error, t and p refer to the displayed coefficient, which can test a different hypothesis in uncoded units.
#'    Defaults to \code{FALSE}.
#' @param tableCoefficientsCiLevel, Confidence level of the intervals.
#' @param tableEquation, Display the regression coefficients as an equation predicting the response.
#'    Defaults to \code{TRUE}.
#' @param ... options that are not an argument of this function: the options of an older version of the
#'   analysis, to be used together with `version`. They are upgraded to the options of this version.
#' @export
doeAnalysis <- function(
          data = NULL,
          version = "1",
          blocksFactorial = list(types = list(), value = ""),
          blocksResponseSurface = list(types = list(), value = ""),
          canonicalAnalysis = FALSE,
          codeFactors = TRUE,
          codeFactorsManualTable = list(optionKey = "predictors", types = list(), value = list()),
          codeFactorsMethod = "automatic",
          confirmationRuns = FALSE,
          confirmationRunsValues = list(optionKey = "variable", types = list(), value = list()),
          continuousFactorsFactorial = list(types = list(), value = list()),
          continuousFactorsResponseSurface = list(types = list(), value = list()),
          contourSurfacePlot = FALSE,
          contourSurfacePlotHoldAt = "mean",
          contourSurfacePlotHoldValues = list(optionKey = "variable", types = list(), value = list()),
          contourSurfacePlotResponseDivision = 5,
          contourSurfacePlotShowDesignPoints = TRUE,
          contourSurfacePlotShowOptimum = FALSE,
          contourSurfacePlotType = "contourPlot",
          contourSurfacePlotVariables = list(types = list(), value = list()),
          covariates = list(types = list(), value = list()),
          curvatureTest = FALSE,
          dependentFactorial = list(types = list(), value = list()),
          dependentResponseSurface = list(types = list(), value = list()),
          designType = "factorialDesign",
          effectsBarPlot = FALSE,
          fixedFactorsFactorial = list(types = list(), value = list()),
          fixedFactorsResponseSurface = list(types = list(), value = list()),
          fourInOneResidualPlot = FALSE,
          highestOrder = TRUE,
          histogramBinWidthType = "sturges",
          histogramManualNumberOfBins = 30,
          interactionPlot = FALSE,
          mainEffectsPlot = FALSE,
          modelTerms = list(optionKey = "components", types = list(), value = list()),
          normalEffectsPlot = FALSE,
          optimizationDesirabilityHeatmap = FALSE,
          optimizationHeatmapGridPoints = 50,
          optimizationHeatmapHorizontalFactor = list(types = "unknown", value = ""),
          optimizationHeatmapVerticalFactor = list(types = "unknown", value = ""),
          optimizationIntervals = FALSE,
          optimizationIntervalsLevel = 0.95,
          optimizationPlot = TRUE,
          optimizationPlotCustomParameterValues = list(optionKey = "variable", types = list(), value = list()),
          optimizationPlotCustomParameters = FALSE,
          optimizationPlotPredictionType = "response",
          optimizationSearchRegion = list(optionKey = "variable", types = list(), value = list()),
          optimizationSolutionTable = TRUE,
          order = 2,
          plotFitted = FALSE,
          plotHeight = 320,
          plotHist = FALSE,
          plotNorm = FALSE,
          plotPareto = FALSE,
          plotRunOrder = FALSE,
          plotWidth = 480,
          responseOptimizerManualBounds = FALSE,
          responseOptimizerManualTarget = FALSE,
          responsesResponseOptimizer = list(optionKey = "variable", types = list(), value = list()),
          ridgeAnalysis = FALSE,
          ridgeAnalysisGoal = "maximize",
          ridgeAnalysisMaxRadius = 2,
          ridgeAnalysisStep = 0.25,
          rsmPredefinedModel = FALSE,
          rsmPredefinedTerms = "fullQuadratic",
          squaredTerms = list(types = list(), value = list()),
          squaredTermsCoded = FALSE,
          stepwiseAlphaToRemove = 0.1,
          stepwiseMethodFactorial = "enter",
          stepwiseMethodResponseSurface = "enter",
          sumOfSquaresType = "type3",
          surfacePlotHorizontalRotation = 330,
          surfacePlotVerticalRotation = 20,
          tableAlias = TRUE,
          tableCoefficientsCi = FALSE,
          tableCoefficientsCiLevel = 0.95,
          tableEquation = TRUE,
          ...) {

   options <- mget(setdiff(names(formals(sys.function())), "..."), envir = environment(), inherits = FALSE)
   options <- c(options, list(...))
   if (!all(nzchar(names(options))) || anyDuplicated(names(options)))
      stop("The extra options given to doeAnalysis must be named, each name once.")
   if (...length() > 0L && missing(version))
      stop("doeAnalysis has no option ", paste(names(list(...)), collapse = ", "), ". Options of an older version need the `version` they were written for.")
   options[["data"]] <- NULL
   options[["version"]] <- NULL


   if (!jaspBase::jaspResultsCalledFromJasp() && !is.null(data)) {
      jaspBase::storeDataSet(data)
   }

   optionsWithFormula <- c("blocksFactorial", "blocksResponseSurface", "codeFactorsManualTable", "confirmationRunsValues", "continuousFactorsFactorial", "continuousFactorsResponseSurface", "contourSurfacePlotHoldValues", "contourSurfacePlotVariables", "covariates", "dependentFactorial", "dependentResponseSurface", "designType", "fixedFactorsFactorial", "fixedFactorsResponseSurface", "histogramBinWidthType", "modelTerms", "optimizationHeatmapHorizontalFactor", "optimizationHeatmapVerticalFactor", "optimizationPlotCustomParameterValues", "optimizationPlotPredictionType", "optimizationSearchRegion", "responsesResponseOptimizer", "ridgeAnalysisGoal", "rsmPredefinedTerms", "squaredTerms", "stepwiseMethodFactorial", "stepwiseMethodResponseSurface", "sumOfSquaresType")
   for (name in optionsWithFormula) {
      if ((name %in% optionsWithFormula) && inherits(options[[name]], "formula")) options[[name]] = jaspBase::jaspFormula(options[[name]], data)   }

   # Options not given in the call get their default from the form, which can depend on the other options.
   options <- options[names(options) %in% names(match.call())[-1L]]
   return(jaspBase::runWrappedAnalysis("jaspQualityControl", "doeAnalysis", "doeAnalysis.qml", options, version, FALSE))
}