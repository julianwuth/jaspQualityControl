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
doeTaguchiAnalysisInternal <- function(jaspResults, dataset, options, ...) {

  ready <- length(options[["responses"]]) >= 1L && length(options[["factors"]]) >= 1L

  if (ready) {
    dataset <- .doeTaguchiReadData(dataset, options)
    .doeTaguchiCheckErrors(dataset, options)
  }

  results <- .doeTaguchiComputeResults(jaspResults, dataset, options, ready)

  .doeTaguchiRunTable(jaspResults, options, results, ready)
  .doeTaguchiResponseTable(jaspResults, options, results, ready, "signalToNoise")
  .doeTaguchiResponseTable(jaspResults, options, results, ready, "means")
  .doeTaguchiMainEffectsPlot(jaspResults, options, results, ready, "signalToNoise")
  .doeTaguchiMainEffectsPlot(jaspResults, options, results, ready, "means")
  .doeTaguchiOptimalLevelsTables(jaspResults, options, results, ready)
  .doeTaguchiAnovaTable(jaspResults, options, results, ready)
}

.doeTaguchiAnalysisBaseDependencies <- function() {
  c("responses", "factors", "signalToNoiseType")
}

.doeTaguchiCitations <- function() {
  c(
    "Taguchi, G. (1987). System of Experimental Design: Engineering Methods to Optimize Quality and Minimize Cost. Unipub Kraus International Publications.",
    "Phadke, M. S. (1989). Quality Engineering Using Robust Design. Prentice Hall."
  )
}

.doeTaguchiReadData <- function(dataset, options) {
  if (is.null(dataset))
    dataset <- .readDataSetToEnd(columns.as.numeric = options[["responses"]], columns.as.factor = options[["factors"]])
  return(dataset)
}

.doeTaguchiCheckErrors <- function(dataset, options) {
  responses <- options[["responses"]]
  factors   <- options[["factors"]]
  complete  <- stats::complete.cases(dataset[c(responses, factors)])

  .hasErrors(
    dataset              = dataset[complete, , drop = FALSE],
    type                 = c("infinity", "observations", "factorLevels"),
    infinity.target      = responses,
    observations.target  = responses,
    observations.amount  = "< 2",
    factorLevels.target  = factors,
    factorLevels.amount  = "< 2",
    exitAnalysisIfErrors = TRUE
  )

  type <- options[["signalToNoiseType"]]
  if (type %in% c("nominalTheBest", "nominalTheBestVarianceOnly") && length(responses) < 2L)
    .quitAnalysis(gettext("The nominal-the-best signal-to-noise ratios need the standard deviation of the measurements of each run, so assign at least two response columns (replicates or noise conditions)."))
  y <- as.matrix(dataset[complete, responses, drop = FALSE])
  if (type == "largerTheBetter" && any(y <= 0))
    .quitAnalysis(gettext("The larger-the-better signal-to-noise ratio uses 1/y\u00B2, so the responses must be larger than zero: it cannot handle zeros, and it would treat a large negative response like a large positive one."))

  sn        <- apply(y, 1L, .doeTaguchiSignalToNoise, type = type)
  nonFinite <- which(complete)[!is.finite(sn)]
  if (length(nonFinite) > 0L)
    .quitAnalysis(gettextf("The signal-to-noise ratio is not finite for run(s) %1$s (e.g. all measurements zero, or a standard deviation of zero). Check the measurements or choose another signal-to-noise ratio.",
                           paste(nonFinite, collapse = ", ")))
}

# Signal-to-noise ratio (in dB) of the measurements y of one run
.doeTaguchiSignalToNoise <- function(y, type) {
  switch(type,
    smallerTheBetter           = -10 * log10(mean(y^2)),
    largerTheBetter            = -10 * log10(mean(1 / y^2)),
    nominalTheBest             =  10 * log10(mean(y)^2 / stats::var(y)),
    nominalTheBestVarianceOnly = -10 * log10(stats::var(y))
  )
}

# Mean of a statistic per level of a factor, and delta and rank over the factors
.doeTaguchiLevelMeans <- function(value, factorData) {
  levelMeans <- lapply(factorData, function(f) tapply(value, f, mean))
  delta      <- vapply(levelMeans, function(m) max(m) - min(m), numeric(1))
  list(levelMeans = levelMeans, delta = delta, rank = rank(-delta, ties.method = "min"))
}

.doeTaguchiComputeResults <- function(jaspResults, dataset, options, ready) {
  if (!ready)
    return(NULL)
  if (!is.null(jaspResults[["taguchiResults"]]))
    return(jaspResults[["taguchiResults"]]$object)

  state <- createJaspState()
  state$dependOn(.doeTaguchiAnalysisBaseDependencies())
  jaspResults[["taguchiResults"]] <- state

  responses <- options[["responses"]]
  factors   <- options[["factors"]]
  type      <- options[["signalToNoiseType"]]

  complete   <- stats::complete.cases(dataset[c(responses, factors)])
  runNumber  <- which(complete)
  y          <- as.matrix(dataset[complete, responses, drop = FALSE])
  factorData <- lapply(dataset[complete, factors, drop = FALSE], droplevels)

  sn    <- apply(y, 1L, .doeTaguchiSignalToNoise, type = type)
  means <- rowMeans(y)
  sds   <- if (ncol(y) > 1L) apply(y, 1L, stats::sd) else rep(NA_real_, nrow(y))

  result <- list(
    runNumber   = runNumber,
    nLeftOut    = sum(!complete),
    factors     = factors,
    factorData  = factorData,
    levels      = lapply(factorData, levels),
    runSn       = sn,
    runMeans    = means,
    runSds      = sds,
    nResponses  = ncol(y)
  )

  result[["signalToNoise"]] <- .doeTaguchiLevelMeans(sn, factorData)
  result[["means"]]         <- .doeTaguchiLevelMeans(means, factorData)

  # Optimal levels: for every signal-to-noise ratio larger is better. Prediction with the additive model:
  # grand mean + sum over the factors of (mean at the optimal level - grand mean)
  snLevelMeans  <- result[["signalToNoise"]][["levelMeans"]]
  optimalLevels <- vapply(snLevelMeans, function(m) names(m)[which.max(m)], character(1))
  grandSn       <- mean(sn)
  grandMean     <- mean(means)
  snAtOptimum   <- mapply(function(m, level) m[[level]], snLevelMeans, optimalLevels)
  meanAtOptimum <- mapply(function(m, level) m[[level]], result[["means"]][["levelMeans"]], optimalLevels)
  result[["optimal"]] <- list(
    levels        = optimalLevels,
    snAtLevel     = snAtOptimum,
    meanAtLevel   = meanAtOptimum,
    grandSn       = grandSn,
    grandMean     = grandMean,
    predictedSn   = grandSn + sum(snAtOptimum - grandSn),
    predictedMean = grandMean + sum(meanAtOptimum - grandMean)
  )

  result[["anova"]] <- .doeTaguchiAnova(sn, factorData)

  state$object <- result
  return(result)
}

# Main-effects ANOVA of the signal-to-noise ratios; the sum of squares of a factor is the increase of the residual sum of
# squares when it is left out (equal to the usual between-levels sum of squares in an orthogonal array)
.doeTaguchiAnova <- function(sn, factorData) {
  keys <- paste0("factor", seq_along(factorData))
  data <- stats::setNames(data.frame(factorData), keys)
  data[["sn"]] <- sn
  fit  <- stats::lm(stats::reformulate(keys, response = "sn"), data = data)
  rss  <- sum(stats::residuals(fit)^2)
  # df of a factor = loss of model rank when it is left out (nlevels - 1 unless the factor is aliased with others)
  reducedFits <- lapply(keys, function(key) stats::lm(stats::reformulate(c("1", setdiff(keys, key)), response = "sn"), data = data))
  ss <- vapply(reducedFits, function(reduced) sum(stats::residuals(reduced)^2) - rss, numeric(1))
  df <- vapply(reducedFits, function(reduced) as.integer(fit[["rank"]] - reduced[["rank"]]), integer(1))
  list(ss = ss, df = df, fullDf = vapply(factorData, nlevels, integer(1)) - 1L, errorSs = rss, errorDf = fit[["df.residual"]], totalSs = sum((sn - mean(sn))^2), totalDf = length(sn) - 1L)
}

.doeTaguchiSignalToNoiseLabel <- function(type) {
  switch(type,
    smallerTheBetter           = gettext("Smaller the better"),
    largerTheBetter            = gettext("Larger the better"),
    nominalTheBest             = gettext("Nominal the best"),
    nominalTheBestVarianceOnly = gettext("Nominal the best (variance only)")
  )
}

.doeTaguchiSignalToNoiseFormula <- function(type) {
  switch(type,
    smallerTheBetter           = "S/N = \u221210 \u00D7 log\u2081\u2080(\u03A3y\u00B2/n)",
    largerTheBetter            = "S/N = \u221210 \u00D7 log\u2081\u2080(\u03A3(1/y\u00B2)/n)",
    nominalTheBest             = "S/N = 10 \u00D7 log\u2081\u2080(y\u0304\u00B2/s\u00B2)",
    nominalTheBestVarianceOnly = "S/N = \u221210 \u00D7 log\u2081\u2080(s\u00B2)"
  )
}

.doeTaguchiRunTable <- function(jaspResults, options, results, ready) {
  if (!is.null(jaspResults[["runTable"]]) || !options[["runTable"]])
    return()

  tb <- createJaspTable(title = gettext("Signal-to-Noise Ratios per Run"), position = 1L)
  tb$dependOn(options = c(.doeTaguchiAnalysisBaseDependencies(), "runTable"))
  tb$addCitation(.doeTaguchiCitations())
  jaspResults[["runTable"]] <- tb

  tb$addColumnInfo(name = "run", title = gettext("Run"), type = "integer")
  keys <- .doeTaguchiFactorKeys(length(options[["factors"]]))
  for (i in seq_along(keys))
    tb$addColumnInfo(name = keys[i], title = options[["factors"]][i], type = "string", overtitle = gettext("Control factors"))
  tb$addColumnInfo(name = "sn",   title = gettext("S/N ratio"),          type = "number")
  tb$addColumnInfo(name = "mean", title = gettext("Mean"),               type = "number")
  tb$addColumnInfo(name = "sd",   title = gettext("Standard deviation"), type = "number")

  if (!ready || is.null(results))
    return()

  rows <- data.frame(run = results[["runNumber"]])
  for (i in seq_along(keys))
    rows[[keys[i]]] <- as.character(results[["factorData"]][[i]])
  rows[["sn"]]   <- results[["runSn"]]
  rows[["mean"]] <- results[["runMeans"]]
  rows[["sd"]]   <- results[["runSds"]]
  tb$setData(rows)

  tb$addFootnote(gettextf("%1$s: %2$s, with n = %3$d measurements per run (the response columns).",
                          .doeTaguchiSignalToNoiseLabel(options[["signalToNoiseType"]]),
                          .doeTaguchiSignalToNoiseFormula(options[["signalToNoiseType"]]), results[["nResponses"]]))
  .doeTaguchiNonPositiveMeanFootnote(tb, options, results)
  .doeTaguchiLeftOutFootnote(tb, results)
}

# The nominal-the-best ratio based on the mean is meant for responses with a positive mean
.doeTaguchiNonPositiveMeanFootnote <- function(table, options, results) {
  runs <- results[["runNumber"]][results[["runMeans"]] <= 0]
  if (options[["signalToNoiseType"]] == "nominalTheBest" && length(runs) > 0L)
    table$addFootnote(gettextf("The mean of run(s) %1$s is zero or negative. This signal-to-noise ratio uses the squared mean and is meant for responses with a positive mean; consider the nominal-the-best ratio based on the variance only.",
                               paste(runs, collapse = ", ")))
}

.doeTaguchiLeftOutFootnote <- function(table, results) {
  if (results[["nLeftOut"]] > 0L)
    table$addFootnote(sprintf(ngettext(results[["nLeftOut"]],
                                       "%1$d run with a missing value was left out.",
                                       "%1$d runs with a missing value were left out."),
                              results[["nLeftOut"]]))
}

# Response table in the usual layout (transposed): levels, delta and rank as rows, the factors as columns
.doeTaguchiResponseTable <- function(jaspResults, options, results, ready, statistic) {
  optionName <- if (statistic == "signalToNoise") "responseTableSignalToNoise" else "responseTableMeans"
  if (!is.null(jaspResults[[optionName]]) || !options[[optionName]])
    return()

  title <- if (statistic == "signalToNoise") gettext("Response Table for Signal-to-Noise Ratios") else gettext("Response Table for Means")
  tb <- createJaspTable(title = title, position = if (statistic == "signalToNoise") 2L else 3L)
  tb$dependOn(options = c(.doeTaguchiAnalysisBaseDependencies(), optionName))
  tb$addCitation(.doeTaguchiCitations())
  tb$transpose <- TRUE
  jaspResults[[optionName]] <- tb

  if (!ready || is.null(results)) {
    tb$addColumnInfo(name = "factor", title = gettext("Level"), type = "string")
    return()
  }

  levelSets  <- results[["levels"]]
  maxLevels  <- max(lengths(levelSets))
  # the level labels head the rows when all factors have the same levels; otherwise the levels are numbered
  sameLevels <- all(vapply(levelSets, identical, logical(1), levelSets[[1L]]))
  tb$addColumnInfo(name = "factor", title = gettext("Level"), type = "string")
  for (j in seq_len(maxLevels))
    tb$addColumnInfo(name = paste0("level", j), title = if (sameLevels) levelSets[[1L]][j] else as.character(j), type = "number")
  tb$addColumnInfo(name = "delta", title = gettext("Delta"), type = "number")
  tb$addColumnInfo(name = "rank",  title = gettext("Rank"),  type = "integer")

  stats <- results[[statistic]]
  rows <- data.frame(factor = results[["factors"]])
  for (j in seq_len(maxLevels))
    rows[[paste0("level", j)]] <- vapply(stats[["levelMeans"]], function(m) if (j <= length(m)) unname(m[j]) else NA_real_, numeric(1))
  rows[["delta"]] <- unname(stats[["delta"]])
  rows[["rank"]]  <- unname(as.integer(stats[["rank"]]))
  tb$setData(rows)

  if (statistic == "signalToNoise") {
    tb$addFootnote(gettextf("Mean signal-to-noise ratio (%1$s) of the runs at each level. Delta is the largest minus the smallest level mean; rank 1 is the factor with the largest delta.",
                            .doeTaguchiSignalToNoiseLabel(options[["signalToNoiseType"]])))
  } else {
    tb$addFootnote(gettext("Mean response of the runs at each level. Delta is the largest minus the smallest level mean; rank 1 is the factor with the largest delta."))
  }
  if (statistic == "signalToNoise")
    .doeTaguchiNonPositiveMeanFootnote(tb, options, results)
  if (!sameLevels) {
    levelText <- paste(vapply(seq_along(levelSets), function(i) paste0(results[["factors"]][i], ": ", paste(levelSets[[i]], collapse = ", ")),
                              character(1)), collapse = "; ")
    tb$addFootnote(gettextf("Levels 1, 2, ... in order: %1$s.", levelText))
  }
  .doeTaguchiLeftOutFootnote(tb, results)
}

.doeTaguchiMainEffectsPlot <- function(jaspResults, options, results, ready, statistic) {
  optionName <- if (statistic == "signalToNoise") "mainEffectsPlotSignalToNoise" else "mainEffectsPlotMeans"
  if (!is.null(jaspResults[[optionName]]) || !options[[optionName]])
    return()

  title <- if (statistic == "signalToNoise") gettext("Main Effects Plot for Signal-to-Noise Ratios") else gettext("Main Effects Plot for Means")
  nFactors <- length(options[["factors"]])
  plot <- createJaspPlot(title = title, width = max(400, 100 + 180 * nFactors), height = 350)
  plot$position <- if (statistic == "signalToNoise") 4L else 5L
  plot$dependOn(options = c(.doeTaguchiAnalysisBaseDependencies(), optionName))
  plot$addCitation(.doeTaguchiCitations())
  jaspResults[[optionName]] <- plot

  if (!ready || is.null(results))
    return()

  stats      <- results[[statistic]]
  grandValue <- if (statistic == "signalToNoise") mean(results[["runSn"]]) else mean(results[["runMeans"]])
  plotData   <- do.call(rbind, lapply(seq_along(results[["factors"]]), function(i) {
    m <- stats[["levelMeans"]][[i]]
    data.frame(factor = results[["factors"]][i], level = names(m), position = seq_along(m), value = unname(m))
  }))
  # facet labels are not decoded with the axis titles, so decode the column names here
  factorLabels <- jaspBase::decodeColNames(results[["factors"]])
  plotData[["factor"]] <- factor(jaspBase::decodeColNames(plotData[["factor"]]), levels = factorLabels)

  yLabel  <- if (statistic == "signalToNoise") gettext("Mean of S/N ratios (dB)") else gettext("Mean of means")
  yBreaks <- jaspGraphs::getPrettyAxisBreaks(c(plotData[["value"]], grandValue))
  # one x scale over all panels: the levels of factor i are at 1000 * i + 1, 2, ...
  plotData[["x"]] <- plotData[["position"]] + 1000 * as.integer(plotData[["factor"]])
  xLabels <- function(x) plotData[["level"]][match(x, plotData[["x"]])]

  p <- ggplot2::ggplot(plotData, ggplot2::aes(x = x, y = value)) +
    ggplot2::geom_hline(yintercept = grandValue, linetype = "dashed", color = "gray50") +
    jaspGraphs::geom_line(mapping = ggplot2::aes(group = factor)) +
    jaspGraphs::geom_point() +
    ggplot2::facet_grid(cols = ggplot2::vars(factor), scales = "free_x", space = "free_x") +
    ggplot2::scale_x_continuous(name = NULL, breaks = plotData[["x"]], labels = xLabels, expand = ggplot2::expansion(add = 0.5)) +
    ggplot2::scale_y_continuous(name = yLabel, breaks = yBreaks, limits = range(yBreaks)) +
    jaspGraphs::themeJaspRaw() +
    # axis lines instead of geom_rangeframe(), which the interactive (plotly) version cannot convert with facets
    ggplot2::theme(axis.line        = ggplot2::element_line(colour = "black", linewidth = 0.5),
                   strip.text       = ggplot2::element_text(size = 16),
                   panel.spacing    = ggplot2::unit(1.5, "lines"))
  plot$plotObject <- p
}

.doeTaguchiOptimalLevelsTables <- function(jaspResults, options, results, ready) {
  if (!options[["optimalLevelsTable"]])
    return()

  if (is.null(jaspResults[["optimalLevelsTable"]])) {
    tb <- createJaspTable(title = gettext("Optimal Levels"), position = 6L)
    tb$dependOn(options = c(.doeTaguchiAnalysisBaseDependencies(), "optimalLevelsTable"))
    tb$addCitation(.doeTaguchiCitations())
    jaspResults[["optimalLevelsTable"]] <- tb

    tb$addColumnInfo(name = "factor", title = gettext("Factor"),                   type = "string")
    tb$addColumnInfo(name = "level",  title = gettext("Optimal level"),            type = "string")
    tb$addColumnInfo(name = "sn",     title = gettext("Mean S/N ratio at level"),  type = "number")
    tb$addColumnInfo(name = "mean",   title = gettext("Mean response at level"),   type = "number")

    if (ready && !is.null(results)) {
      optimal <- results[["optimal"]]
      tb$setData(data.frame(factor = results[["factors"]], level = unname(optimal[["levels"]]),
                            sn = unname(optimal[["snAtLevel"]]), mean = unname(optimal[["meanAtLevel"]])))
      tb$addFootnote(gettext("The optimal level of a factor is the level with the largest mean signal-to-noise ratio; for every type of signal-to-noise ratio, larger is better."))
      .doeTaguchiLeftOutFootnote(tb, results)
    }
  }

  if (is.null(jaspResults[["predictionTable"]])) {
    tb <- createJaspTable(title = gettext("Prediction at the Optimal Levels"), position = 7L)
    tb$dependOn(options = c(.doeTaguchiAnalysisBaseDependencies(), "optimalLevelsTable"))
    tb$addCitation(.doeTaguchiCitations())
    jaspResults[["predictionTable"]] <- tb

    tb$addColumnInfo(name = "label", title = "",                 type = "string")
    tb$addColumnInfo(name = "sn",    title = gettext("S/N ratio"), type = "number")
    tb$addColumnInfo(name = "mean",  title = gettext("Mean"),      type = "number")

    if (!ready || is.null(results))
      return()
    optimal <- results[["optimal"]]
    tb$setData(data.frame(
      label = c(gettext("Overall average"), gettext("Predicted at the optimal levels")),
      sn    = c(optimal[["grandSn"]], optimal[["predictedSn"]]),
      mean  = c(optimal[["grandMean"]], optimal[["predictedMean"]])
    ))
    tb$addFootnote(gettext("Prediction with the additive model: overall average + sum over the factors of (mean at the optimal level \u2212 overall average). The mean is predicted at the levels that maximize the signal-to-noise ratio. Confirm the prediction with confirmation runs."))
  }
}

.doeTaguchiAnovaTable <- function(jaspResults, options, results, ready) {
  if (!is.null(jaspResults[["anovaTable"]]) || !options[["anovaTable"]])
    return()

  tb <- createJaspTable(title = gettext("ANOVA of Signal-to-Noise Ratios"), position = 8L)
  tb$dependOn(options = c(.doeTaguchiAnalysisBaseDependencies(), "anovaTable"))
  tb$addCitation(.doeTaguchiCitations())
  jaspResults[["anovaTable"]] <- tb

  tb$addColumnInfo(name = "source",       title = gettext("Source"),            type = "string")
  tb$addColumnInfo(name = "df",           title = gettext("df"),                type = "integer")
  tb$addColumnInfo(name = "ss",           title = gettext("Sum of squares"),    type = "number")
  tb$addColumnInfo(name = "ms",           title = gettext("Mean square"),       type = "number")
  tb$addColumnInfo(name = "f",            title = "F",                          type = "number")
  tb$addColumnInfo(name = "p",            title = "p",                          type = "pvalue")
  tb$addColumnInfo(name = "contribution", title = gettext("Contribution (%)"),  type = "number")

  if (!ready || is.null(results))
    return()

  anova    <- results[["anova"]]
  errorDf  <- anova[["errorDf"]]
  errorMs  <- if (errorDf > 0L) anova[["errorSs"]] / errorDf else NA_real_
  aliased  <- anova[["df"]] < anova[["fullDf"]]
  ms       <- ifelse(anova[["df"]] == 0L, NA_real_, anova[["ss"]] / anova[["df"]])
  fValues  <- if (errorDf > 0L) ms / errorMs else rep(NA_real_, length(ms))
  pValues  <- if (errorDf > 0L) stats::pf(fValues, anova[["df"]], errorDf, lower.tail = FALSE) else rep(NA_real_, length(ms))
  rows <- data.frame(
    source       = c(results[["factors"]], gettext("Error"), gettext("Total")),
    df           = c(unname(anova[["df"]]), errorDf, anova[["totalDf"]]),
    ss           = c(unname(anova[["ss"]]), anova[["errorSs"]], anova[["totalSs"]]),
    ms           = c(unname(ms), errorMs, NA_real_),
    f            = c(unname(fValues), NA_real_, NA_real_),
    p            = c(unname(pValues), NA_real_, NA_real_),
    contribution = 100 * c(unname(anova[["ss"]]), anova[["errorSs"]], anova[["totalSs"]]) / anova[["totalSs"]]
  )
  if (errorDf == 0L) # saturated: no error row
    rows <- rows[rows[["source"]] != gettext("Error"), , drop = FALSE]
  tb$setData(rows)

  if (errorDf == 0L)
    tb$addFootnote(gettext("The factors use all degrees of freedom of the signal-to-noise ratios (saturated design), so there is no error term and no F-test. The contribution shows the share of each factor in the total sum of squares."))
  # with balanced runs the adjusted sums of squares of the factors and the error add up to the total
  balanced <- abs(sum(anova[["ss"]]) + anova[["errorSs"]] - anova[["totalSs"]]) <= 1e-8 * max(1, anova[["totalSs"]])
  if (any(aliased)) {
    tb$addFootnote(gettextf("In these runs the effects of %1$s are (partly) aliased with other factors: their joint effect is in the model, but it cannot be split between them. The degrees of freedom and sums of squares show only the part of each factor that can be separated from the other factors, so they and the contributions do not add up to the totals.",
                            paste(results[["factors"]][aliased], collapse = ", ")))
  } else if (!balanced) {
    tb$addFootnote(gettext("The runs are not balanced (e.g. because runs with a missing value were left out), so the factors are not orthogonal: the adjusted sums of squares of the factors and the error do not add up to the total, and the contributions do not add up to 100%."))
  }
  tb$addFootnote(gettext("Main-effects model of the signal-to-noise ratios (one value per run). The sum of squares of a factor is adjusted for the other factors."))
  .doeTaguchiLeftOutFootnote(tb, results)
}
