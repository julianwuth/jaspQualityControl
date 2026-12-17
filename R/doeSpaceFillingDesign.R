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
doeSpaceFillingDesignInternal <- function(jaspResults, dataset, options, ...) {

  factors <- .doeSpaceFillingFactors(options)
  error   <- .doeSpaceFillingCheckInput(options, factors)

  if (!is.null(error)) {
    .doeSpaceFillingSummaryTable(jaspResults, options, error, exported = NA)
    return()
  }

  unitDesign <- .doeSpaceFillingUnitDesign(jaspResults, options)
  design     <- .doeSpaceFillingDisplayDesign(options, unitDesign[["design"]], factors)
  # export before the summary table, so that it can say whether the file was written
  exported   <- .doeWorksheetExport(options, design, factors[["name"]], 2L + seq_len(nrow(factors)))

  .doeSpaceFillingSummaryTable(jaspResults, options, error, exported)
  .doeSpaceFillingDesignTable(jaspResults, options, design, factors)
  .doeSpaceFillingCriteriaTable(jaspResults, options, unitDesign)
  .doeSpaceFillingPlot(jaspResults, options, design, factors)
}

# options that change the design in the unit cube
.doeSpaceFillingDesignDependencies <- function(options) {
  c("numberOfFactors", "numberOfRuns", "lhsType", "lhsPointPosition", "setSeed", "seed", "randomSeed",
    if (options[["lhsType"]] == "maximin") "maximinIterations")
}

.doeSpaceFillingFactors <- function(options) {
  k      <- options[["numberOfFactors"]]
  # an empty table column arrives as list(); missing or empty cells become NA and are reported by the input check
  column <- function(i) {
    cells <- vapply(options[["factors"]][[i]][["values"]], function(cell) if (length(cell) == 1L) as.character(cell) else NA_character_, character(1L))
    c(cells, rep(NA_character_, k))[seq_len(k)]
  }
  data.frame(
    name = as.character(column(1L)),
    low  = suppressWarnings(as.numeric(column(2L))),
    high = suppressWarnings(as.numeric(column(3L))),
    stringsAsFactors = FALSE
  )
}

# the factor table is free input, so check it here
.doeSpaceFillingCheckInput <- function(options, factors) {
  names <- trimws(factors[["name"]])
  if (anyNA(names) || any(names == ""))
    return(gettext("Every factor needs a name."))
  if (anyDuplicated(names))
    return(gettextf("Factor names must be unique; %1$s is used more than once.", names[anyDuplicated(names)]))

  for (i in seq_len(nrow(factors))) {
    low  <- factors[["low"]][i]
    high <- factors[["high"]][i]
    if (!is.finite(low) || !is.finite(high))
      return(gettextf("Factor %1$s needs a numeric low and high value.", names[i]))
    if (low >= high)
      return(gettextf("The low value of factor %1$s (%2$s) must be smaller than its high value (%3$s).", names[i], low, high))
  }
  return(NULL)
}

.doeSpaceFillingSummaryTable <- function(jaspResults, options, error, exported) {

  if (!is.null(jaspResults[["designSummaryTable"]]))
    return()

  tb <- createJaspTable(title = gettext("Design Summary"), position = 1L)
  tb$dependOn(options = c(.doeSpaceFillingDesignDependencies(options), "factors", "displayDesign", "exportDesignFile", "actualExporter"))
  tb$addColumnInfo(name = "title",    title = gettext("Variable"),          type = "string")
  tb$addColumnInfo(name = "factors",  title = gettext("Factors"),           type = "integer")
  tb$addColumnInfo(name = "runs",     title = gettext("Runs"),              type = "integer")
  tb$addColumnInfo(name = "type",     title = gettext("Design"),            type = "string")
  tb$addColumnInfo(name = "position", title = gettext("Position within interval"), type = "string")
  if (options[["lhsType"]] == "maximin")
    tb$addColumnInfo(name = "iterations", title = gettext("Maximin iterations"), type = "integer")
  tb$transpose <- TRUE
  jaspResults[["designSummaryTable"]] <- tb

  if (!is.null(error)) {
    tb$setError(error)
    return()
  }

  row <- list(
    title    = gettext("Value"),
    factors  = options[["numberOfFactors"]],
    runs     = options[["numberOfRuns"]],
    type     = if (options[["lhsType"]] == "maximin") gettext("Maximin Latin hypercube") else gettext("Random Latin hypercube"),
    position = if (options[["lhsPointPosition"]] == "midpoint") gettext("Midpoint") else gettext("Random")
  )
  if (options[["lhsType"]] == "maximin")
    row[["iterations"]] <- options[["maximinIterations"]]
  tb$addRows(row)
  tb$addFootnote(gettextf("Design generated with seed %1$s.", .doeGetSeed(options)))
  if (!options[["displayDesign"]])
    tb$addFootnote(gettext("Click 'Display design' to show the design."))
  .doeWorksheetExportFootnote(tb, options, exported)
}

# The design in the unit cube [0, 1]^k; the maximin search can take a while, so it is kept in a state
.doeSpaceFillingUnitDesign <- function(jaspResults, options) {

  if (!is.null(jaspResults[["unitDesignState"]]))
    return(jaspResults[["unitDesignState"]]$object)

  set.seed(.doeGetSeed(options))
  n <- options[["numberOfRuns"]]
  k <- options[["numberOfFactors"]]
  start <- .doeLhsRandom(n, k)
  if (options[["lhsPointPosition"]] == "midpoint")
    start <- .doeLhsMidpoints(start)

  design <- if (options[["lhsType"]] == "maximin") .doeLhsMaximinSearch(start, options[["maximinIterations"]]) else start
  result <- list(design = design, start = start)

  state <- createJaspState(result)
  state$dependOn(options = .doeSpaceFillingDesignDependencies(options))
  jaspResults[["unitDesignState"]] <- state

  return(result)
}

# Run order is the order in which the runs were generated (random by construction); standard order sorts the runs by the
# first factor. Coded output keeps the unit cube [0, 1]; otherwise low + x * (high - low).
.doeSpaceFillingDisplayDesign <- function(options, unitDesign, factors) {
  values <- unitDesign
  if (!options[["codedOutput"]])
    values <- .doeLhsScale(unitDesign, factors[["low"]], factors[["high"]])
  colnames(values) <- paste0("x", seq_len(ncol(values)))
  design <- data.frame(run.order = seq_len(nrow(values)), std.order = rank(unitDesign[, 1L]), values)
  if (options[["runOrder"]] == "runOrderStandard")
    design <- design[order(design[["std.order"]]), ]
  rownames(design) <- NULL
  return(design)
}

.doeSpaceFillingDesignTable <- function(jaspResults, options, design, factors) {

  if (!is.null(jaspResults[["designTable"]]) || !options[["displayDesign"]])
    return()

  tb <- createJaspTable(title = gettext("Latin Hypercube Design"), position = 2L)
  tb$dependOn(options = c(.doeSpaceFillingDesignDependencies(options), "factors", "displayDesign", "codedOutput", "runOrder"))
  tb$addColumnInfo(name = "run.order", title = gettext("Run order"),      type = "integer")
  tb$addColumnInfo(name = "std.order", title = gettext("Standard order"), type = "integer")
  for (i in seq_len(nrow(factors)))
    tb$addColumnInfo(name = paste0("x", i), title = factors[["name"]][i], type = "number")
  if (options[["codedOutput"]])
    tb$addFootnote(gettext("Factor levels on the unit interval [0, 1]: 0 is the low and 1 the high value of a factor."))
  tb$setData(design)
  jaspResults[["designTable"]] <- tb
}

.doeSpaceFillingCriteriaTable <- function(jaspResults, options, unitDesign) {

  if (!is.null(jaspResults[["designCriteriaTable"]]) || !options[["designCriteriaTable"]])
    return()

  maximin <- options[["lhsType"]] == "maximin"
  tb <- createJaspTable(title = gettext("Design Criteria"), position = 3L)
  # the criteria are computed on the design in the unit cube, which does not depend on the factor names and limits
  tb$dependOn(options = c(.doeSpaceFillingDesignDependencies(options), "designCriteriaTable"))
  tb$addColumnInfo(name = "criterion", title = gettext("Criterion"), type = "string")
  if (maximin)
    tb$addColumnInfo(name = "start", title = gettext("Random start"), type = "number")
  tb$addColumnInfo(name = "value", title = if (maximin) gettext("Maximin design") else gettext("Value"), type = "number")
  jaspResults[["designCriteriaTable"]] <- tb

  final <- .doeLhsCriteria(unitDesign[["design"]])
  rows <- data.frame(
    criterion = c(gettext("Minimum distance between runs"), gettext("Maximum absolute correlation between factors")),
    value     = c(final[["minDistance"]], final[["maxAbsCorrelation"]])
  )
  if (maximin) {
    start <- .doeLhsCriteria(unitDesign[["start"]])
    rows[["start"]] <- c(start[["minDistance"]], start[["maxAbsCorrelation"]])
  }
  tb$setData(rows)
  tb$addFootnote(gettext("Euclidean distance with every factor scaled to the unit interval [0, 1]. A larger minimum distance means that no two runs are close to each other; a correlation near 0 means that the factors vary independently of each other."))
  if (maximin)
    tb$addFootnote(gettext("The random start is the Latin hypercube from which the maximin search started."))
}

.doeSpaceFillingPlot <- function(jaspResults, options, design, factors) {

  if (!is.null(jaspResults[["spaceFillingPlot"]]) || !options[["spaceFillingPlot"]])
    return()

  k <- nrow(factors)
  if (options[["spaceFillingPlotType"]] == "allPairs") {
    pairs <- t(utils::combn(k, 2L))
  } else {
    pairs <- matrix(c(options[["spaceFillingPlotHorizontalFactor"]], options[["spaceFillingPlotVerticalFactor"]]), nrow = 1L)
  }
  nPanels <- if (nrow(pairs) == 1L) 1L else k - 1L
  size    <- if (nPanels == 1L) 450 else 120 + 180 * nPanels

  plot <- createJaspPlot(title = gettext("Space-Filling Plot"), width = size, height = size, position = 4L)
  plot$dependOn(options = c(.doeSpaceFillingDesignDependencies(options), "factors", "codedOutput", "spaceFillingPlot",
                            "spaceFillingPlotType", "spaceFillingPlotHorizontalFactor", "spaceFillingPlotVerticalFactor"))
  jaspResults[["spaceFillingPlot"]] <- plot

  if (options[["spaceFillingPlotType"]] == "allPairs" && k > 6L) {
    plot$setError(gettext("The plot of all factor pairs is available for up to 6 factors. Select a pair of factors instead."))
    return()
  }
  if (any(pairs > k)) {
    plot$setError(gettextf("The design has only %1$s factors.", k))
    return()
  }
  if (pairs[1L, 1L] == pairs[1L, 2L]) {
    plot$setError(gettext("Select two different factors."))
    return()
  }

  plot$plotObject <- .doeSpaceFillingPlotObject(options, design, factors, pairs)
}

.doeSpaceFillingPlotObject <- function(options, design, factors, pairs) {

  n     <- nrow(design)
  low   <- if (options[["codedOutput"]]) rep(0, nrow(factors)) else factors[["low"]]
  high  <- if (options[["codedOutput"]]) rep(1, nrow(factors)) else factors[["high"]]
  names <- factors[["name"]]

  # one panel per pair; the dashed lines are the boundaries of the n intervals of each factor (with more than 50 runs the
  # grid would hide the runs, so then only the limits of the factors are drawn)
  cuts <- if (n <= 50L) (0:n) / n else c(0, 1)
  panel <- function(i) {
    h <- pairs[i, 1L]
    v <- pairs[i, 2L]
    list(
      points = data.frame(x = design[[paste0("x", h)]], y = design[[paste0("x", v)]], h = names[h], v = names[v]),
      vlines = data.frame(x = low[h] + cuts * (high[h] - low[h]), h = names[h], v = names[v]),
      hlines = data.frame(y = low[v] + cuts * (high[v] - low[v]), h = names[h], v = names[v])
    )
  }
  panels <- lapply(seq_len(nrow(pairs)), panel)
  combine <- function(part) {
    df <- do.call(rbind, lapply(panels, `[[`, part))
    df[["h"]] <- factor(df[["h"]], levels = unique(names[pairs[, 1L]]))
    df[["v"]] <- factor(df[["v"]], levels = unique(names[pairs[, 2L]]))
    df
  }
  points <- combine("points")
  vlines <- combine("vlines")
  hlines <- combine("hlines")

  p <- ggplot2::ggplot(points, ggplot2::aes(x = x, y = y)) +
    ggplot2::geom_vline(data = vlines, mapping = ggplot2::aes(xintercept = x), linetype = "dashed", colour = "grey60", linewidth = 0.4) +
    ggplot2::geom_hline(data = hlines, mapping = ggplot2::aes(yintercept = y), linetype = "dashed", colour = "grey60", linewidth = 0.4) +
    jaspGraphs::geom_point(size = if (nrow(pairs) == 1L) 3 else 2)

  if (nrow(pairs) == 1L) {
    xBreaks <- jaspGraphs::getPrettyAxisBreaks(c(low[pairs[1L, 1L]], high[pairs[1L, 1L]]))
    yBreaks <- jaspGraphs::getPrettyAxisBreaks(c(low[pairs[1L, 2L]], high[pairs[1L, 2L]]))
    p <- p +
      ggplot2::scale_x_continuous(name = names[pairs[1L, 1L]], breaks = xBreaks, limits = range(xBreaks, vlines[["x"]])) +
      ggplot2::scale_y_continuous(name = names[pairs[1L, 2L]], breaks = yBreaks, limits = range(yBreaks, hlines[["y"]])) +
      jaspGraphs::geom_rangeframe() +
      jaspGraphs::themeJaspRaw()
  } else {
    p <- p +
      ggplot2::facet_grid(rows = ggplot2::vars(v), cols = ggplot2::vars(h), scales = "free", switch = "both") +
      ggplot2::scale_x_continuous(name = NULL, breaks = .doeSpaceFillingFacetBreaks) +
      ggplot2::scale_y_continuous(name = NULL, breaks = .doeSpaceFillingFacetBreaks) +
      jaspGraphs::themeJaspRaw() +
      ggplot2::theme(
        strip.placement  = "outside",
        strip.background = ggplot2::element_blank(),
        strip.text       = ggplot2::element_text(size = 16),
        panel.spacing    = ggplot2::unit(1.5, "lines"),
        axis.text        = ggplot2::element_text(size = 12),
        # vertical labels on the horizontal axes: horizontal labels of neighbouring panels (e.g. "1000" next to "0.000")
        # would overlap, and the last label would be cut off at the right edge
        axis.text.x      = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5)
      )
  }
  return(p)
}

.doeSpaceFillingFacetBreaks <- function(limits) {
  breaks <- pretty(limits, n = 3L)
  breaks[breaks >= limits[1L] & breaks <= limits[2L]]
}

# Latin hypercube helpers ----
# A Latin hypercube with N runs splits the range of every factor into N intervals of equal width and puts exactly one run
# in each interval of each factor (McKay, Beckman & Conover, 1979).

# Random Latin hypercube in the unit cube: x_ij = (p_ij - u_ij) / N with p_.j a random permutation of 1..N and u_ij uniform
# on (0, 1), so every column has one value in each interval ((m - 1) / N, m / N). Uses the current state of the random
# number generator (the caller sets the seed).
.doeLhsRandom <- function(numberOfRuns, numberOfFactors) {
  x <- matrix(0, nrow = numberOfRuns, ncol = numberOfFactors)
  for (j in seq_len(numberOfFactors))
    x[, j] <- (sample.int(numberOfRuns) - stats::runif(numberOfRuns)) / numberOfRuns
  return(x)
}

# Maximin Latin hypercube: a random Latin hypercube improved by .doeLhsMaximinSearch
.doeLhsMaximin <- function(numberOfRuns, numberOfFactors, iterations) {
  .doeLhsMaximinSearch(.doeLhsRandom(numberOfRuns, numberOfFactors), iterations)
}

# Moves every point to the midpoint of its interval: (p_ij - 0.5) / N
.doeLhsMidpoints <- function(x) {
  n <- nrow(x)
  (ceiling(x * n) - 0.5) / n
}

# Scales a design in the unit cube to the factor ranges: low + x * (high - low)
.doeLhsScale <- function(x, low, high) {
  sweep(sweep(x, 2L, high - low, `*`), 2L, low, `+`)
}

# TRUE if the design in the unit cube has exactly one run in each of the N intervals of every factor
.doeLhsIsLatin <- function(x) {
  n <- nrow(x)
  all(x > 0 & x < 1) && all(apply(ceiling(x * n), 2L, function(column) identical(sort(as.integer(column)), seq_len(n))))
}

# Squared Euclidean distances between the runs (rows) of a design. Summed factor by factor in plain double precision, as in
# .doeLhsRowSquaredDistances, so that both give exactly the same value for a pair of runs.
.doeLhsSquaredDistances <- function(x) {
  d2 <- matrix(0, nrow(x), nrow(x))
  for (j in seq_len(ncol(x)))
    d2 <- d2 + outer(x[, j], x[, j], `-`)^2
  return(d2)
}

# Squared Euclidean distances between run (row) r and all runs of a design
.doeLhsRowSquaredDistances <- function(x, r) {
  d2 <- numeric(nrow(x))
  for (j in seq_len(ncol(x)))
    d2 <- d2 + (x[, j] - x[r, j])^2
  return(d2)
}

# Space-filling criteria of a design in the unit cube: the smallest Euclidean distance between two runs, and the largest
# absolute correlation between two factors (columns)
.doeLhsCriteria <- function(x) {
  d2 <- .doeLhsSquaredDistances(x)
  r  <- if (ncol(x) > 1L) stats::cor(x) else matrix(1)
  list(
    minDistance       = sqrt(min(d2[upper.tri(d2)])),
    maxAbsCorrelation = if (ncol(x) > 1L) max(abs(r[upper.tri(r)])) else NA_real_
  )
}

# Stochastic exchange search for a maximin Latin hypercube (maximin distance: Johnson, Moore & Ylvisaker, 1990; search in
# the class of Latin hypercubes: Morris & Mitchell, 1995). Each iteration swaps the values of two runs in one factor, which
# keeps the design a Latin hypercube. One of the two runs is, half of the time, a run of the closest pair. A swap is kept
# if it increases the smallest distance between two runs, or keeps it and lowers the phi_p criterion (p = 50, which
# mainly counts the pairs at or near the smallest distance). The smallest distance therefore never decreases.
# A swap changes only the distances of the two runs, so only those are recomputed. Deterministic given the state of the
# random number generator.
.doeLhsMaximinSearch <- function(x, iterations, p = 50) {

  n <- nrow(x)
  k <- ncol(x)
  if (n < 3L || iterations < 1L)
    return(x)

  q  <- p / 2 # the criterion works on squared distances
  d2 <- .doeLhsSquaredDistances(x)
  diag(d2) <- Inf
  # Scaling by (nearly) the current smallest squared distance keeps (scale / d2)^q at most 1 for every design that is kept,
  # because the smallest distance never decreases
  scale   <- min(d2)
  minD2   <- scale
  phiSum  <- sum((scale / d2)^q) / 2 # phi_p^p times scale^q, summed over the pairs
  closest <- arrayInd(which.min(d2), dim(d2))[1L, ]
  terms   <- function(d) sum((scale / d)^q)

  for (iter in seq_len(iterations)) {
    i <- if (stats::runif(1L) < 0.5) closest[[sample.int(2L, 1L)]] else sample.int(n, 1L)
    j <- sample.int(n - 1L, 1L)
    if (j >= i)
      j <- j + 1L
    column <- sample.int(k, 1L)

    candidate <- x
    candidate[c(i, j), column] <- x[c(j, i), column]
    others  <- -c(i, j)
    oldI    <- d2[i, ]
    oldJ    <- d2[j, ]
    newI    <- .doeLhsRowSquaredDistances(candidate, i)
    newJ    <- .doeLhsRowSquaredDistances(candidate, j)
    newI[i] <- Inf
    newJ[j] <- Inf
    # the distance between runs i and j does not change; the pairs without run i or j keep their distances
    d2[i, ] <- d2[, i] <- newI
    d2[j, ] <- d2[, j] <- newJ
    newMin    <- if (any(closest %in% c(i, j))) min(d2) else min(minD2, newI[others], newJ[others])
    newPhiSum <- phiSum - terms(oldI[others]) - terms(oldJ[others]) + terms(newI[others]) + terms(newJ[others])

    if (newMin > minD2 || (newMin == minD2 && newPhiSum < phiSum * (1 - 1e-12))) {
      x <- candidate
      if (newMin > 1.1 * scale) {
        # rescale to the new smallest distance and recompute the sum, so that rounding errors do not build up as the
        # terms get small
        scale  <- newMin
        phiSum <- sum((scale / d2)^q) / 2
      } else {
        phiSum <- newPhiSum
      }
      if (newMin > minD2 || any(closest %in% c(i, j)))
        closest <- arrayInd(which.min(d2), dim(d2))[1L, ]
      minD2 <- newMin
    } else {
      d2[i, ] <- d2[, i] <- oldI
      d2[j, ] <- d2[, j] <- oldJ
    }
  }
  return(x)
}
