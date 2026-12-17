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
doeTaguchiDesignInternal <- function(jaspResults, dataset, options, ...) {

  spec <- .doeTaguchiDesignSpec(options)

  # export before the summary table, so that it can say whether the file was written
  design   <- NULL
  exported <- NA
  if (!is.character(spec)) {
    design <- try(.doeTaguchiGenerateDesign(options, spec))
    if (!isTryError(design))
      exported <- .doeWorksheetExport(options, design[["display"]], spec[["factorNames"]], 2L + seq_along(spec[["factorNames"]]),
                                      responseNames = design[["responseNames"]])
  }

  .doeTaguchiDesignSummaryTable(jaspResults, options, spec, exported)

  if (is.character(spec))
    return()

  if (isTryError(design)) {
    tb <- createJaspTable(title = gettext("Taguchi Design"), position = 2L)
    tb$dependOn(options = c(.doeTaguchiDesignBaseDependencies(), "codedOutput", "runOrder"))
    tb$setError(gettextf("The analysis failed with the following error message: %s", .extractErrorMessage(design)))
    jaspResults[["errorTable"]] <- tb
    return()
  }

  .doeTaguchiDesignTable(jaspResults, options, spec, design)
  .doeTaguchiOuterArrayTable(jaspResults, options, spec, design)
}

.doeTaguchiDesignBaseDependencies <- function() {
  c("taguchiArray", "numberOfFactors", "factors",
    "outerArrayType", "numberOfNoiseReplicates", "numberOfNoiseFactors", "numberOfNoiseLevels", "noiseArrayDesign",
    "noiseFactors", "setSeed", "seed", "randomSeed")
}

# Orthogonal arrays offered, with the DoE.base array they are taken from. The two-level arrays L4, L8 and L16 are
# regular fractions; their columns are put in the standard Taguchi numbering (column j is the product of the base columns
# given by the binary digits of j, so columns 1 and 2 interact in column 3 etc.), so the usual interaction tables apply.
# In L18 the DoE.base column whose interaction with the two-level column is orthogonal to all other columns is put second,
# as in the standard L18. The other arrays keep the column order of DoE.base.
.doeTaguchiArrayCatalogue <- function() {
  list(
    L4  = list(id = "L4.2.3",      runs = 4L,  levels = rep(2L, 3L),       columns = 1:3,                                              regularTwoLevel = TRUE),
    L8  = list(id = "L8.2.7",      runs = 8L,  levels = rep(2L, 7L),       columns = c(1L, 2L, 6L, 3L, 5L, 7L, 4L),                    regularTwoLevel = TRUE),
    L9  = list(id = "L9.3.4",      runs = 9L,  levels = rep(3L, 4L),       columns = 1:4,                                              regularTwoLevel = FALSE),
    L12 = list(id = "L12.2.11",    runs = 12L, levels = rep(2L, 11L),      columns = 1:11,                                             regularTwoLevel = FALSE),
    L16 = list(id = "L16.2.15",    runs = 16L, levels = rep(2L, 15L),      columns = c(1:4, 13L, 12L, 8L, 5L, 9L, 14L, 10L, 6L, 11L, 7L, 15L), regularTwoLevel = TRUE),
    L18 = list(id = "L18.2.1.3.7", runs = 18L, levels = c(2L, rep(3L, 7L)), columns = c(1L, 8L, 2:7),                                  regularTwoLevel = FALSE),
    L25 = list(id = "L25.5.6",     runs = 25L, levels = rep(5L, 6L),       columns = 1:6,                                              regularTwoLevel = FALSE),
    L27 = list(id = "L27.3.13",    runs = 27L, levels = rep(3L, 13L),      columns = 1:13,                                             regularTwoLevel = FALSE)
  )
}

# The given columns (in the numbering shown to the user) of an array, in standard order. The array is called by name in
# the DoE.base namespace: arrays that DoE.base builds from a parent array (e.g. L8.2.7) are not stored objects there.
# Not randomized by DoE.base: for such arrays its randomization also changes the array itself
.doeTaguchiOrthogonalArray <- function(arrayName, columns) {
  array  <- .doeTaguchiArrayCatalogue()[[arrayName]]
  args   <- list(ID = as.name(array[["id"]]), columns = array[["columns"]][columns], randomize = FALSE)
  design <- suppressMessages(do.call(DoE.base::oa.design, args, envir = asNamespace("DoE.base")))
  levels <- vapply(as.data.frame(design), function(column) as.integer(as.character(column)), integer(nrow(design)))
  matrix(levels, nrow = nrow(design))
}

# Columns of a table view, as character vectors (an empty table column arrives as list())
.doeTaguchiTableColumns <- function(tableView) {
  lapply(tableView, function(column) trimws(as.character(unlist(column[["values"]]))))
}

# Names (and for the control factors the array columns) and level labels of the factors in a table view with the columns
# name, [column,] level 1, level 2, ... Returns a character string with an error message when the input is invalid.
# nLevels(columns) gives the number of levels of the factors in the given array columns
.doeTaguchiReadFactorTable <- function(tableView, nFactors, nLevels, noise = FALSE, nArrayColumns = NULL) {
  columns     <- .doeTaguchiTableColumns(tableView)
  firstLevel  <- if (noise) 2L else 3L
  maxLevels   <- max(nLevels(seq_len(if (noise) 1L else nArrayColumns)))
  usedColumns <- seq_len(firstLevel - 1L + maxLevels)
  if (length(columns) < max(usedColumns) || any(lengths(columns[usedColumns]) < nFactors))
    return(if (noise) gettext("The noise factor table does not have enough rows or level columns.")
           else gettext("The control factor table does not have enough rows or level columns."))

  factorNames <- columns[[1L]][seq_len(nFactors)]
  if (any(factorNames == ""))
    return(if (noise) gettext("Enter a name for every noise factor.") else gettext("Enter a name for every control factor."))
  if (anyDuplicated(factorNames))
    return(if (noise) gettext("The names of the noise factors must be unique.") else gettext("The names of the control factors must be unique."))

  arrayColumns <- seq_len(nFactors)
  if (!noise) {
    entered      <- columns[[2L]][seq_len(nFactors)]
    arrayColumns <- suppressWarnings(as.integer(entered))
    invalid      <- !grepl("^[0-9]+$", entered) | is.na(arrayColumns) | arrayColumns < 1L | arrayColumns > nArrayColumns
    if (any(invalid))
      return(gettextf("The column of factor '%1$s' must be a whole number from 1 to %2$d, the number of columns of the array.",
                      factorNames[which(invalid)[1L]], nArrayColumns))
    if (anyDuplicated(arrayColumns))
      return(gettextf("Each factor needs its own column of the array; column %1$d is used more than once.", arrayColumns[anyDuplicated(arrayColumns)]))
  }

  factorLevels <- nLevels(arrayColumns)
  levelLabels  <- lapply(seq_len(nFactors), function(i) vapply(columns[firstLevel - 1L + seq_len(factorLevels[i])], `[`, character(1), i))
  names(levelLabels) <- factorNames
  for (i in seq_len(nFactors)) {
    if (any(levelLabels[[i]] == ""))
      return(gettextf("Enter a label for each of the %1$d levels of factor '%2$s'.", factorLevels[i], factorNames[i]))
    if (anyDuplicated(levelLabels[[i]]))
      return(gettextf("The level labels of factor '%1$s' must be unique.", factorNames[i]))
  }
  list(factorNames = factorNames, arrayColumns = arrayColumns, nLevels = factorLevels, levelLabels = levelLabels)
}

# Everything the worksheet needs from the options; a character string with an error message if the input is invalid
.doeTaguchiDesignSpec <- function(options) {
  arrayName <- options[["taguchiArray"]]
  array     <- .doeTaguchiArrayCatalogue()[[arrayName]]
  nColumns  <- length(array[["levels"]])
  nFactors  <- options[["numberOfFactors"]]
  if (nFactors > nColumns)
    return(gettextf("The %1$s array has %2$d columns, so it holds at most %2$d factors. Choose a larger array or fewer factors.",
                    arrayName, nColumns))
  factors <- .doeTaguchiReadFactorTable(options[["factors"]], nFactors, function(columns) array[["levels"]][columns],
                                        nArrayColumns = nColumns)
  if (is.character(factors))
    return(factors)

  spec <- c(list(arrayName = arrayName, array = array, nFactors = nFactors), factors)

  if (options[["outerArrayType"]] == "replicates") {
    spec[["nResponses"]] <- options[["numberOfNoiseReplicates"]]
  } else {
    nNoise      <- options[["numberOfNoiseFactors"]]
    nNoiseLevel <- options[["numberOfNoiseLevels"]]
    noise <- .doeTaguchiReadFactorTable(options[["noiseFactors"]], nNoise, function(columns) rep(nNoiseLevel, length(columns)), noise = TRUE)
    if (is.character(noise))
      return(noise)
    if (any(noise[["factorNames"]] %in% spec[["factorNames"]]))
      return(gettext("Control factors and noise factors must have different names."))
    spec[["outerArray"]]       <- .doeTaguchiOuterArray(nNoise, nNoiseLevel, options[["noiseArrayDesign"]])
    spec[["noiseNames"]]       <- noise[["factorNames"]]
    spec[["noiseLevelLabels"]] <- noise[["levelLabels"]]
    spec[["nResponses"]]       <- nrow(spec[["outerArray"]])
  }
  return(spec)
}

# Noise conditions of the outer array as level numbers (one row per condition, one column per noise factor). The full
# factorial lists the conditions with the first noise factor changing slowest; the orthogonal array is the smallest
# array of DoE.base that holds the noise factors (for 3 or 4 noise factors with 2 or 3 levels always smaller than the
# full factorial)
.doeTaguchiOuterArray <- function(nNoise, nLevels, type) {
  if (nNoise == 1L)
    return(matrix(seq_len(nLevels), ncol = 1L))
  # the smallest orthogonal array for one or two noise factors is the full factorial
  if (type == "fullFactorial" || nNoise <= 2L) {
    grid <- expand.grid(rep(list(seq_len(nLevels)), nNoise))
    return(unname(as.matrix(grid[, rev(seq_len(nNoise)), drop = FALSE])))
  }
  design <- suppressMessages(DoE.base::oa.design(nlevels = rep(nLevels, nNoise), randomize = FALSE))
  unname(vapply(as.data.frame(design), function(column) as.integer(as.character(column)), integer(nrow(design))))
}

# sprintf() gives no key for zero factors (paste0() would give "factor")
.doeTaguchiFactorKeys <- function(nFactors) sprintf("factor%d", seq_len(nFactors))

.doeTaguchiGenerateDesign <- function(options, spec) {
  seed   <- .doeGetSeed(options)
  levels <- .doeTaguchiOrthogonalArray(spec[["arrayName"]], spec[["arrayColumns"]])
  set.seed(seed)
  display <- data.frame(ro = sample(seq_len(nrow(levels))), sro = seq_len(nrow(levels)))
  keys <- .doeTaguchiFactorKeys(spec[["nFactors"]])
  for (i in seq_len(spec[["nFactors"]])) {
    display[[keys[i]]] <- if (options[["codedOutput"]]) levels[, i] else spec[["levelLabels"]][[i]][levels[, i]]
  }
  if (options[["runOrder"]] == "runOrderRandom")
    display <- display[order(display[["ro"]]), , drop = FALSE]
  rownames(display) <- NULL

  list(display = display, responseNames = paste0("Y", seq_len(spec[["nResponses"]])), seed = seed)
}

# Levels per factor; with L18 the factor in the two-level column is named
.doeTaguchiLevelsText <- function(nLevels, factorNames) {
  if (length(unique(nLevels)) == 1L)
    return(as.character(nLevels[1L]))
  twoLevel <- nLevels == 2L
  gettextf("%1$d (%2$s), %3$d (other factors)", 2L, paste(factorNames[twoLevel], collapse = ", "), max(nLevels))
}

# For the standard two-level arrays, the interaction of the columns i and j is in column bitwXor(i, j)
.doeTaguchiConfoundedInteractions <- function(spec) {
  if (!spec[["array"]][["regularTwoLevel"]] || spec[["nFactors"]] < 3L)
    return(character(0))
  factorNames <- spec[["factorNames"]]
  columns     <- spec[["arrayColumns"]]
  out <- character(0)
  for (i in seq_len(spec[["nFactors"]] - 1L)) {
    for (j in (i + 1L):spec[["nFactors"]]) {
      confounded <- which(columns == bitwXor(columns[i], columns[j]))
      if (length(confounded) == 1L)
        out <- c(out, paste0(factorNames[i], " \u00D7 ", factorNames[j], " = ", factorNames[confounded]))
    }
  }
  out
}

.doeTaguchiDesignSummaryTable <- function(jaspResults, options, spec, exported) {
  if (!is.null(jaspResults[["designSummaryTable"]]))
    return()

  tb <- createJaspTable(title = gettext("Design Summary"), position = 1L)
  tb$addColumnInfo(name = "title",      title = gettext("Variable"),            type = "string")
  tb$addColumnInfo(name = "array",      title = gettext("Orthogonal array"),    type = "string")
  tb$addColumnInfo(name = "runs",       title = gettext("Runs"),                type = "integer")
  tb$addColumnInfo(name = "factors",    title = gettext("Control factors"),     type = "integer")
  tb$addColumnInfo(name = "columns",    title = gettext("Columns in array"),    type = "integer")
  tb$addColumnInfo(name = "levels",     title = gettext("Levels per factor"),   type = "string")
  if (options[["outerArrayType"]] == "noiseArray") {
    tb$addColumnInfo(name = "noiseFactors", title = gettext("Noise factors"),     type = "integer")
    tb$addColumnInfo(name = "outer",        title = gettext("Noise conditions"),  type = "integer")
  } else {
    tb$addColumnInfo(name = "outer",        title = gettext("Replicates"),        type = "integer")
  }
  tb$addColumnInfo(name = "total",      title = gettext("Total measurements"),  type = "integer")
  tb$transpose <- TRUE
  tb$dependOn(options = c(.doeTaguchiDesignBaseDependencies(), "displayDesign", "actualExporter", "exportDesignFile"))
  tb$addCitation(.doeTaguchiCitations())
  jaspResults[["designSummaryTable"]] <- tb

  if (is.character(spec)) {
    tb$setError(spec)
    return()
  }

  tb[["title"]]     <- gettext("Value")
  tb[["array"]]     <- spec[["arrayName"]]
  tb[["runs"]]      <- spec[["array"]][["runs"]]
  tb[["factors"]]   <- spec[["nFactors"]]
  tb[["columns"]]   <- length(spec[["array"]][["levels"]])
  tb[["levels"]]    <- .doeTaguchiLevelsText(spec[["nLevels"]], spec[["factorNames"]])
  if (options[["outerArrayType"]] == "noiseArray")
    tb[["noiseFactors"]] <- length(spec[["noiseNames"]])
  tb[["outer"]]     <- spec[["nResponses"]]
  tb[["total"]]     <- spec[["array"]][["runs"]] * spec[["nResponses"]]

  tb$addFootnote(gettextf("Columns of the array used: %1$s.",
                          paste0(spec[["factorNames"]], " = ", spec[["arrayColumns"]], collapse = ", ")))
  confounded <- .doeTaguchiConfoundedInteractions(spec)
  if (length(confounded) > 0L)
    tb$addFootnote(gettextf("Two-factor interactions confounded with a main effect: %1$s. Assign the factors to other columns if these interactions may be active.",
                            paste(confounded, collapse = ", ")))
  if (!options[["displayDesign"]])
    tb$addFootnote(gettext("Click 'Display design' to show the design."))
  .doeWorksheetExportFootnote(tb, options, exported)
}

.doeTaguchiDesignTable <- function(jaspResults, options, spec, design) {
  if (!is.null(jaspResults[["designTable"]]) || !options[["displayDesign"]])
    return()

  tb <- createJaspTable(title = gettextf("Taguchi Design (%1$s)", spec[["arrayName"]]), position = 2L)
  tb$dependOn(options = c(.doeTaguchiDesignBaseDependencies(), "displayDesign", "codedOutput", "runOrder"))
  jaspResults[["designTable"]] <- tb

  tb$addColumnInfo(name = "ro",  title = gettext("Run order"),      type = "integer")
  tb$addColumnInfo(name = "sro", title = gettext("Standard order"), type = "integer")
  keys <- .doeTaguchiFactorKeys(spec[["nFactors"]])
  for (i in seq_len(spec[["nFactors"]]))
    tb$addColumnInfo(name = keys[i], title = spec[["factorNames"]][i], type = "string", overtitle = gettext("Control factors"))
  overtitle <- if (options[["outerArrayType"]] == "noiseArray") gettext("Noise conditions") else gettext("Replicates")
  for (response in design[["responseNames"]])
    tb$addColumnInfo(name = response, title = response, type = "string", overtitle = overtitle)

  display <- design[["display"]]
  for (response in design[["responseNames"]])
    display[[response]] <- ""
  for (key in keys)
    display[[key]] <- as.character(display[[key]])

  tb$addFootnote(gettextf("Run order randomized with seed %1$s.", design[["seed"]]))
  tb$addFootnote(gettext("Enter the measurements of each run in the response columns."))
  tb$setData(display)
}

.doeTaguchiOuterArrayTable <- function(jaspResults, options, spec, design) {
  if (!is.null(jaspResults[["outerArrayTable"]]) || !options[["displayDesign"]] || options[["outerArrayType"]] != "noiseArray")
    return()

  tb <- createJaspTable(title = gettext("Outer Array (Noise Conditions)"), position = 3L)
  tb$dependOn(options = c(.doeTaguchiDesignBaseDependencies(), "displayDesign", "codedOutput"))
  jaspResults[["outerArrayTable"]] <- tb

  tb$addColumnInfo(name = "response", title = gettext("Response column"), type = "string")
  noiseKeys <- paste0("noise", seq_along(spec[["noiseNames"]]))
  for (i in seq_along(spec[["noiseNames"]]))
    tb$addColumnInfo(name = noiseKeys[i], title = spec[["noiseNames"]][i], type = "string", overtitle = gettext("Noise factors"))

  outer <- spec[["outerArray"]]
  rows  <- data.frame(response = design[["responseNames"]])
  for (i in seq_along(spec[["noiseNames"]]))
    rows[[noiseKeys[i]]] <- if (options[["codedOutput"]]) as.character(outer[, i]) else spec[["noiseLevelLabels"]][[i]][outer[, i]]
  tb$setData(rows)
}
