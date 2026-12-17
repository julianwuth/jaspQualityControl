#
# Copyright (C) 2013-2021 University of Amsterdam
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
doeFactorialInternal <- function(jaspResults, dataset, options, ...) {

  # 'repetitions' UI control is currently commented out in the QML; default to 0 so the
  # summary table and design generation don't receive NULL (see doeFactorial.qml).
  if (is.null(options[["repetitions"]]))
    options[["repetitions"]] <- 0L

  selectedRow <- options[["selectedRow"]]
  maximumRow <- .getMaximumRow(options)

  ready <- (selectedRow != -1L && (selectedRow + 1) <= maximumRow ) | # check if a row is selected, and if that row is possible (workaround for previously selected row that is now impossible getting stuck)
    options[["factorialType"]] == "generalFullFactorial" # If the design type is general full factorial no need to select a design

  summaryTableCreated <- .doeFactorialDesignSummaryTable(jaspResults, options)
  if (ready && is.null(.doeFactorialDesignError(options))) {
    error <- try({
      design <- .doeFactorialGenerateDesign(jaspResults, options)
    })

    if (isTryError(error)) {
      tb <- createJaspTable()
      tb$dependOn(options = .doeFactorialBaseDependencies())
      tb$setError(gettextf("The analysis failed with the following error message: %s", .extractErrorMessage(error)))
      jaspResults[["errorTable"]] <- tb
      return()
    }

    .doeFactorialDefiningRelationTable(jaspResults, options, design)

    .doeFactorialAliasTable(jaspResults, options, design)

    .doeFactorialGenerateDesignTable(jaspResults, options, design)

    if (is.null(design)) # specified generator type without generators
      return()
    factorNames <- .doeRsmCategorical2df(options[["categoricalVariables"]])[["name"]]
    # a file that cannot be written (e.g. a folder JASP may not write to) must not stop the analysis
    exported <- .doeWorksheetExport(options, design[["display"]], factorNames, 2L + seq_along(factorNames))
    # the summary table depends on the export options, so it is new whenever they change
    summaryTable <- jaspResults[["doeFactorialDesignSummaryTable"]]
    if (summaryTableCreated && !summaryTable$getError())
      .doeWorksheetExportFootnote(summaryTable, options, exported)
  }
}

.getMaximumRow <- function(options) {
  maxRowsSplitPlotDf <- data.frame("nFactors" = c(2, 3, 3, 4, 4, 4, 5, 5, 5, 6, 6, 6, 7, 7, 7),
                                   "nHTC" = c(1, 1, 2, 1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3),
                                   "nDesigns" = c(1, 1, 1, 2, 1, 1, 3, 2, 1, 3, 3, 2, 3, 3, 2))

  if (options[["factorialType"]] == "factorialTypeDefault") {
    nFactors <- options[["numberOfCategorical"]]
    # more than 20 factors keep the four rows of earlier versions
    nDesigns <- if (nFactors <= 20) sum(.doeFactorialTwoLevelCatalogue()[["factors"]] == nFactors) else 4
  } else if (options[["factorialType"]] == "factorialTypeSplit") {
    nFactors <- options[["numberOfCategorical"]]
    nFactors <- pmin(7, nFactors)
    nHTC <- options[["factorialDesignTypeSplitPlotNumberHardToChangeFactors"]]
    nHTC <- pmin(3, nHTC)
    nDesigns <- maxRowsSplitPlotDf$nDesigns[maxRowsSplitPlotDf$nFactors == nFactors & maxRowsSplitPlotDf$nHTC == nHTC]
  } else {
    nDesigns <- Inf
  }
 return(nDesigns)
}

# The two-level designs of the design table for 2 to 20 factors: the number of runs and the resolution of the first
# (minimum aberration) design of FrF2::catlg with that number of factors and runs, which FrF2 creates by default, in 16 to
# 128 runs, and also in 4 and 8 runs and the full factorial for up to 7 factors. The rows are in the same order as the
# design table of the form (twoLevelCatalogue in inst/qml/doeFactorial.qml), which must list the same designs.
# 16 to 20 factors keep the 16-run row of earlier versions (resolution "-"), so that the row numbers of saved analyses
# still select the same designs; 16 runs hold at most 15 factors, so selecting it gives an error (.doeFactorialDesignError).
.doeFactorialTwoLevelCatalogue <- function() {
  designs <- list(
    "2"  = list(c(4),                "Full"),
    "3"  = list(c(4, 8),             c("III", "Full")),
    "4"  = list(c(8, 16),            c("IV", "Full")),
    "5"  = list(c(8, 16, 32),        c("III", "V", "Full")),
    "6"  = list(c(8, 16, 32, 64),    c("III", "IV", "VI", "Full")),
    "7"  = list(c(8, 16, 32, 64, 128), c("III", "IV", "IV", "VII", "Full")),
    "8"  = list(c(16, 32, 64, 128),  c("IV", "IV", "V", "VIII")),
    "9"  = list(c(16, 32, 64, 128),  c("III", "IV", "IV", "VI")),
    "10" = list(c(16, 32, 64, 128),  c("III", "IV", "IV", "V")),
    "11" = list(c(16, 32, 64, 128),  c("III", "IV", "IV", "V")),
    "12" = list(c(16, 32, 64, 128),  c("III", "IV", "IV", "IV")),
    "13" = list(c(16, 32, 64, 128),  c("III", "IV", "IV", "IV")),
    "14" = list(c(16, 32, 64, 128),  c("III", "IV", "IV", "IV")),
    "15" = list(c(16, 32, 64, 128),  c("III", "IV", "IV", "IV")),
    "16" = list(c(16, 32, 64, 128),  c("-", "IV", "IV", "IV")),
    "17" = list(c(16, 32, 64, 128),  c("-", "III", "IV", "IV")),
    "18" = list(c(16, 32, 64, 128),  c("-", "III", "IV", "IV")),
    "19" = list(c(16, 32, 64, 128),  c("-", "III", "IV", "IV")),
    "20" = list(c(16, 32, 64, 128),  c("-", "III", "IV", "IV"))
  )
  catalogue <- do.call(rbind, lapply(names(designs), function(nFactors) {
    data.frame(factors = as.numeric(nFactors), runs = designs[[nFactors]][[1]], resolution = designs[[nFactors]][[2]])
  }))
  return(catalogue)
}

# "Full factorial", or the fraction 1/2^p of the full factorial, e.g. "1/4 fraction" for 5 factors in 8 runs
.doeFactorialFractionName <- function(nFactors, runs) {
  return(ifelse(runs == 2^nFactors, "Full factorial", sprintf("1/%d fraction", 2^nFactors %/% runs)))
}

.doeFactorialBaseDependencies <- function() {
  return(c(
    "numberOfCategorical",
    "categoricalNoLevels",
    "categoricalVariables",
    "selectedRow",
    "selectedDesign2",
    "factorialType",
    "factorialTypeSpecifyGenerators",
    "factorialDesignTypeSplitPlotNumberHardToChangeFactors",
    "blocks",
    "centerpoints",
    "replications",
    "repetitions",
    "setSeed",
    "seed",
    "randomSeed"
  ))
}

# Returns whether the table was created in this run (TRUE) or kept from an earlier run (FALSE)
.doeFactorialDesignSummaryTable <- function(jaspResults, options) {
  if (!is.null(jaspResults[["doeFactorialDesignSummaryTable"]])) {
    return(FALSE)
  }
  twoLevelDesign <- options[["factorialType"]] != "generalFullFactorial"
  tb <- createJaspTable(title = gettext("Design Summary"), position = 1L)
  tb$addColumnInfo(name = "title", title = gettext("Variable"), type = "string")
  tb$addColumnInfo(name = "catFactors", title = gettext("Factors"), type = "integer")
  tb$addColumnInfo(name = "baseRuns", title = gettext("Base runs"), type = "integer")
  if (twoLevelDesign) {
    tb$addColumnInfo(name = "baseBlocks", title = gettext("Base blocks"), type = "integer")
    tb$addColumnInfo(name = "centerpoints", title = gettext("Centre points per block"), type = "integer")
  }
  tb$addColumnInfo(name = "replications", title = gettext("Replications"), type = "integer")
  tb$addColumnInfo(name = "repetitions", title = gettext("Repetitions"), type = "integer")
  tb$addColumnInfo(name = "totalRuns", title = gettext("Total runs"), type = "integer")
  tb$addColumnInfo(name = "totalBlocks", title = gettext("Total blocks"), type = "integer")
  tb$transpose <- TRUE
  tb$dependOn(options = c("displayDesign", "actualExporter", "exportDesignFile", .doeFactorialBaseDependencies()))
  jaspResults[["doeFactorialDesignSummaryTable"]] <- tb
  tb[["title"]] <- gettext("Value")
  tb[["catFactors"]] <- options[["numberOfCategorical"]]
  designSpec <- .doeFactorialGetSelectedDesign(jaspResults, options)
  if (options[["factorialType"]] != "generalFullFactorial" && length(designSpec) == 0L) { # user did not select a design
    tb$addFootnote(gettext("Please select a row in the design table."))
    return(TRUE)
  }
  designError <- .doeFactorialDesignError(options)
  if (!is.null(designError)) {
    tb$setError(designError)
    return(TRUE)
  }
  tb[["replications"]] <- designSpec[["replications"]]
  tb[["repetitions"]] <- designSpec[["repetitions"]]
  if (twoLevelDesign) {
    tb[["baseRuns"]] <- designSpec[["runs"]]
    tb[["baseBlocks"]] <- designSpec[["blocks"]]
    if (designSpec[["legacyBlockAssignment"]])
      tb$addFootnote(gettext("This design uses the legacy block assignment."))
    tb[["centerpoints"]] <- designSpec[["centerpoints"]]
    runs <- (designSpec[["runs"]] * designSpec[["replications"]]) + (designSpec[["blocks"]] * designSpec[["centerpoints"]] * designSpec[["replications"]]) + designSpec[["repetitions"]]
    tb[["totalRuns"]] <- runs
    # every replicate has its own blocks, as in the Block column of the design table
    tb[["totalBlocks"]] <- if (designSpec[["blocks"]] > 1) designSpec[["blocks"]] * designSpec[["replications"]] else 1
  } else {
    df <- .doeRsmCategorical2df(options[["categoricalVariables"]])
    nLevels <- apply(df, 1, function(x) length(which(x[-1] != "")))
    baseRuns <- prod(nLevels)
    runs <- baseRuns * designSpec[["replications"]] + designSpec[["repetitions"]]
    tb[["baseRuns"]] <- baseRuns
    tb[["totalRuns"]] <- runs
    tb[["totalBlocks"]] <- 1
  }
  if (!is.na(runs) && runs > 1e+05) {
    tb$setError(gettext("Cannote create designs with more than 100000 total runs."))
    return(TRUE)
  }
  if (!options[["displayDesign"]]) {
    tb$addFootnote(gettext("Click 'Display design' to show the design."))
  }
  # the export footnote is added once the design is written (or could not be written)
  return(TRUE)
}

# A selected design that cannot be generated, or NULL: a two-level design table row with fewer runs than the factors need
.doeFactorialDesignError <- function(options) {
  if (options[["factorialType"]] %in% c("generalFullFactorial", "factorialTypeSplit"))
    return(NULL)
  designSpec <- .doeFactorialGetSelectedDesign(NULL, options)
  if (length(designSpec) == 0L || designSpec[["factors"]] < designSpec[["runs"]])
    return(NULL)
  return(gettextf("A %1$s-run design holds at most %2$s two-level factors. Select a design with %3$s or more runs.",
                  designSpec[["runs"]], designSpec[["runs"]] - 1, 2 * designSpec[["runs"]]))
}

.doeFactorialGetSelectedDesign <- function(jaspResults, options) {
  row <- options[["selectedRow"]] + 1L
  if (row <= 0L && options[["factorialType"]] != "generalFullFactorial") {
    return(list())
  }
  design <- .doeFactorialDefaultDesigns(jaspResults, options, row)
  return(design)
}

.doeFactorialDefaultDesigns <- function(jaspResults, options, row) {
  nFactors <- options[["numberOfCategorical"]]
  twoLevelDesign <- options[["factorialType"]] != "generalFullFactorial"
  if (!twoLevelDesign) {
    row <- 1
    designs <- data.frame(
      name = "Full factorial",
      runs = options[["categoricalNoLevels"]]^nFactors,
      resolution = "Full"
    )
  } else if (options[["factorialType"]] == "factorialTypeSplit") {
    nHtcFactors <- options[["factorialDesignTypeSplitPlotNumberHardToChangeFactors"]]
    if (nFactors == 2) {
      designs <- data.frame(
        name = "Full factorial",
        runs = 4,
        resolution = "Full"
      )
    } else if (nFactors == 3) {
      designs <- data.frame(
        name = "Full factorial",
        runs = 8,
        resolution = "Full"
      )
    } else if (nFactors == 4) {
      if (nHtcFactors == 1) {
        designs <- data.frame(
          name = c("1/2 fraction", "Full factorial"),
          runs = c(8, 16),
          resolution = c("IV", "Full")
        )
      } else {
        designs <- data.frame(
          name = "Full factorial",
          runs = 16,
          resolution = "Full"
        )
      }
    } else if (nFactors == 5) {
      if (nHtcFactors == 1) {
        designs <- data.frame(
          name = c("1/4 fraction", "1/2 fraction", "Full factorial"),
          runs = c(8, 16, 32),
          resolution = c("III", "V", "Full")
        )
      } else if (nHtcFactors == 2) {
        designs <- data.frame(
          name = c("1/2 fraction", "Full factorial"),
          runs = c(16, 32),
          resolution = c("V", "Full")
        )
      } else {
        designs <- data.frame(
          name = "Full factorial",
          runs = 32,
          resolution = "Full"
        )
      }
    } else if (nFactors == 6) {
      if (nHtcFactors <= 2) {
        designs <- data.frame(
          name = c("1/4 fraction", "1/2 fraction", "Full factorial"),
          runs = c(16, 32, 64),
          resolution = c("IV", "VI", "Full")
        )
      } else {
        designs <- data.frame(
          name = c("1/2 fraction", "Full factorial"),
          runs = c(32, 64),
          resolution = c("VI", "Full")
        )
      }
    } else if (nFactors == 7) {
      if (nHtcFactors <= 2) {
        designs <- data.frame(
          name = c("1/4 fraction", "1/2 fraction", "Full factorial"),
          runs = c(32, 64, 128),
          resolution = c("IV", "VII", "Full")
        )
      } else {
        designs <- data.frame(
          name = c("1/2 fraction", "Full factorial"),
          runs = c(64, 128),
          resolution = c("VII", "Full")
        )
      }
    } else if (nFactors > 7) {
      designs <- data.frame(
        name = "Full factorial",
        runs = 2^nFactors,
        resolution = "Full"
      )
    }
  } else if (nFactors <= 20) {
    catalogue <- .doeFactorialTwoLevelCatalogue()
    catalogue <- catalogue[catalogue[["factors"]] == nFactors, ]
    designs <- data.frame(
      name = .doeFactorialFractionName(nFactors, catalogue[["runs"]]),
      runs = catalogue[["runs"]],
      resolution = catalogue[["resolution"]]
    )
  } else {
    # more than 20 factors: the rows of earlier versions
    designs <- data.frame(
      name = c("1/256 fraction", "1/128 fraction", "1/64 fraction", "1/32 fraction"),
      runs = c(16, 32, 64, 128),
      resolution = c("III", "IV", "IV", "IV")
    )
  }
  if (row > nrow(designs)) { # a row index left over from a design table with more rows selects no design
    return(list())
  }
  design <- designs[row, ]
  design[["type"]] <- if (twoLevelDesign) "twoLevel" else "full"
  design[["factors"]] <- nFactors
  design[["replications"]] <- options[["replications"]]
  design[["repetitions"]] <- options[["repetitions"]]
  if (twoLevelDesign) {
    # only the settings that the design type uses: the form disables Blocks and Centre points for the types that ignore them,
    # but a disabled control keeps its value. Blocks are only implemented for the default generator, split-plot designs
    # have no centre points.
    design[["centerpoints"]] <- if (options[["factorialType"]] == "factorialTypeSplit") 0 else options[["centerpoints"]]
    blocks <- if (options[["factorialType"]] == "factorialTypeDefault") options[["blocks"]] else "1"
    # Numeric choices are the values written by earlier worksheets and exported R calls.
    design[["legacyBlockAssignment"]] <- blocks %in% c("2", "4", "8")
    design[["blocks"]] <- as.numeric(sub("^higherOrder", "", blocks))
  }
  return(design)
}

# Blocks are confounded with higher-order interactions (the default of FrF2 and of Minitab). Only when FrF2 cannot do that
# (a 2-factor interaction is unavoidable, e.g. 2^4 in 4 blocks) or when the treatment effects of that design are more aliased than
# with blocks confounded with 2-factor interactions (e.g. a lower resolution), the blocks may be confounded with 2-factor interactions.
# Earlier worksheets and R syntax keep the old blocks and run order, which
# came from alias.block.2fis = TRUE only, so that the worksheet still matches the experiment run with it.
.doeFactorialDefaultFrF2 <- function(designSpec, seed, legacyBlockAssignment) {
  generateDesign <- function(aliasBlock2fis) {
    FrF2::FrF2(
      nfactors = designSpec[["factors"]],
      nruns = designSpec[["runs"]],
      ncenter = designSpec[["centerpoints"]],
      replications = designSpec[["replications"]],
      blocks = designSpec[["blocks"]],
      alias.block.2fis = aliasBlock2fis,
      seed = seed
    )
  }
  # FrF2 can spend 20-35 seconds searching 64-run designs with 8 blocks and at least 8 factors,
  # and 4-18 seconds on larger screening designs. Skip those searches to keep the form responsive.
  # With 7 factors, 64 runs and 8 blocks, both calls give the same seven third-order block contrasts.
  # FrF2's search is heuristic. For 9 factors, 128 runs and 8 blocks, the fallback confounds CG
  # with blocks. On the same treatment runs, blocking by the signs of ABC, ADF and BEG gives
  # eight blocks of 16 runs and keeps all 36 two-factor interactions orthogonal to blocks.
  noSearch <- (designSpec[["blocks"]] == 8 && designSpec[["runs"]] == 64 && designSpec[["factors"]] >= 7) ||
    (designSpec[["blocks"]] > 2 && designSpec[["factors"]] > 12) || designSpec[["factors"]] > 20 || legacyBlockAssignment
  clearDesign <- NULL
  if (designSpec[["blocks"]] > 1 && !noSearch) {
    clearDesign <- try(generateDesign(FALSE), silent = TRUE)
  }
  design <- generateDesign(TRUE)
  if (!is.null(clearDesign) && !isTryError(clearDesign) &&
      !.doeFactorialMoreAliased(.doeFactorialTreatmentWordlengths(clearDesign), .doeFactorialTreatmentWordlengths(design))) {
    return(clearDesign)
  }
  return(design)
}

# The generalized word length pattern A3, A4 and A5 of the treatment effects only, without blocks, centre points and replications.
# The smaller the A3, then A4, then A5, the less the main effects and the 2-factor interactions are aliased.
.doeFactorialTreatmentWordlengths <- function(design) {
  dfDesign <- as.data.frame(design)
  x <- dfDesign[setdiff(colnames(dfDesign), "Blocks")]
  x[] <- lapply(x, function(column) as.numeric(as.character(column)))
  x <- unique(x[rowSums(x == 0) == 0, , drop = FALSE])
  x[] <- lapply(x, factor)
  wordlengths <- DoE.base::GWLP(x, kmax = min(5, ncol(x)))
  return(c(wordlengths, rep(0, 6 - length(wordlengths)))[4:6]) # the first is A0
}

.doeFactorialMoreAliased <- function(wordlengths, reference) {
  difference <- round(wordlengths - reference, 6)
  difference <- difference[difference != 0]
  return(length(difference) > 0 && difference[1] > 0)
}

# The effects that are confounded with the blocks: all effects whose contrast is constant within every block, but not
# within the whole design. Effects are tried by increasing order (until the contrasts of all blocks are found, or the number of
# effects tried reaches maxEffects), as only the lowest-order effects of an aliased group are shown. Returns one string per
# group of aliased effects, the lowest-order effects of the group joined by "=", ordered by their order, e.g. "ABCDE" or
# c("ABCD", "ABEF", "CDEF"); the attribute "orders" holds the order of each group.
.doeFactorialBlockConfounding <- function(design, maxEffects = 2e5) {
  dfDesign <- as.data.frame(design)
  factors <- setdiff(colnames(dfDesign), "Blocks")
  # as in FrF2::aliasprint: "AB", but "F1:F2" for the factor names of designs with more than 50 factors
  separator <- if (all(nchar(factors) == 1)) "" else ":"
  x <- vapply(dfDesign[factors], function(column) as.numeric(as.character(column)), numeric(nrow(dfDesign)))
  # blocks are labelled "<block>.<replication>" with replications and every replicate has the same blocks
  block <- sub("\\..*$", "", as.character(dfDesign[["Blocks"]]))
  keep <- rowSums(x == 0) == 0 & !duplicated(data.frame(block, x)) # no centre points
  x <- x[keep, , drop = FALSE]
  block <- block[keep]
  blockSizes <- as.vector(table(block))
  nContrasts <- length(blockSizes) - 1 # contrasts between the blocks
  nFactors <- length(factors)

  groups <- list() # effects with the same contrast (up to the sign) of the lowest order
  groupOrders <- numeric(0)
  tried <- 0
  for (order in seq_len(nFactors)) {
    tried <- tried + choose(nFactors, order)
    if (tried > maxEffects || length(groups) == nContrasts) {
      break
    }
    combinations <- utils::combn(nFactors, order)
    for (first in seq(1, ncol(combinations), by = 5000)) {
      chunk <- combinations[, first:min(first + 4999, ncol(combinations)), drop = FALSE]
      effects <- x[, chunk[1, ], drop = FALSE]
      for (i in seq_len(order)[-1]) {
        effects <- effects * x[, chunk[i, ], drop = FALSE]
      }
      constantWithinBlocks <- colSums(abs(rowsum(effects, block)) == blockSizes) == length(blockSizes)
      for (i in which(constantWithinBlocks & abs(colSums(effects)) < nrow(x))) {
        key <- paste(effects[, i] * effects[1, i], collapse = "")
        if (is.null(groups[[key]])) {
          groupOrders[key] <- order
          groups[[key]] <- character(0)
        }
        if (groupOrders[[key]] == order) {
          groups[[key]] <- c(groups[[key]], paste(factors[chunk[, i]], collapse = separator))
        }
      }
    }
  }
  if (length(groups) == 0) {
    return(character(0))
  }
  groups <- lapply(groups, sort)
  groups <- groups[order(groupOrders[names(groups)], vapply(groups, `[`, character(1), 1))]
  result <- unname(vapply(groups, paste, character(1), collapse = "="))
  attr(result, "orders") <- unname(groupOrders[names(groups)])
  return(result)
}

# The generators and the defining relation of the treatment factors of a regular two-level design, found from the design
# itself (without blocks, centre points and replications), so that they hold for the default, the specified and the split-plot
# designs alike. Every factor whose column is the product of earlier factors (up to the sign) is generated by them,
# e.g. E = ABC; the other factors form the base design. A generator E = ABC gives the word ABCE (the product of the columns
# of a word is the same in every run); the defining relation holds all products of the generator words, where the product
# of two words keeps the letters that are in one of them only (A^2 = I). Returns the generators and the words with their
# signs, in the order g1, g2, g1g2, g3, g1g3, ... (Montgomery, Design and Analysis of Experiments, ch. 8).
.doeFactorialDefiningRelation <- function(design, maxGenerators = 16) {
  dfDesign <- as.data.frame(design)
  factors <- setdiff(colnames(dfDesign), "Blocks")
  separator <- if (all(nchar(factors) == 1)) "" else ":"
  x <- vapply(dfDesign[factors], function(column) as.numeric(as.character(column)), numeric(nrow(dfDesign)))
  x <- unique(x[rowSums(x == 0) == 0, , drop = FALSE])
  nFactors <- length(factors)
  # in GF(2): a run at -1 is 1, the product of columns is the sum (exclusive or) of their bits, a constant column -1 is all 1
  bits <- x < 0
  basisBits <- list(rep(TRUE, nrow(bits))) # the intercept, so that a product of -1 in every run is found too
  basisTerms <- list(c(TRUE, rep(FALSE, nFactors))) # intercept, then the factors whose sum gives the basis vector
  pivots <- 1L
  generatorTerms <- list()
  for (j in seq_len(nFactors)) {
    v <- bits[, j]
    term <- c(FALSE, seq_len(nFactors) == j)
    for (i in seq_along(basisBits)) {
      if (v[pivots[i]]) {
        v <- xor(v, basisBits[[i]])
        term <- xor(term, basisTerms[[i]])
      }
    }
    if (any(v)) {
      basisBits[[length(basisBits) + 1L]] <- v
      basisTerms[[length(basisTerms) + 1L]] <- term
      pivots <- c(pivots, which(v)[1])
    } else { # factor j is the product of the other factors of the word, with sign -1 when the intercept is in it
      generatorTerms[[length(generatorTerms) + 1L]] <- term
    }
  }
  wordName <- function(word, sign) paste0(if (sign < 0) "-" else "", paste(factors[word], collapse = separator))
  generators <- vapply(generatorTerms, function(term) {
    word <- term[-1]
    generated <- max(which(word))
    word[generated] <- FALSE
    paste(factors[generated], "=", wordName(word, if (term[1]) -1 else 1))
  }, character(1))
  result <- list(generators = generators, words = character(0), lengths = numeric(0), nWords = 2^length(generatorTerms) - 1)
  if (length(generatorTerms) == 0 || length(generatorTerms) > maxGenerators) {
    return(result)
  }
  words <- matrix(FALSE, nrow = 0, ncol = nFactors)
  signs <- numeric(0)
  for (term in generatorTerms) {
    generatorWord <- term[-1]
    generatorSign <- if (term[1]) -1 else 1
    products <- if (nrow(words) > 0) t(apply(words, 1, xor, generatorWord)) else words
    words <- rbind(words, generatorWord, products)
    signs <- c(signs, generatorSign, signs * generatorSign)
  }
  result[["words"]] <- vapply(seq_len(nrow(words)), function(i) wordName(words[i, ], signs[i]), character(1))
  result[["lengths"]] <- unname(rowSums(words))
  return(result)
}

.doeFactorialRomanNumeral <- function(number) {
  return(as.character(utils::as.roman(number)))
}

.doeFactorialBlockAliasRow <- function(blockEffects) {
  if (length(blockEffects) == 0) {
    return(character(0))
  }
  return(gettextf("Blocks = %s", paste(blockEffects, collapse = ", ")))
}

.doeFactorialGenerateDesign <- function(jaspResults, options) {
  seed <- .doeGetSeed(options)
  twoLevelDesign <- options[["factorialType"]] != "generalFullFactorial"
  df <- .doeRsmCategorical2df(options[["categoricalVariables"]])
  designSpec <- .doeFactorialGetSelectedDesign(jaspResults, options)
  if (length(designSpec) == 0) {
    stop("No generator provided.")
  }
  if (length(unique(df[["name"]])) != options[["numberOfCategorical"]]) {
    stop("Duplicate factor names are not allowed.")
  }
  if (twoLevelDesign) {
    if (options[["factorialType"]] == "factorialTypeDefault") {
      design <- .doeFactorialDefaultFrF2(designSpec, seed, designSpec[["legacyBlockAssignment"]])
    } else if (options[["factorialType"]] == "factorialTypeSpecify") {
      entries <- unlist(strsplit(options[["factorialTypeSpecifyGenerators"]], "[,; \t\n\r]+"))
      entries <- trimws(entries)
      entries <- entries[nzchar(entries)]
      if (length(entries) == 0)
        return()

      nFactors    <- designSpec[["factors"]]
      k           <- log2(designSpec[["runs"]])
      p           <- nFactors - k
      # factor letters as in FrF2 and the design output: A, B, ..., H, J, K, ... (I is the identity). Earlier versions labelled
      # the 9th factor I, so a generator for I (never a valid letter otherwise) marks such a saved input, with I, J, K, ...
      # for the 9th, 10th, 11th factor
      factorLetters <- LETTERS[-9]
      if (any(grepl("^\\s*I\\s*=", entries, ignore.case = TRUE)))
        factorLetters <- LETTERS
      baseLabels  <- factorLetters[seq_len(k)]
      addedLabels <- factorLetters[seq_len(p) + k]

      if (p == 0)
        stop(gettext("The selected design is a full factorial; no generators can be specified."))

      splitEntries <- strsplit(entries, "=")
      hasLHS       <- lengths(splitEntries) == 2L

      if (any(hasLHS) && !all(hasLHS))
        stop(gettext("All generators must either all include a factor name (e.g., D=ABC) or none should."))

      if (all(hasLHS)) {
        lhsVec <- toupper(trimws(vapply(splitEntries, `[[`, character(1L), 1L)))
        rhsVec <- toupper(trimws(vapply(splitEntries, `[[`, character(1L), 2L)))

        invalidLHS <- lhsVec[!lhsVec %in% addedLabels]
        if (length(invalidLHS) > 0)
          stop(gettextf(
            "Only the final %1$s factor(s) can be defined by a generator: %2$s.",
            p, paste(addedLabels, collapse = ", ")
          ))

        if (length(entries) != p)
          stop(gettextf(
            "Expected %1$s generator(s) for added factor(s) %2$s, but got %3$s.",
            p, paste(addedLabels, collapse = ", "), length(entries)
          ))

        if (anyDuplicated(lhsVec)) {
          dupes <- unique(lhsVec[duplicated(lhsVec)])
          stop(gettextf("Factor(s) defined more than once in generators: %s.", paste(dupes, collapse = ", ")))
        }

        for (i in seq_along(rhsVec)) {
          rhs     <- sub("^[+-]", "", rhsVec[i])
          unknown <- setdiff(strsplit(rhs, "")[[1]], baseLabels)
          if (length(unknown) > 0)
            stop(gettextf(
              "Generator for %1$s references non-base or unknown factor(s): %2$s. Base factors are: %3$s.",
              lhsVec[i], paste(unknown, collapse = ", "), paste(baseLabels, collapse = ", ")
            ))
        }

        gen <- rhsVec[order(match(lhsVec, addedLabels))]

      } else {
        rhsVec <- toupper(trimws(vapply(splitEntries, `[[`, character(1L), 1L)))

        if (length(entries) != p)
          stop(gettextf(
            "Expected %1$s generator(s) for added factor(s) %2$s, but got %3$s.",
            p, paste(addedLabels, collapse = ", "), length(entries)
          ))

        for (i in seq_along(rhsVec)) {
          rhs     <- sub("^[+-]", "", rhsVec[i])
          unknown <- setdiff(strsplit(rhs, "")[[1]], baseLabels)
          if (length(unknown) > 0)
            stop(gettextf(
              "Generator %1$s references non-base or unknown factor(s): %2$s. Base factors are: %3$s.",
              i, paste(unknown, collapse = ", "), paste(baseLabels, collapse = ", ")
            ))
        }

        gen <- rhsVec
      }

      design <- FrF2::FrF2(
        nfactors         = designSpec[["factors"]],
        nruns            = designSpec[["runs"]],
        generators       = gen,
        ncenter          = designSpec[["centerpoints"]],
        replications     = designSpec[["replications"]],
        alias.block.2fis = TRUE,
        seed             = seed
      )
    } else if (options[["factorialType"]] == "factorialTypeSplit") {
      design <- FrF2::FrF2(
        nfactors = designSpec[["factors"]],
        nruns = designSpec[["runs"]],
        hard = options[["factorialDesignTypeSplitPlotNumberHardToChangeFactors"]],
        replications = designSpec[["replications"]],
        alias.block.2fis = TRUE,
        seed = seed
      )
    }
  } else {
    nLevels <- apply(df, 1, function(x) length(which(x[-1] != "")))
    design <- DoE.base::fac.design(
      nfactors = designSpec[["factors"]],
      nlevels = nLevels,
      factor.names = df[["name"]],
      replications = designSpec[["replications"]],
      seed = seed
    )
  }
  result <- list()
  result[["type"]] <- if (twoLevelDesign) "twoLevel" else "full"
  result[["design"]] <- design
  if (twoLevelDesign) {
    aliases <- FrF2::aliasprint(design)
    aliasRows <- c(aliases[["main"]], aliases[["fi2"]])
    blockEffects <- character(0)
    if (options[["factorialType"]] == "factorialTypeDefault" && designSpec[["blocks"]] > 1) {
      blockEffects <- .doeFactorialBlockConfounding(design)
    }
    if (options[["showDefiningRelation"]])
      result[["definingRelation"]] <- .doeFactorialDefiningRelation(design)
    result[["aliases"]] <- list()
    result[["aliases"]]$data <- data.frame(Aliases = c(.doeFactorialBlockAliasRow(blockEffects), aliasRows))
    codes <- setdiff(names(as.data.frame(design)), "Blocks")
    if (length(codes) == nrow(df) && !identical(codes, as.character(df[["name"]]))) {
      mapping <- paste(codes, encodeString(as.character(df[["name"]]), quote = '"'), sep = " = ")
      result[["aliases"]]$factorKey <- gettextf("Factor codes in worksheet order: %s.", paste(mapping, collapse = ", "))
    }
    if (length(aliasRows) == 0) {
      # 2-factor interactions confounded with blocks can also be aliased with each other (e.g. "Blocks = AB=CE")
      result[["aliases"]]$note <- if (any(attr(blockEffects, "orders") <= 2)) {
        gettext("No aliasing among main effects and 2-factor interactions, except for the 2-factor interactions confounded with blocks.")
      } else {
        gettext("No aliasing among main effects and 2-factor interactions.")
      }
    }
  }
  runOrder <- 1:nrow(design)
  runOrderInfo <- DoE.base::run.order(design)
  standardOrder <- as.numeric(runOrderInfo[["run.no.in.std.order"]])
  dfDesign <- as.data.frame(design)
  if (!twoLevelDesign) {
    dfDesign <- as.data.frame(apply(dfDesign, 2, as.numeric))
  }

  blocked <- options[["factorialType"]] == "factorialTypeDefault" && designSpec[["blocks"]] > 1
  if (twoLevelDesign && designSpec[["centerpoints"]] > 0) {
    standardOrder <- .doeFactorialCenterPointStandardOrder(runOrderInfo, designSpec[["runs"]], designSpec[["replications"]])
  }
  outDesign <- if (blocked) dfDesign[2:(nrow(df)+1)] else dfDesign[1:nrow(df)]
  colnames(outDesign) <- .doeFactorialFactorKeys(df[["name"]])
  display <- cbind(ro = runOrder, sro = standardOrder, outDesign)

  if (!is.null(dfDesign[["Blocks"]])) {
    # with replications every replicate gets its own blocks ("<block>.<replication>"), which are randomized separately,
    # so they keep their own number; without blocking the labels are only the replication, shown in its own column
    block <- if (blocked) as.numeric(dfDesign[["Blocks"]]) else rep(1, nrow(dfDesign))
    display <- cbind(display, Block = block)
  }
  if (twoLevelDesign) {
    display <- .doeFactorialAddCenterPoints(designSpec, display)
  }
  if (designSpec[["replications"]] > 1) { # the last part of "<standard order>.<replication>"
    display[["Replication"]] <- as.numeric(sub("^.*\\.", "", as.character(runOrderInfo[["run.no.std.rp"]])))
  }
  display <- .doeFactorialAddRandomRepeats(options, display)
  display <- .doeFactorialSetDisplayOrder(options, display)
  display <- .doeFactorialDecodeDesign(options, display)
  result[["display"]] <- display
  result[["seed"]] <- seed
  return(result)
}

# FrF2 labels the centre points "0" (blocked designs: runs "<run>.<block>.<run in block>", centre points "0.<block>.0"), so the
# factor level codes of these labels are no run numbers. The factorial runs keep their run number (as without centre points), the
# centre points of every replicate are numbered after its factorial runs, block by block (after the corner points)
.doeFactorialCenterPointStandardOrder <- function(runOrderInfo, nRuns, replications) {
  labels <- strsplit(as.character(runOrderInfo[["run.no.in.std.order"]]), ".", fixed = TRUE)
  run <- as.numeric(vapply(labels, `[`, character(1), 1))
  block <- as.numeric(vapply(labels, `[`, character(1), 2))
  replication <- if (replications > 1) as.numeric(sub("^.*\\.", "", as.character(runOrderInfo[["run.no.std.rp"]]))) else rep(1, length(run))
  standardOrder <- run
  for (r in unique(replication)) {
    centerPoints <- which(run == 0 & replication == r)
    centerPoints <- centerPoints[order(block[centerPoints])] # within a block in run order
    standardOrder[centerPoints] <- nRuns + seq_along(centerPoints)
  }
  return(standardOrder)
}

# Without "Set seed", use the seed drawn by the QML form when the analysis was created; it is an option,
# so it is saved in the .jasp file and the run order is the same after reopening (a jaspResults state is not saved)
.doeGetSeed <- function(options) {
  if (options[["setSeed"]])
    return(options[["seed"]])
  return(options[["randomSeed"]])
}

.doeFactorialAddCenterPoints <- function(designSpec, display) {
  indices <- (1 + 2):ncol(display)
  if (designSpec[["centerpoints"]] > 0) {
    display[, indices] <- sapply(display[, indices], as.numeric)
  } else {
    display[, indices] <- sapply(display[, indices], as.numeric) * 2 - 3
  }
  return(display)
}

.doeFactorialAddRandomRepeats <- function(options, display) {
  if (options[["repetitions"]] > 0) {
    replace <- options[["repetitions"]] > nrow(display)
    reps <- sample(seq_len(nrow(display)), options[["repetitions"]], replace)
    for (i in reps) {
      display <- rbind(display[1:i, ], display[i, ], display[-(1:i), ])
    }
    display[["ro"]] <- seq_len(nrow(display))
  }
  return(display)
}

.doeFactorialSetDisplayOrder <- function(options, display) {
  if (options[["runOrder"]] == "runOrderRandom") {
    display <- display[order(display[["ro"]]), ]
  } else {
    display <- display[order(display[["sro"]]), ]
  }
  return(display)
}

.doeFactorialDecodeDesign <- function(options, display) {
  twoLevelDesign <- options[["categoricalNoLevels"]] == 2
  # Decode the blocks column: number the blocks in standard order, replicate by replicate, so that a run keeps its block
  # number in both run orders
  if ("Block" %in% colnames(display)) {
    standardOrder <- if ("Replication" %in% colnames(display)) order(display[["Replication"]], display[["sro"]]) else order(display[["sro"]])
    display[["Block"]] <- match(display[["Block"]], unique(display[["Block"]][standardOrder]))
  }
  # Decode the design
  if (!options[["codedOutput"]]) {
    # Decode factor levels
    df <- .doeRsmCategorical2df(options[["categoricalVariables"]])
    factorIndices <- 2L + seq_len(nrow(df))
    for (i in seq_len(length(factorIndices))) {
      column <- as.factor(display[, factorIndices[i]])
      factorLevels <- levels(column)
      factorLevels <- factorLevels[factorLevels != "0"]
      for (j in seq_len(length(factorLevels))) {
        rowIndices <- which(column == factorLevels[j])
        display[rowIndices, factorIndices[i]] <- df[i, 1 + j]
      }
      if (twoLevelDesign) {
        rowIndices <- which(column == "0")
        display[rowIndices, factorIndices[i]] <- "center"
      }
    }
  }
  return(display)
}

.doeFactorialFactorKeys <- function(names) {
  tail(make.unique(c("ro", "sro", "Block", "Replication", names)), length(names))
}

.doeFactorialAliasTable <- function(jaspResults, options, design) {
  if (!is.null(jaspResults[["showAliasStructure"]]) || !options[["showAliasStructure"]] || options[["factorialType"]] == "generalFullFactorial") {
    return()
  }
  tb <- createJaspTable(title = gettext("Alias Structure"), position = 3L)
  tb$dependOn(options = c("showAliasStructure", .doeFactorialBaseDependencies()))
  jaspResults[["showAliasStructure"]] <- tb
  if (jaspResults$getError() || is.null(design)) {
    .doeFactorialNoGeneratorsFootnote(tb, options, design)
    return()
  }
  tb$setData(design[["aliases"]]$data)
  if (!is.null(design[["aliases"]]$factorKey))
    tb$addFootnote(design[["aliases"]]$factorKey)
  if (!is.null(design[["aliases"]]$note)) {
    tb$addFootnote(design[["aliases"]]$note)
  }
}

.doeFactorialNoGeneratorsFootnote <- function(tb, options, design) {
  if (is.null(design) && options[["factorialType"]] == "factorialTypeSpecify")
    tb$addFootnote(gettext("Enter the design generators (e.g. E=ABC) to show this table."))
}

.doeFactorialDefiningRelationTable <- function(jaspResults, options, design, maxWords = 63) {
  if (!is.null(jaspResults[["showDefiningRelation"]]) || !options[["showDefiningRelation"]] || options[["factorialType"]] == "generalFullFactorial") {
    return()
  }
  tb <- createJaspTable(title = gettext("Defining Relation"), position = 2L)
  tb$addColumnInfo(name = "term", title = "", type = "string")
  tb$addColumnInfo(name = "value", title = gettext("Value"), type = "string")
  tb$dependOn(options = c("showDefiningRelation", .doeFactorialBaseDependencies()))
  jaspResults[["showDefiningRelation"]] <- tb
  if (jaspResults$getError() || is.null(design)) {
    .doeFactorialNoGeneratorsFootnote(tb, options, design)
    return()
  }
  relation <- design[["definingRelation"]]
  if (length(relation[["generators"]]) == 0) {
    tb$setData(data.frame(
      term = c(gettext("Generators"), gettext("Defining relation"), gettext("Resolution")),
      value = c(gettext("None (full factorial)"), "I", gettext("Full"))
    ))
  } else {
    rows <- data.frame(term = gettext("Generators"), value = paste(relation[["generators"]], collapse = ", "))
    if (length(relation[["words"]]) > 0) {
      lengths <- relation[["lengths"]]
      shown <- seq_along(lengths)
      if (length(shown) > maxWords) { # the shortest words, in the order of the defining relation
        shown <- sort(order(lengths, seq_along(lengths))[seq_len(maxWords)])
        tb$addFootnote(gettextf("The defining relation has %1$s words; only the %2$s shortest are shown.", length(lengths), maxWords))
      }
      wordLengths <- seq(min(3, lengths), max(lengths))
      pattern <- paste0("A", wordLengths, " = ", vapply(wordLengths, function(l) sum(lengths == l), numeric(1)), collapse = ", ")
      rows <- rbind(rows, data.frame(
        term = c(gettext("Defining relation"), gettext("Resolution"), gettext("Word length pattern")),
        value = c(paste(c("I", relation[["words"]][shown]), collapse = " = "), .doeFactorialRomanNumeral(min(lengths)), pattern)
      ))
    } else {
      tb$addFootnote(gettextf("The defining relation has %s words; it is too long to show.", format(relation[["nWords"]], scientific = FALSE, big.mark = ",")))
    }
    tb$setData(rows)
    tb$addFootnote(gettext("Each word of the defining relation is a product of factor columns that equals +1 in every run (-1 for a word with a minus sign). Two effects are aliased when their product is a word; the resolution is the length of the shortest word."))
  }
  if (!is.null(design[["aliases"]]$factorKey))
    tb$addFootnote(design[["aliases"]]$factorKey)
  if (options[["factorialType"]] == "factorialTypeDefault" && options[["blocks"]] != "1")
    tb$addFootnote(gettext("The defining relation is that of the treatment factors; the effects confounded with the blocks are shown in the Alias Structure table."))
}

.doeFactorialGenerateDesignTable <- function(jaspResults, options, design) {
  if (!is.null(jaspResults[["displayDesign"]]) || !options[["displayDesign"]]) {
    return()
  }
  df <- .doeRsmCategorical2df(options[["categoricalVariables"]])
  tb <- createJaspTable(title = gettext("Factorial Design"), position = 4L)
  factorNames <- jaspBase::decodeColNames(df[["name"]])
  metadataTitle <- function(title) if (title %in% factorNames) gettextf("%s (design)", title) else title
  tb$addColumnInfo(name = "ro", title = metadataTitle(gettext("Run Order")), type = "integer")
  tb$addColumnInfo(name = "sro", title = metadataTitle(gettext("Standard Order")), type = "integer")
  for (i in 1:options[["numberOfCategorical"]]) {
    tb$addColumnInfo(name = .doeFactorialFactorKeys(df[["name"]])[i], title = df[["name"]][i], type = "string")
  }
  if ("Block" %in% colnames(design[["display"]])) {
    tb$addColumnInfo(name = "Block", title = metadataTitle(gettext("Block")), type = "integer")
  }
  if ("Replication" %in% colnames(design[["display"]])) {
    tb$addColumnInfo(name = "Replication", title = metadataTitle(gettext("Replication")), type = "integer")
  }
  tb$dependOn(options = c("displayDesign", "codedOutput", "runOrder", .doeFactorialBaseDependencies()))
  if (options[["factorialType"]] == "factorialTypeSplit") {
    tb$addFootnote(gettextf("Hard-to-change factors: %1$s", paste0(df[["name"]][1:options[["factorialDesignTypeSplitPlotNumberHardToChangeFactors"]]], collapse = ", ")))
  }
  jaspResults[["displayDesign"]] <- tb
  if (!is.null(design[["seed"]]))
    tb$addFootnote(gettextf("Run order randomized with seed %1$s.", design[["seed"]]))
  if (jaspResults$getError()) {
    return()
  }
  tb$setData(design[["display"]])
}

## NOT USED ###

.doeFactorialGetResolution <- function(options, runs) {
  # Resolution based on SKF's diagram
  sumResolution <- runs + options[["numberOfCategorical"]]
  resolution.Full <- c(6, 11, 20, 37, 70, 135)
  resolution.six <- c(38, 137)
  resolution.Five <- c(21, 72, 138, 139)
  resolution.three <- c(7, 13, 14, 15, 25, 26, 27, 28, 29, 30, 31)

  if (sumResolution %in% resolution.Full) {
    resolution <- "Full"
  } else if (sumResolution %in% resolution.six) {
    resolution <- "VI"
  } else if (sumResolution %in% resolution.Five) {
    resolution <- "V"
  } else if (sumResolution %in% resolution.three) {
    resolution <- "III"
  } else if (any(sumResolution == 137)) {
    resolution <- "VIII"
  } else if (any(sumResolution == 71)) {
    resolution <- "VII"
  } else {
    resolution <- "III"
  }
  return(resolution)
}
