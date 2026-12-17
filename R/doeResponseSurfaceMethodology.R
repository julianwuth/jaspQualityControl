#
# Copyright (C) 2013-2018 University of Amsterdam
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
doeResponseSurfaceMethodologyInternal <- function(jaspResults, dataset, options, ...) {

  ready <- options[["selectedRow"]] != -1L && !(options[["designType"]] == "boxBehnkenDesign" && options[["selectedRow"]] > 0) # simple way of stopping box behnken design from crashing if select row is still > 0 from previous CCD selection

  summaryTableCreated <- if (ready) .doeRsmDesignSummaryTable(jaspResults, options) else FALSE

  # a row index left over from a design table with more rows (e.g. after lowering the number of factors) selects no design
  if (ready && !jaspResults$getError() && is.null(.doeRsmDesignError(options)) &&
      length(.doeGetSelectedDesign(options)) != 0L) {

    # the design is also exported when it is not displayed
    design <- .doeRsmGenerateDesign(options, jaspResults)
    if (options[["displayDesign"]])
      .doeRsmGenerateDesignTable(jaspResults, options, design)

    # export with the entered factor names: continuous factors follow the run order columns, discrete factors are last
    nContinuous <- options[["numberOfContinuous"]]
    nCategorical <- options[["numberOfCategorical"]]
    # an empty table column arrives as list(), so unlist; without discrete factors their table can be empty
    continuousNames <- as.character(unlist(options[["continuousVariables"]][[1L]][["values"]]))[seq_len(nContinuous)]
    categoricalNames <- if (nCategorical > 0) as.character(unlist(options[["categoricalVariables"]][[1L]][["values"]]))[seq_len(nCategorical)] else character(0)
    factorNames <- c(continuousNames, categoricalNames)
    factorIndices <- c(2L + seq_len(nContinuous), ncol(design) - nCategorical + seq_len(nCategorical))
    # a file that cannot be written (e.g. a folder JASP may not write to) must not stop the analysis
    exported <- .doeWorksheetExport(options, design, factorNames, factorIndices)
    # the summary table depends on the export options, so it is new whenever they change
    if (summaryTableCreated)
      .doeWorksheetExportFootnote(jaspResults[["doeRsmDesignSummaryTable"]], options, exported)
  }

}

# Returns whether the table was created in this run (TRUE) or kept from an earlier run (FALSE)
.doeRsmDesignSummaryTable <- function(jaspResults, options) {

  if (!is.null(jaspResults[["doeRsmDesignSummaryTable"]]))
    return(FALSE)

  tb <- createJaspTable(title = gettext("Design Summary"), position = 1L)
  tb$addColumnInfo(name = "title",       title = gettext("Variable"),               type = "string")
  tb$addColumnInfo(name = "contFactors", title = gettext("Continuous factors"),     type = "integer")
  tb$addColumnInfo(name = "catFactors",  title = gettext("Discrete factors"),    type = "integer")

  tb$addColumnInfo(name = "baseRuns",    title = gettext("Base runs"),              type = "integer")

  ccdBlocked <- options[["designType"]] == "centralCompositeDesign" && options[["separateAxialBlock"]]
  if (!options[["designType"]] == "centralCompositeDesign" || ccdBlocked)
    tb$addColumnInfo(name = "baseBlocks",  title = gettext("Base blocks"),            type = "integer")

  tb$addColumnInfo(name = "replicates",  title = gettext("Replicates"),             type = "integer")
  tb$addColumnInfo(name = "totalRuns",   title = gettext("Total runs"),             type = "integer")


  if (!options[["designType"]] == "centralCompositeDesign" || ccdBlocked)
    tb$addColumnInfo(name = "totalBlocks", title = gettext("Total blocks"),           type = "integer")

  if (options[["designType"]] == "centralCompositeDesign") {
    cubeTitle <- if (ccdBlocked && options[["cubeBlocks"]] != "1") gettext("Centre points per cube block") else gettext("Centre points in cube")
    tb$addColumnInfo(name = "cube",         title = cubeTitle,                         type = "integer")
    tb$addColumnInfo(name = "axial",        title = gettext("Centre points in axial"), type = "integer")
    tb$addColumnInfo(name = "alpha",        title = "\U03B1",                          type = "number")
  } else {
    tb$addColumnInfo(name = "centerpoints", title = gettext("Centre points"),          type = "integer")
  }
  tb$transpose <- TRUE
  tb$dependOn(options = c(
    "numberOfContinuous", "continuousVariables", "numberOfCategorical", "selectedRow", "replicates", "selectedDesign2",
    "alphaType", "customAlphaValue", "centerPointType", "customCubeBlock", "customAxialBlock",
    "designType", "displayDesign", "categoricalNoLevels", "categoricalVariables", "separateAxialBlock", "cubeBlocks",
    "exportDesignFile", "actualExporter"
  ))

  tb[["title"]]       <- gettext("Value")
  tb[["contFactors"]] <- options[["numberOfContinuous"]]
  tb[["catFactors"]]  <- options[["numberOfCategorical"]]

  jaspResults[["doeRsmDesignSummaryTable"]] <- tb

  designError <- .doeRsmDesignError(options)
  if (!is.null(designError)) {
    tb$setError(designError)
    return(TRUE)
  }

  designSpec <- .doeGetSelectedDesign(options)

  if (length(designSpec) == 0L) { # user did not select a design
    tb$addFootnote(gettext("Please select a row in the design table."))
  } else {
    baseRuns <- designSpec[["runs"]]
    replicates <- designSpec[["replicates"]]
    nFac <- options[["numberOfCategorical"]]
    if (nFac > 0) {
      df <- .doeRsmCategorical2df(options[["categoricalVariables"]])
      nLevels <- apply(df, 1, function(x) length(which(!x[-1] %in% c("", " "))))
      facMultiplier <- prod(nLevels)
    } else {
      facMultiplier <- 1
    }
    totalRuns <- baseRuns * replicates * facMultiplier
    tb[["baseRuns"]]    <- baseRuns
    tb[["replicates"]]  <- replicates
    tb[["totalRuns"]]   <- totalRuns

    if (options[["designType"]] == "centralCompositeDesign") {
      tb[["cube"]]         <- designSpec[["cube"]]
      tb[["axial"]]        <- designSpec[["axial"]]
      tb[["alpha"]]        <- designSpec[["alpha"]]
      if (ccdBlocked) {
        tb[["baseBlocks"]]  <- designSpec[["cubeBlocks"]] + 1
        tb[["totalBlocks"]] <- (designSpec[["cubeBlocks"]] + 1) * replicates
        tb$addFootnote(gettext("The axial points and their centre points form a block of their own, after the cube block(s). With a random run order, the runs are randomised within each block."))
        # orthogonal blocking: every block has the same share of the sum of squares of each factor as of the runs
        orthogonalAlpha <- .doeRsmComputeAlphaOrthogonal(designSpec[["k"]], designSpec[["designType"]],
                                                         designSpec[["cube"]] * designSpec[["cubeBlocks"]], designSpec[["axial"]])
        alphaDifference <- abs(designSpec[["alpha"]] - orthogonalAlpha)
        if (alphaDifference < 1e-6) {
          tb$addFootnote(gettext("The blocks are orthogonal: the block effects do not change the estimates of the coefficients of the second-order model."))
        } else if (alphaDifference < 0.01) {
          tb$addFootnote(gettextf("The blocks are nearly orthogonal: exact orthogonal blocking needs \u03B1 = %1$s (here \u03B1 = %2$s), so the block effects change the estimates of the quadratic coefficients only slightly.",
                                  round(orthogonalAlpha, 4), round(designSpec[["alpha"]], 4)))
        } else {
          tb$addFootnote(gettextf("The blocks are not orthogonal to the second-order model: with these centre points, orthogonal blocking needs \u03B1 = %1$s (here \u03B1 = %2$s), so the block effects are partly confounded with the quadratic effects.",
                                  round(orthogonalAlpha, 3), round(designSpec[["alpha"]], 3)))
        }
      }
      if (designSpec[["designType"]] == 1)
        tb$addFootnote(gettextf("The cube is a half fraction of resolution %1$s: the levels of the last continuous factor are the product of the levels of the other %2$s continuous factors.",
                                as.character(utils::as.roman(designSpec[["k"]])), designSpec[["k"]] - 1))
    } else {
      tb[["centerpoints"]] <- designSpec[["centerpoints"]]
      tb[["baseBlocks"]]  <- designSpec[["blocks"]]
      # every replicate has its own blocks, as in the Block column of the design table; unblocked designs have one block
      tb[["totalBlocks"]] <- if (designSpec[["blocks"]] > 1) designSpec[["blocks"]] * designSpec[["replicates"]] else 1
    }
  }


  if (length(designSpec) != 0L && !options[["displayDesign"]])
    tb$addFootnote(gettext("Click 'Display design' to show the design."))

  return(TRUE)

}

# A design the settings ask for that cannot be generated, or NULL
.doeRsmDesignError <- function(options) {
  k <- options[["numberOfContinuous"]]
  if (options[["designType"]] == "boxBehnkenDesign" && !k %in% 3:7) # the form allows 3 to 7, R syntax can ask for more
    return(gettextf("Box-Behnken designs are available for 3 to 7 continuous factors, not for %s.", k))
  if (options[["designType"]] == "centralCompositeDesign" && options[["separateAxialBlock"]] && options[["cubeBlocks"]] != "1") {
    designSpec <- .doeGetSelectedDesign(options)
    if (length(designSpec) != 0L && is.null(.doeRsmCubeBlockGenerators(k, designSpec[["designType"]], designSpec[["cubeBlocks"]]))) {
      maxBlocks <- .doeRsmMaxCubeBlocks(k, designSpec[["designType"]])
      return(gettextf(ngettext(maxBlocks,
                               "The cube of this design cannot be split into %1$s blocks without confounding main effects or 2-factor interactions with the blocks; at most %2$s cube block is possible here.",
                               "The cube of this design cannot be split into %1$s blocks without confounding main effects or 2-factor interactions with the blocks; at most %2$s cube blocks are possible here."),
                      designSpec[["cubeBlocks"]], maxBlocks))
    }
  }
  return(NULL)
}

.doeRsmContinuous2df <- function(tableView) {
  df <- as.data.frame(lapply(tableView, `[[`, "values"))
  if (ncol(df) == 0L) return(df)
  colnames(df) <- c("name", "low", "high")
  return(df)
}

.doeRsmCategorical2df <- function(tableView) {
  df <- do.call(cbind.data.frame, lapply(tableView, `[[`, "values"))
  if (ncol(df) == 0L) return(df)
  df <- df[, !apply(df, 2, function(col) all(col == ""))]
  df <- df[, !apply(df, 2, function(col) all(col == " "))]
  colnames(df) <- c("name", paste0("level", seq_len(ncol(df) - 1L)))
  return(df)
}

.doeRsmGenerateDesignTable <- function(jaspResults, options, design) {
  if (!is.null(jaspResults[["designTable"]]))
    return()

  tb <- createJaspTable(title = if (options[["designType"]] == "centralCompositeDesign") {
    gettext("Response Surface Design - Central Composite Design")
  } else {
    gettext("Response Surface Design - Box-Behnken design")
  })

  tb$addColumnInfo(name = "run.order", title = gettext("Run order"),      type = "integer")
  tb$addColumnInfo(name = "std.order", title = gettext("Standard order"), type = "integer")

  for (i in seq_len(options[["numberOfContinuous"]]))
    tb$addColumnInfo(name = paste0("x", i), title = options[["continuousVariables"]][[1L]][["values"]][i],     type = "number", overtitle = gettext("Continuous factors"))

  noCat <- options[["numberOfCategorical"]]
  for (i in seq_len(noCat))
    tb$addColumnInfo(name = paste0("x_cat", i), title = options[["categoricalVariables"]][[1L]][["values"]][i], type = "number", overtitle = gettext("Discrete factors"))

  # avoid any shenanigans with categorical factors having duplicate names
  if (noCat > 0L)
    colnames(design)[(ncol(design) - noCat + 1L):ncol(design)] <- paste0("x_cat", seq_len(noCat))

  tb$setData(design)

  tb$dependOn(options = c("numberOfContinuous", "continuousVariables", "numberOfCategorical", "categoricalVariables",
                          "selectedRow", "replicates", "selectedDesign2",
                          "alphaType", "customAlphaValue",
                          "centerPointType", "customCubeBlock", "customAxialBlock", "codedOutput",
                          "runOrder", "setSeed", "seed", "designType", "separateAxialBlock", "cubeBlocks", "displayDesign"))

  jaspResults[["designTable"]] <- tb

  return(design)

}

.doeRsmGenerateDesign <- function(options, jaspResults) {

  designSpec <- .doeGetSelectedDesign(options)

  # TODO: non-Full designs do not match the reference software

  design <- if (options[["designType"]] == "centralCompositeDesign") {
    .doeRsmGenerateCentralCompositeDesign(
      noContinuous         = options[["numberOfContinuous"]],
      centerPointsCube     = designSpec[["cube"]],
      centerPointsAxial    = designSpec[["axial"]],
      alpha                = designSpec[["alpha"]],
      replicates           = designSpec[["replicates"]],
      randomize            = FALSE,
      designType           = designSpec[["designType"]],
      separateAxialBlock   = options[["separateAxialBlock"]],
      cubeBlocks           = designSpec[["cubeBlocks"]]
    )
  } else {
    .doeRsmGenerateBoxBehnkenDesign(
      noContinuous         = options[["numberOfContinuous"]],
      centerPoints         = designSpec[["centerpoints"]],
      replicates           = designSpec[["replicates"]],
      randomize            = FALSE
    )
  }

  design[["std.order"]] <- seq_len(nrow(design))

  # expand over the discrete factors first, so that the run order is randomised over the whole design
  if (options[["numberOfCategorical"]] > 0L)
    design <- .doeRsmReplicateDesignForCategoricalVariables(design, .doeRsmCategorical2df(options[["categoricalVariables"]]))

  # fix run.order
  if (options[["setSeed"]]) {
    jaspBase::.setSeedJASP(options)
  } else {
    set.seed(123)
  }
  runOrder <- sample(seq_len(nrow(design)))
  # a block is a batch or time period: randomise within each block, the blocks run one after another
  # (rank by block, then by the random draw; also over the discrete factor levels, which share the blocks)
  if (!is.null(design[["Block"]]))
    runOrder <- order(order(design[["Block"]], runOrder))
  design[["run.order"]] <- runOrder

  design <- .doeResponseSurfaceSetDisplayOrder(options, design)

  if (!options[["codedOutput"]])
    design <- .doeRsmDecodeDesign(design, options)

  return(design)
}

.doeResponseSurfaceSetDisplayOrder <- function(options, design) {
  if (options[["runOrder"]] == "runOrderRandom") {
    design <- design[order(design[["run.order"]]), ]
  } else {
    design <- design[order(design[["std.order"]]), ]
  }
  return(design)
}

# The cube is the full 2^k factorial (designType 0) or its half fraction with I = x1 x2 ... xk (designType 1, resolution k), with
# centerPointsCube centre points in every cube block. Without a separate axial block, all runs are in one block (as in earlier
# versions). With it, the axial points and their centerPointsAxial centre points form a block of their own, and the cube can be
# split into cubeBlocks blocks that are confounded with interactions of at least three factors, so that every block is a
# first-order orthogonal design (Myers, Montgomery & Anderson-Cook, 2016, section 8.4.9).
.doeRsmGenerateCentralCompositeDesign <- function(noContinuous, centerPointsCube, centerPointsAxial = 0, alpha = "rotatable",
                                                  replicates = 1, randomize = FALSE, designType = 0, separateAxialBlock = FALSE,
                                                  cubeBlocks = 1) {

  args <- list(
    basis     = noContinuous - designType,
    n0        = c(centerPointsCube, centerPointsAxial),
    alpha     = alpha,
    bbreps    = replicates,
    randomize = randomize,
    oneblock  = !separateAxialBlock
  )
  if (designType == 1)
    args[["generators"]] <- stats::as.formula(paste0("x", noContinuous, " ~ ", paste0("x", seq_len(noContinuous - 1), collapse = "*")))
  if (separateAxialBlock && cubeBlocks > 1) {
    generators <- .doeRsmCubeBlockGenerators(noContinuous, designType, cubeBlocks)
    args[["blocks"]] <- stats::as.formula(paste0("Block ~ c(", paste(generators, collapse = ", "), ")"))
  }

  design <- do.call(rsm::ccd, args)

  if (separateAxialBlock) { # as in the Box-Behnken designs, the block is the last column
    design <- as.data.frame(design)
    blockIndex <- which(colnames(design) == "Block")
    design <- cbind(design[, -blockIndex], "Block" = factor(design[["Block"]]))
    rownames(design) <- NULL
  }

  return(design)
}

# The effects of the cube of a central composite design that are confounded with the cube blocks: generators (products of the
# base factors x1, ..., x(k - designType), e.g. "x1*x2*x3") such that no effect of the block contrasts, nor its alias through the
# half fraction, is a main effect or a 2-factor interaction. Interactions of the highest order are tried first. Returns NULL when
# the cube cannot be split into that many blocks in this way.
.doeRsmCubeBlockGenerators <- function(k, designType, nBlocks) {
  nGenerators <- log2(nBlocks)
  if (nGenerators == 0)
    return(character(0))
  nBase <- k - designType
  fullWord <- if (designType == 1) sum(2^(seq_len(k) - 1)) else 0
  popcount <- function(x) sum(as.integer(intToBits(x)))
  clear <- function(word) popcount(word) >= 3 && (designType == 0 || popcount(bitwXor(word, fullWord)) >= 3)
  candidates <- seq_len(2^nBase - 1)
  candidates <- candidates[vapply(candidates, clear, logical(1))]
  candidates <- candidates[order(-vapply(candidates, popcount, numeric(1)), candidates)]

  search <- function(chosen, span, from) {
    if (length(chosen) == nGenerators)
      return(chosen)
    for (i in seq_len(length(candidates) - from + 1L) + from - 1L) {
      newWords <- bitwXor(span, candidates[i])
      if (all(vapply(newWords, clear, logical(1)))) {
        found <- search(c(chosen, candidates[i]), c(span, newWords), i + 1L)
        if (!is.null(found))
          return(found)
      }
    }
    return(NULL)
  }
  generators <- search(integer(0), 0L, 1L)
  if (is.null(generators))
    return(NULL)
  return(vapply(generators, function(word) paste0("x", which(intToBits(word)[seq_len(nBase)] == 1), collapse = "*"), character(1)))
}

.doeRsmMaxCubeBlocks <- function(k, designType) {
  nBlocks <- 1
  while (!is.null(.doeRsmCubeBlockGenerators(k, designType, 2 * nBlocks)))
    nBlocks <- 2 * nBlocks
  return(nBlocks)
}

.doeRsmGenerateBoxBehnkenDesign <- function(noContinuous, centerPoints, replicates = 1, randomize = FALSE) {

  block <- if (noContinuous == 4 | noContinuous == 5) TRUE else FALSE

  design <- rsm::bbd(
    k         = noContinuous,
    n0        = centerPoints,
    block     = block,
    randomize = randomize#,
    # silences lintr check
    # coding    = rlang::missing_arg()
  )

  if (block) {
    blockIndex <- which(colnames(design) == "Block")
    design <- cbind(design[,-blockIndex], "Block" = design$Block)
  }

  if (replicates > 1) {
    # repeat the whole design (incl. centre points) once per replicate. Replicates are not blocks: unblocked designs get no
    # Block column, blocked designs get their own blocks in each replicate (as in the factorial design)
    baseBlock <- if (block) as.integer(as.character(design[["Block"]]))
    design <- do.call(rbind, lapply(seq_len(replicates), function(i) {
      replicate <- design
      if (block)
        replicate[["Block"]] <- baseBlock + (i - 1L) * max(baseBlock)
      replicate[["Replication"]] <- i
      replicate
    }))
    if (block)
      design[["Block"]] <- factor(design[["Block"]])
    rownames(design) <- NULL
  }

  return(design)
}

.doeRsmReplicateDesignForCategoricalVariables <- function(design, categoricalVariables) {

  if (length(categoricalVariables) <= 0L)
    return(design)

  categoricalVariablesList <- apply(categoricalVariables[-1L], 1L, \(x) {
    x <- trimws(x)  # disallow " " as level name
    x <- x[x != ""] # drop empty levels
    unique(x)       # keep only unique levels
  }, simplify = FALSE) # do NOT simplify because this will change the output if all variable have the same no. levels vs. when they do not
  names(categoricalVariablesList) <- categoricalVariables[[1L]]
  categoricalCombinations <- expand.grid(categoricalVariablesList)

  unrowname <- function(x) {
    rownames(x) <- NULL
    x
  }

  nr <- nrow(design)
  designCombined <- cbind(design, unrowname(categoricalCombinations[rep(1L, nr), , drop = FALSE]))

  for (i in 2L:nrow(categoricalCombinations)) {
    toAdd <- cbind(design, unrowname(categoricalCombinations[rep(i, nrow(design)), , drop = FALSE]))
    toAdd[["std.order"]] <- toAdd[["std.order"]] + nr * (i - 1L)

    designCombined <- rbind(designCombined, toAdd)
  }

  return(designCombined)
}

.doeGetSelectedDesign <- function(options) {

  # TODO: implement BBD!
  # NOTE: could be stored as int except for alpha. Probably not necessary though

  row <- options[["selectedRow"]] + 1L

  if (row <= 0L)
    return(list())

  k <- options[["numberOfContinuous"]]
  designSpec <- .doeRsmDefaultDesigns(k, row, options[["designType"]])
  if (is.null(designSpec)) # the selected row does not exist for this number of factors
    return(list())

  if (options[["designType"]] == "centralCompositeDesign") {
    if (options[["centerPointType"]] == "custom") {
      designSpec[["cube"]]  <- options[["customCubeBlock"]]
      designSpec[["axial"]] <- options[["customAxialBlock"]]
    }
    # without a separate axial block there is one block (the cube block setting is not used)
    designSpec[["cubeBlocks"]] <- if (options[["separateAxialBlock"]]) as.numeric(options[["cubeBlocks"]]) else 1
    designSpec[["runs"]] <- .doeRsmComputeRuns(designSpec[["k"]], designSpec[["designType"]], designSpec[["cube"]] * designSpec[["cubeBlocks"]], designSpec[["axial"]])

    # rsm provides a fourth option, spherical, which could be added (though SKF did not ask for it)
    # TODO: need to figure out when a design is rotatable!
    designSpec[["alpha"]] <- switch(options[["alphaType"]],
                                    # conventional default, but we need to compute alpha to obtain full precision
                                    "default"      = .doeRsmComputeAlpha(k                  = designSpec[["k"]],
                                                                         designtype         = designSpec[["designType"]],
                                                                         centerPointsInCube = designSpec[["cube"]] * designSpec[["cubeBlocks"]],
                                                                         centerPointsInStar = designSpec[["axial"]],
                                                                         alphaType          = if (designSpec[["rotatable"]] == 1L) "rotatable" else "orthogonal"),
                                    "faceCentered" = 1, # yes this is correct, see ?rsm::ccd + search for "faces"
                                    "custom"       = options[["customAlphaValue"]]
    )
  } else { # boxBehnkenDesign
    if (options[["centerPointType"]] == "custom") {
      designSpec[["runs"]] <- designSpec[["runs"]] + designSpec[["blocks"]] * (options[["customCubeBlock"]] - designSpec[["centerpoints"]])
      designSpec[["centerpoints"]]  <- options[["customCubeBlock"]]
    }
  }

  # This would be better, but it does not work because the QML tableview values do not update properly
  # designSpec <- unlist(lapply(options[["selectedDesign2"]], \(x) x[["values"]][idx]))
  # names(designSpec) <- c("runs", "blocks", "total", "cube", "axial", "alpha")
  #
  # if (options[["centerPointType"]] != "default") {
  #   designSpec[["cube"]]  <- options[["customCubeBlock"]]
  #   designSpec[["axial"]] <- options[["customAxialBlock"]]
  # } else {
  #   if (designSpec[["cube"]] == 0L && designSpec[["axial"]] == 0L)
  #     designSpec[["cube"]] <- designSpec[["total"]]
  # }

  designSpec <- c(designSpec, "replicates" = options[["replicates"]])

  return(designSpec)

}

.doeRsmSolveLowHigh <- function(low, high) {
  # solves c(-1, 1) * y - x == c(low, high)
  # matrix(c(-1, -1, -1, 1), 2, 2) %*% solveManually(low, high) == c(low, high)
  c((-low - high) / 2, (high - low) / 2)
}

.doeRsmDecodeDesign <- function(design, options) {

  continuousDf  <- .doeRsmContinuous2df(options[["continuousVariables"]])

  if (nrow(continuousDf) > 0L) {
    for (i in seq_len(nrow(continuousDf))) {
      coefs <- .doeRsmSolveLowHigh(continuousDf[i, "low"], continuousDf[i, "high"])
      design[[i + 2L]] <- design[[i + 2L]] * coefs[2L] - coefs[1L]
      # design[[i + 2L]] <- ifelse(design[[i + 2L]] <= 0, design[[i + 2L]] * abs(continuousDf[i, "low"]), design[[i + 2L]] * continuousDf[i, "high"])
    }
  }

  return(design)

}

# responseNames: the empty response columns added after the design columns, ready to be filled in
.doeRsmExportDesign <- function(options, design, factorNames = NULL, factorIndices = NULL, responseNames = "Response") {

  outpath <- options[["exportDesignFile"]]
  if (identical(outpath, "") || !options[["actualExporter"]])
    return()

  if (!dir.exists(dirname(outpath)))
    return()

  if (is.null(design))
    return()

  out_design <- as.data.frame(design)
  colnames(out_design)[1:2] <- c("RunOrder", "StandardOrder")
  responses <- as.data.frame(matrix("", nrow = nrow(out_design), ncol = length(responseNames), dimnames = list(NULL, responseNames)),
                             stringsAsFactors = FALSE)
  if (is.null(factorNames)) {
    out_design[responseNames] <- responses
  } else {
    out_design <- cbind(out_design, responses)
    otherIndices <- setdiff(seq_len(ncol(out_design)), factorIndices)
    priorityNames <- make.unique(c(jaspBase::decodeColNames(factorNames), names(out_design)[otherIndices]))
    names(out_design)[c(factorIndices, otherIndices)] <- priorityNames
  }

  utils::write.csv(x = out_design, file = options[["exportDesignFile"]], row.names = FALSE)

}

.doeRsmDesignTypeFromInt <- function(i) {
  c("Full", "Half", "Quarter", "Eighth")[i]
}

.doeRsmDefaultDesigns <- function(k, row, type = c("centralCompositeDesign", "boxBehnkenDesign")) {

  type <- match.arg(type)

  if (type == "centralCompositeDesign") { # Central-composite design
    # Note designType is coded as follows: 0 => Full, 1 => Half, see .doeRsmDesignTypeFromInt

    defaultDesigns <- data.frame("k" = c(2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10),
                                 "cube" = c(5, 3, 6, 4, 7, 4, 10, 8, 14, 8, 10, 8, 10, 8, 10, 8, 10, 8),
                                 "axial" = c(0, 3, 0, 2, 0, 2, 0, 4, 0, 6, 0, 10, 0, 8, 0, 6, 0, 4),
                                 "designType" = c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
                                 "rotatable" = c(1, 1, 1, 0, 1, 1, 1, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1)
    )
    # From 5 factors on, a third row has a half-fraction cube: the 2^(k - 1) design with I = x1 x2 ... xk (resolution k), F = 2^(k - 1)
    # cube points. Its centre points (F0 in the cube, a0 in the axial part, both at least 1) follow from this rule:
    # - 5 to 8 factors: alpha is rotatable, F^(1/4), and (F0, a0) is the pair with the smallest F0 + a0 (then the smallest
    #   difference) for which the orthogonal blocking alpha, sqrt(F (2k + a0) / (2 (F + F0))), is within 0.01 of F^(1/4), so the
    #   design is rotatable and (nearly) orthogonally blocked in a cube and an axial block;
    # - 9 and 10 factors: that pair would need at least 14 (9 factors) or 26 (10 factors) centre points in the axial block, so
    #   instead the centre points are those of the blocked full-cube row (row 2) of the same number of factors, and alpha is the
    #   orthogonal blocking value (rotatable = 0): neither rotatable nor face-centred, but orthogonally blocked.
    # tests/testthat/test-doeRsm-defaultDesigns.R derives these rows again from the rule.
    halfFractions <- data.frame("k" = 5:10,
                                "cube" = c(6, 5, 4, 2, 8, 8),
                                "axial" = c(1, 1, 3, 7, 6, 4),
                                "designType" = 1,
                                "rotatable" = c(1, 1, 1, 1, 0, 0)
    )
    defaultDesigns <- rbind(defaultDesigns, halfFractions)
    defaultDesigns <- defaultDesigns[order(defaultDesigns[["k"]]), ] # stable: the half fraction is the last row of each k
  } else {# boxBehnkenDesign

    defaultDesigns <- structure(
      c(3, 4, 5, 6, 7, 9, 10, 15, 33, 46, 54, 62, 130, 170, 1, 3, 2, 1, 1, 1, 1, 3, 3, 3, 6, 6, 10, 10),
      dim = c(7L, 4L), dimnames = list(NULL, c("k", "runs", "blocks", "centerpoints")))
  }

  if (row < 1)
    return(NULL)

  idx <- which(defaultDesigns[, "k"] == k)
  if (row > length(idx))
    return(NULL)

  return(defaultDesigns[idx[row], ])

}

.doeRsmDesignIsRotatable <- function(k, ncf, na, nca) {

  # nf <- 2^k

  condition1 <- nc %% 2 == 0
  if (!condition1)
    return(FALSE)

  # from is.integer
  isWholenumber <- function(x, tol = .Machine$double.eps^0.5)  abs(x - round(x)) < tol
  condition2 <- isWholenumber((2 * k + nca) - 16 * ncf)

  return(condition2)

}

.doeRsmComputeAlphaRotational <- function(k) { 2^(k / 4) }

.doeRsmComputeAlphaOrthogonal <- function(k, designtype, centerPointsInCube, centerPointsInStar) {
  # based on rsm::star with reps set to 1
  # the factorial core has 2^(k - designtype) points, the star always has 2 * k points
  factorialPoints <- 2^(k - designtype)
  cubeSize <- factorialPoints + centerPointsInCube
  # N <- 2 * k * reps + n0
  N <- 2 * k + centerPointsInStar
  ratio <- factorialPoints / cubeSize
  # sqrt(N * ratio / (2 * reps))
  sqrt(N * ratio / 2)
}

.doeRsmComputeAlpha <- function(k, designtype, centerPointsInCube, centerPointsInStar, alphaType = c("rotatable", "orthogonal")) {
  alphaType <- match.arg(alphaType)
  if (alphaType == "rotatable")
    .doeRsmComputeAlphaRotational(k - designtype)
  else
    .doeRsmComputeAlphaOrthogonal(k, designtype, centerPointsInCube, centerPointsInStar)
}

.doeRsmComputeRuns <- function(k, designtype, centerPointsInCube, centerPointsInStar) {
  cubeSize <- 2^(k - designtype) + centerPointsInCube
  starSize <- 2*(k - designtype) + centerPointsInStar
  # TODO: figure out why this is needed! and how it ends up in the design!
  designTypeCorrection <- 2 * designtype
  return(cubeSize + starSize + designTypeCorrection)
}

# helpers ----
doersmGetFactorNamesCoded <- function(options) {
  return(paste0("x", seq_len(options[["numberOfFactors"]])))
}

doersmGetFactorNamesUncoded <- function(options) {
  factorNames <- purrr::map_chr(options[["factors"]], `[[`, "factorName")
  badNamesIdx <- which(factorNames == "")
  factorNames[badNamesIdx] <- sprintf("x%d", badNamesIdx)
  return(factorNames)
}
