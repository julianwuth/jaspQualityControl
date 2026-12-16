context("[Quality Control] DoE Response surface methodology - blocked central composite designs")

rsmBlockingOptions <- function(k, row, separateAxialBlock = FALSE, cubeBlocks = "1", centerPointType = "default",
                               cube = 0, axial = 0, alphaType = "default", designType = "centralCompositeDesign",
                               runOrder = "runOrderStandard", replicates = 1) {
  opts <- analysisOptions("doeResponseSurfaceMethodology")
  opts$actualExporter <- FALSE
  opts$exportDesignFile <- ""
  opts$codedOutput <- TRUE
  opts$setSeed <- TRUE
  opts$seed <- 1
  opts$designType <- designType
  opts$displayDesign <- TRUE
  opts$numberOfContinuous <- k
  opts$numberOfCategorical <- 0
  opts$runOrder <- runOrder
  rows <- paste("Row", seq_len(k) - 1)
  opts$continuousVariables <- list(
    list(levels = rows, name = "data 1", values = LETTERS[seq_len(k)]),
    list(levels = rows, name = "data 2", values = rep(-1, k)),
    list(levels = rows, name = "data 3", values = rep(1, k))
  )
  opts$selectedRow <- row
  opts$separateAxialBlock <- separateAxialBlock
  opts$cubeBlocks <- cubeBlocks
  opts$centerPointType <- centerPointType
  opts$customCubeBlock <- cube
  opts$customAxialBlock <- axial
  opts$alphaType <- alphaType
  opts$customAlphaValue <- 0
  opts$replicates <- replicates
  return(opts)
}

rsmBlockingRun <- function(...) {
  return(runAnalysis("doeResponseSurfaceMethodology", "debug.csv", rsmBlockingOptions(...), view = FALSE, quiet = TRUE))
}

rsmDesign <- function(results) {
  design <- do.call(rbind, lapply(results[["results"]][["designTable"]][["data"]], as.data.frame))
  if (!is.null(design[["Block"]]))
    design[["Block"]] <- as.integer(as.character(design[["Block"]]))
  design[order(design[["std.order"]]), ]
}

rsmSummary <- function(results) results[["results"]][["doeRsmDesignSummaryTable"]][["data"]][[1]]

rsmSummaryFootnotes <- function(results) {
  vapply(results[["results"]][["doeRsmDesignSummaryTable"]][["footnotes"]], `[[`, character(1), "text")
}

orthogonalNote <- "The blocks are orthogonal: the block effects do not change the estimates of the coefficients of the second-order model."

# orthogonal blocking (Myers, Montgomery & Anderson-Cook, 2016, section 8.4.9): every block is a first-order orthogonal design,
# and each block has the same share of the sum of squares of every factor as of the runs
expectOrthogonalBlocks <- function(design, factors) {
  x <- as.matrix(design[factors])
  for (block in unique(design[["Block"]])) {
    inBlock <- x[design[["Block"]] == block, , drop = FALSE]
    expect_equal(unname(colSums(inBlock)), rep(0, length(factors)), tolerance = 1e-8)
    crossProducts <- crossprod(inBlock)
    expect_equal(crossProducts[upper.tri(crossProducts)], rep(0, sum(upper.tri(crossProducts))), tolerance = 1e-8)
    expect_equal(unname(colSums(inBlock^2)) / nrow(inBlock), unname(colSums(x^2)) / nrow(x), tolerance = 1e-6)
  }
}

test_that("Rotatable CCD with 2 factors, axial block and 1 centre point per block: 10 runs as rsm::ccd", {
  results <- rsmBlockingRun(2, 0, separateAxialBlock = TRUE, centerPointType = "custom", cube = 1, axial = 1)
  design <- rsmDesign(results)
  expect_equal(nrow(design), 10)
  expect_equal(as.vector(table(design[["Block"]])), c(5, 5))
  # block 1: 4 cube points + 1 centre point; block 2: 4 axial points at +-1.414214 + 1 centre point
  block2 <- design[design[["Block"]] == 2, c("x1", "x2")]
  expect_equal(sort(abs(block2[["x1"]] + block2[["x2"]])), c(0, rep(1.414214, 4)), tolerance = 1e-6)
  reference <- as.data.frame(rsm::ccd(basis = 2, n0 = 1, alpha = "rotatable", randomize = FALSE))
  expect_equal(unname(as.matrix(design[c("x1", "x2")])), unname(as.matrix(reference[c("x1", "x2")])), tolerance = 1e-6)
  expect_equal(design[["Block"]], as.integer(as.character(reference[["Block"]])))
  summary <- rsmSummary(results)
  expect_equal(summary[["baseRuns"]], 10)
  expect_equal(summary[["baseBlocks"]], 2)
  expect_equal(summary[["totalBlocks"]], 2)
  expect_equal(summary[["alpha"]], sqrt(2), tolerance = 1e-6)
  expect_true(orthogonalNote %in% rsmSummaryFootnotes(results))
  expectOrthogonalBlocks(design, c("x1", "x2"))
  jaspTools::expect_snapshot_table(results[["results"]][["designTable"]], "rotatable-two-factor-axial-block-design")
  jaspTools::expect_snapshot_table(results[["results"]][["doeRsmDesignSummaryTable"]], "rotatable-two-factor-axial-block-summary")
})

test_that("Face-centred CCD with 3 factors, axial block and 6 centre points per block: 26 runs as rsm::ccd", {
  results <- rsmBlockingRun(3, 0, separateAxialBlock = TRUE, centerPointType = "custom", cube = 6, axial = 6, alphaType = "faceCentered")
  design <- rsmDesign(results)
  expect_equal(nrow(design), 26)
  block1 <- design[design[["Block"]] == 1, c("x1", "x2", "x3")]
  block2 <- design[design[["Block"]] == 2, c("x1", "x2", "x3")]
  expect_equal(sum(rowSums(block1 != 0) == 3), 8) # cube
  expect_equal(sum(rowSums(block1 != 0) == 0), 6) # centre
  expect_equal(sum(rowSums(block2 != 0) == 1), 6) # axial at +-1
  expect_equal(sum(rowSums(block2 != 0) == 0), 6) # centre
  expect_true(all(abs(as.matrix(block2)) <= 1))
  reference <- as.data.frame(rsm::ccd(basis = 3, n0 = 6, alpha = "faces", randomize = FALSE))
  expect_equal(unname(as.matrix(design[c("x1", "x2", "x3")])), unname(as.matrix(reference[c("x1", "x2", "x3")])))
  expect_equal(design[["Block"]], as.integer(as.character(reference[["Block"]])))
  expect_equal(rsmSummary(results)[["baseRuns"]], 26)
  # a face-centred design is not orthogonally blocked with equal centre points; the summary gives the alpha that would be
  expect_true(any(grepl("orthogonal blocking needs", rsmSummaryFootnotes(results), fixed = TRUE)))
})

test_that("Without a separate axial block the design has one block, as before", {
  results <- rsmBlockingRun(2, 0, centerPointType = "custom", cube = 1, axial = 1)
  design <- rsmDesign(results)
  expect_null(design[["Block"]])
  expect_equal(nrow(design), 10)
  expect_null(rsmSummary(results)[["baseBlocks"]])
  # the cube blocks setting is not used then
  results <- rsmBlockingRun(3, 1, cubeBlocks = "2")
  expect_equal(nrow(rsmDesign(results)), 20)
  expect_null(rsmDesign(results)[["Block"]])
})

test_that("The cube can be split into blocks confounded with a 3-factor interaction; the blocks stay orthogonal", {
  # 3 factors, 4 centre points per cube block and 2 in the axial block, orthogonal alpha
  results <- rsmBlockingRun(3, 1, separateAxialBlock = TRUE, cubeBlocks = "2")
  design <- rsmDesign(results)
  expect_equal(as.vector(table(design[["Block"]])), c(8, 8, 8))
  summary <- rsmSummary(results)
  expect_equal(summary[["baseBlocks"]], 3)
  expect_equal(summary[["baseRuns"]], 24)
  expect_equal(summary[["alpha"]], sqrt(8 * (6 + 2) / (2 * (8 + 2 * 4))), tolerance = 1e-6)
  cube <- design[design[["Block"]] %in% 1:2 & rowSums(design[c("x1", "x2", "x3")] != 0) == 3, ]
  abc <- cube[["x1"]] * cube[["x2"]] * cube[["x3"]]
  expect_true(all(tapply(abc, cube[["Block"]], function(values) length(unique(values)) == 1)))
  expectOrthogonalBlocks(design, c("x1", "x2", "x3"))
  expect_true(orthogonalNote %in% rsmSummaryFootnotes(results))
  # the same design as rsm::ccd with that block generator
  reference <- as.data.frame(rsm::ccd(basis = 3, n0 = c(4, 2), blocks = Block ~ x1 * x2 * x3, alpha = "orthogonal", randomize = FALSE))
  expect_equal(unname(as.matrix(design[c("x1", "x2", "x3")])), unname(as.matrix(reference[c("x1", "x2", "x3")])), tolerance = 1e-6)
})

test_that("With a random run order the runs are randomised within each block and the blocks follow each other", {
  results <- rsmBlockingRun(5, 1, separateAxialBlock = TRUE, cubeBlocks = "4", runOrder = "runOrderRandom")
  design <- do.call(rbind, lapply(results[["results"]][["designTable"]][["data"]], as.data.frame))
  blocks <- as.integer(as.character(design[["Block"]]))[order(design[["run.order"]])]
  expect_false(is.unsorted(blocks))
  expect_equal(sort(unique(blocks)), 1:5)
  expect_true(is.unsorted(design[["std.order"]][blocks == 1]))
  expectOrthogonalBlocks(rsmDesign(results), paste0("x", 1:5))
})

test_that("More cube blocks than the factors allow give an error", {
  results <- rsmBlockingRun(4, 1, separateAxialBlock = TRUE, cubeBlocks = "4")
  expect_match(results[["results"]][["doeRsmDesignSummaryTable"]][["error"]][["errorMessage"]], "at most 2 cube block", fixed = TRUE)
  expect_null(results[["results"]][["designTable"]])
  maxBlocks <- jaspQualityControl:::.doeRsmMaxCubeBlocks
  expect_equal(c(maxBlocks(2, 0), maxBlocks(3, 0), maxBlocks(4, 0), maxBlocks(5, 0), maxBlocks(6, 0)), c(1, 2, 2, 4, 8))
  expect_equal(c(maxBlocks(5, 1), maxBlocks(6, 1), maxBlocks(7, 1)), c(1, 2, 8))
})

test_that("Cube block generators keep main effects and 2-factor interactions clear of the blocks", {
  for (case in list(c(5, 0, 4), c(6, 0, 8), c(7, 1, 8), c(6, 1, 2))) {
    k <- case[1]; half <- case[2]; nBlocks <- case[3]
    args <- list(basis = k - half, n0 = c(0, 0), alpha = 1, randomize = FALSE, oneblock = FALSE)
    if (half == 1)
      args$generators <- stats::as.formula(paste0("x", k, " ~ ", paste0("x", seq_len(k - 1), collapse = "*")))
    args$blocks <- stats::as.formula(paste0("Block ~ c(", paste(jaspQualityControl:::.doeRsmCubeBlockGenerators(k, half, nBlocks), collapse = ", "), ")"))
    design <- as.data.frame(do.call(rsm::ccd, args))
    cube <- design[rowSums(design[paste0("x", seq_len(k))] != 0) == k, ]
    expect_equal(length(unique(cube[["Block"]])), nBlocks)
    x <- as.matrix(cube[paste0("x", seq_len(k))])
    effects <- cbind(x, do.call(cbind, combn(k, 2, function(pair) x[, pair[1]] * x[, pair[2]], simplify = FALSE)))
    blockMeans <- rowsum(effects, as.character(cube[["Block"]])) / (nrow(cube) / nBlocks)
    expect_equal(unname(blockMeans), matrix(0, nBlocks, ncol(effects)), label = paste(case, collapse = "-"))
  }
})

test_that("Half-fraction cubes from 5 factors on: the last factor is the product of the others", {
  results <- rsmBlockingRun(5, 2)
  design <- rsmDesign(results)
  expect_equal(nrow(design), 33) # 16 cube + 6 centre + 10 axial + 1 centre
  x <- as.matrix(design[paste0("x", 1:5)])
  cube <- x[rowSums(x != 0) == 5, ]
  expect_equal(nrow(cube), 16)
  expect_equal(cube[, 5], apply(cube[, 1:4], 1, prod))
  expect_equal(rsmSummary(results)[["alpha"]], 2) # rotatable: 16^(1/4)
  expect_true(any(grepl("half fraction of resolution V", rsmSummaryFootnotes(results), fixed = TRUE)))
  # the centre points of the half fractions for 5 to 8 factors make the rotatable design orthogonally blocked: exactly for
  # 5 and 7 factors, nearly for 6 and 8 factors
  for (k in 5:8) {
    results <- rsmBlockingRun(k, 2, separateAxialBlock = TRUE)
    footnotes <- rsmSummaryFootnotes(results)
    expect_equal(rsmSummary(results)[["alpha"]], 2^((k - 1) / 4), tolerance = 1e-8)
    if (k %in% c(5, 7)) {
      expect_true(orthogonalNote %in% footnotes, label = paste(k, "factors"))
      expectOrthogonalBlocks(rsmDesign(results), paste0("x", seq_len(k)))
    } else {
      expect_false(orthogonalNote %in% footnotes, label = paste(k, "factors"))
      expect_true(any(startsWith(footnotes, "The blocks are nearly orthogonal: exact orthogonal blocking needs")), label = paste(k, "factors"))
    }
  }
})

test_that("Nearly orthogonal blocks are not reported as orthogonal", {
  results <- rsmBlockingRun(6, 2, separateAxialBlock = TRUE) # 6 factors, half fraction, 5 + 1 centre points, alpha 32^(1/4)
  needed <- sqrt(32 * (12 + 1) / (2 * (32 + 5)))
  expect_true(sprintf("The blocks are nearly orthogonal: exact orthogonal blocking needs \u03B1 = %s (here \u03B1 = %s), so the block effects change the estimates of the quadratic coefficients only slightly.",
                      round(needed, 4), round(32^(1 / 4), 4)) %in% rsmSummaryFootnotes(results))
  # the sum of squares of a factor in the axial block is not exactly its share of the runs
  design <- rsmDesign(results)
  axial <- design[["Block"]] == 2
  share <- sum(design[["x1"]][axial]^2) / sum(design[["x1"]]^2)
  expect_gt(abs(share - mean(axial)), 1e-4)
  expect_lt(abs(share - mean(axial)), 0.01)
})

test_that("A row index left over from a larger design table selects no design", {
  # the half-fraction row (index 2) exists from 5 factors on
  for (k in c(2, 4)) {
    for (separate in c(FALSE, TRUE)) {
      results <- rsmBlockingRun(k, 2, separateAxialBlock = separate)
      label <- paste(k, "factors, separate axial block:", separate)
      expect_equal(results[["status"]], "complete", label = label)
      expect_true("Please select a row in the design table." %in% rsmSummaryFootnotes(results), label = label)
      expect_null(results[["results"]][["designTable"]], label = label)
    }
  }
})

test_that("Replicates of a blocked CCD have their own blocks", {
  results <- rsmBlockingRun(2, 1, separateAxialBlock = TRUE, replicates = 2)
  design <- rsmDesign(results)
  expect_equal(nrow(design), 28)
  expect_equal(sort(unique(design[["Block"]])), 1:4)
  expect_equal(rsmSummary(results)[["totalBlocks"]], 4)
  expect_equal(rsmSummary(results)[["totalRuns"]], 28)
})

test_that("Box-Behnken design with 3 factors and 1 centre point: 13 runs as rsm::bbd", {
  results <- rsmBlockingRun(3, 0, designType = "boxBehnkenDesign", centerPointType = "custom", cube = 1)
  design <- rsmDesign(results)
  expect_equal(nrow(design), 13)
  reference <- as.data.frame(rsm::bbd(3, n0 = 1, randomize = FALSE))
  expect_equal(unname(as.matrix(design[c("x1", "x2", "x3")])), unname(as.matrix(reference[c("x1", "x2", "x3")])))
  expect_equal(rsmSummary(results)[["baseRuns"]], 13)
})

test_that("Box-Behnken designs with more than 7 factors give a clear error", {
  # the form allows 3 to 7 factors; R syntax can ask for more
  options <- list(designType = "boxBehnkenDesign", numberOfContinuous = 8)
  expect_equal(jaspQualityControl:::.doeRsmDesignError(options), "Box-Behnken designs are available for 3 to 7 continuous factors, not for 8.")
  options$numberOfContinuous <- 7
  expect_null(jaspQualityControl:::.doeRsmDesignError(options))
})
