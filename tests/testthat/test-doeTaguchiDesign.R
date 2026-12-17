context("[Quality Control] DoE Taguchi Design")

# Helpers ####

.taguchiArrayLevels <- list(L4 = rep(2, 3), L8 = rep(2, 7), L9 = rep(3, 4), L12 = rep(2, 11), L16 = rep(2, 15),
                            L18 = c(2, rep(3, 7)), L25 = rep(5, 6), L27 = rep(3, 13))

# The factor table as sent by the form: the columns name, column, level 1, ..., level m (m = most levels in the array)
.taguchiFactorTable <- function(arrayName, columns, labels = NULL, names = LETTERS[seq_along(columns)]) {
  maxLevels <- max(.taguchiArrayLevels[[arrayName]])
  nFactors  <- length(columns)
  rowNames  <- as.list(paste("Row", seq_len(nFactors) - 1))
  levelCell <- function(i, j) {
    if (j > .taguchiArrayLevels[[arrayName]][columns[i]]) return("")
    if (is.null(labels)) as.character(j) else labels[[i]][j]
  }
  table <- list(list(levels = rowNames, name = "data 1", values = as.list(names)),
                list(levels = rowNames, name = "data 2", values = as.list(as.character(columns))))
  for (j in seq_len(maxLevels))
    table[[2 + j]] <- list(levels = rowNames, name = paste("data", 2 + j), values = lapply(seq_len(nFactors), levelCell, j = j))
  table
}

.taguchiDesignOptions <- function(arrayName = "L8", columns = 1:3, labels = NULL, names = LETTERS[seq_along(columns)]) {
  options <- analysisOptions("doeTaguchiDesign")
  options$taguchiArray            <- arrayName
  options$numberOfFactors         <- length(columns)
  options$factors                 <- .taguchiFactorTable(arrayName, columns, labels, names)
  options$outerArrayType          <- "replicates"
  options$numberOfNoiseReplicates <- 2L
  options$numberOfNoiseFactors    <- 2L
  options$numberOfNoiseLevels     <- 2L
  options$noiseArrayDesign        <- "orthogonalArray"
  options$noiseFactors            <- list(list(levels = list("Row 0", "Row 1"), name = "data 1", values = list("N1", "N2")),
                                          list(levels = list("Row 0", "Row 1"), name = "data 2", values = list("1", "1")),
                                          list(levels = list("Row 0", "Row 1"), name = "data 3", values = list("2", "2")))
  options$displayDesign           <- TRUE
  options$codedOutput             <- TRUE
  options$runOrder                <- "runOrderStandard"
  options$exportDesignFile        <- ""
  options$actualExporter          <- FALSE
  options$setSeed                 <- TRUE
  options$seed                    <- 123L
  options$randomSeed              <- 1L
  options
}

.taguchiNoiseTable <- function(nNoise, nLevels) {
  rowNames <- as.list(paste("Row", seq_len(nNoise) - 1))
  table <- list(list(levels = rowNames, name = "data 1", values = as.list(paste0("N", seq_len(nNoise)))))
  for (j in seq_len(nLevels))
    table[[1 + j]] <- list(levels = rowNames, name = paste("data", 1 + j), values = as.list(rep(c("low", "mid", "high")[c(1, if (nLevels == 3) 2, 3)][j], nNoise)))
  table
}

# Coded factor columns of the design table as an integer matrix (rows in the displayed order)
.taguchiDesignMatrix <- function(results, nFactors) {
  rows <- results[["results"]][["designTable"]][["data"]]
  vapply(seq_len(nFactors), function(i) vapply(rows, function(row) as.integer(row[[paste0("factor", i)]]), integer(1)),
         integer(length(rows)))
}

# Every pair of columns contains every combination of levels equally often
.taguchiPairwiseBalanced <- function(m) {
  for (i in seq_len(ncol(m) - 1)) {
    for (j in (i + 1):ncol(m)) {
      counts <- table(factor(m[, i]), factor(m[, j]))
      if (any(counts == 0) || length(unique(c(counts))) != 1)
        return(FALSE)
    }
  }
  TRUE
}

# Arrays: size and balance ####

test_that("All orthogonal arrays have the right size and every pair of columns is balanced", {
  runs <- c(L4 = 4, L8 = 8, L9 = 9, L12 = 12, L16 = 16, L18 = 18, L25 = 25, L27 = 27)
  for (arrayName in names(runs)) {
    nColumns <- length(.taguchiArrayLevels[[arrayName]])
    results  <- runAnalysis("doeTaguchiDesign", NULL, .taguchiDesignOptions(arrayName, seq_len(nColumns)), view = FALSE)
    expect_identical(results[["status"]], "complete", info = arrayName)
    m <- .taguchiDesignMatrix(results, nColumns)
    expect_identical(dim(m), as.integer(c(runs[[arrayName]], nColumns)), info = arrayName)
    expect_identical(unname(apply(m, 2, max)), as.integer(.taguchiArrayLevels[[arrayName]]), info = arrayName)
    expect_true(.taguchiPairwiseBalanced(m), info = arrayName)
    # all runs of the array are different (the full set of columns is a fraction without repeated runs)
    expect_false(anyDuplicated(apply(m, 1, paste, collapse = "")) > 0, info = arrayName)
  }
})

test_that("Two-level arrays L4, L8 and L16 use the standard column numbering", {
  for (arrayName in c("L4", "L8", "L16")) {
    nColumns <- length(.taguchiArrayLevels[[arrayName]])
    results  <- runAnalysis("doeTaguchiDesign", NULL, .taguchiDesignOptions(arrayName, seq_len(nColumns)), view = FALSE)
    m <- .taguchiDesignMatrix(results, nColumns)
    s <- 3 - 2 * m # level 1 -> +1, level 2 -> -1
    # the first run has all factors at level 1, and the interaction of columns i and j is column bitwXor(i, j)
    expect_true(all(m[1, ] == 1), info = arrayName)
    for (i in seq_len(nColumns - 1)) {
      for (j in (i + 1):nColumns)
        expect_equal(s[, i] * s[, j], s[, bitwXor(i, j)], info = paste(arrayName, i, j))
    }
    # the basic columns 1, 2, 4, (8) halve the runs in standard order
    nRuns <- nrow(m)
    for (k in seq_len(log2(nRuns)))
      expect_equal(m[, 2^(k - 1)], rep(rep(1:2, each = nRuns / 2^k), times = 2^(k - 1)), info = paste(arrayName, k))
  }
})

test_that("L18 has one two-level column and fully crossed first two columns", {
  results <- runAnalysis("doeTaguchiDesign", NULL, .taguchiDesignOptions("L18", 1:8), view = FALSE)
  m <- .taguchiDesignMatrix(results, 8)
  expect_identical(as.vector(table(m[, 1])), c(9L, 9L))
  expect_true(all(table(m[, 1], m[, 2]) == 3))
  for (i in 2:8)
    expect_identical(as.vector(table(m[, i])), c(6L, 6L, 6L))
  summary <- results[["results"]][["designSummaryTable"]][["data"]][[1]]
  expect_identical(summary[["levels"]], "2 (A), 3 (other factors)")
})

test_that("L18: the interaction of columns 1 and 2 is orthogonal to the other columns", {
  results <- runAnalysis("doeTaguchiDesign", NULL, .taguchiDesignOptions("L18", 1:8), view = FALSE)
  m <- as.data.frame(lapply(as.data.frame(.taguchiDesignMatrix(results, 8)), factor))
  names(m) <- paste0("c", 1:8)
  # interaction contrasts of columns 1 and 2, adjusted for their main effects
  mainEffects12 <- model.matrix(~ c1 + c2, data = m)
  interaction12 <- model.matrix(~ c1 * c2, data = m)[, -seq_len(ncol(mainEffects12)), drop = FALSE]
  interaction12 <- qr.resid(qr(mainEffects12), interaction12)
  # centred contrasts of the main effects of columns 3 to 8
  others <- scale(model.matrix(~ ., data = m[paste0("c", 3:8)])[, -1], scale = FALSE)
  expect_equal(max(abs(crossprod(interaction12, others))), 0, tolerance = 1e-10)
  # main effects of all columns plus the 1 x 2 interaction are estimable together (rank 1 + 1 + 7 * 2 + 2)
  expect_identical(qr(model.matrix(~ . + c1:c2, data = m))$rank, 18L)
})

test_that("Design equals a direct DoE.base::oa.design() call with the same columns", {
  # L8 columns 1, 2, 4 in the standard numbering are the DoE.base L8.2.7 columns 1, 2, 3; L9 keeps the DoE.base order;
  # L18 columns 1, 2, 3, 4 are the DoE.base columns 1, 8, 2, 3
  arrays <- list(L8 = list(id = "L8.2.7", columns = c(1, 2, 4), doeBaseColumns = 1:3),
                 L9 = list(id = "L9.3.4", columns = c(1, 3, 4), doeBaseColumns = c(1, 3, 4)),
                 L18 = list(id = "L18.2.1.3.7", columns = c(2, 3, 4), doeBaseColumns = c(8, 2, 3)))
  for (arrayName in names(arrays)) {
    array   <- arrays[[arrayName]]
    results <- runAnalysis("doeTaguchiDesign", NULL, .taguchiDesignOptions(arrayName, array$columns), view = FALSE)
    direct  <- do.call(DoE.base::oa.design, list(ID = as.name(array$id), columns = array$doeBaseColumns, randomize = FALSE),
                       envir = asNamespace("DoE.base"))
    expected <- sapply(as.data.frame(direct), function(x) as.integer(as.character(x)))
    expect_equal(unname(.taguchiDesignMatrix(results, 3)), unname(expected), info = arrayName)
  }
})

test_that("Run order is a random permutation of the runs drawn with the seed", {
  options <- .taguchiDesignOptions("L9", 1:4)
  options$runOrder <- "runOrderRandom"
  options$seed     <- 42L
  results <- runAnalysis("doeTaguchiDesign", NULL, options, view = FALSE)
  rows <- results[["results"]][["designTable"]][["data"]]
  standardOrder <- vapply(rows, function(row) as.integer(row[["sro"]]), integer(1))
  set.seed(42)
  expect_equal(order(sample(9)), standardOrder)
  expect_equal(vapply(rows, function(row) as.integer(row[["ro"]]), integer(1)), 1:9)
  footnotes <- vapply(results[["results"]][["designTable"]][["footnotes"]], `[[`, character(1), "text")
  expect_true("Run order randomized with seed 42." %in% footnotes)
})

# Summary and design tables ####

options <- .taguchiDesignOptions("L8", c(1, 2, 4), labels = list(c("150", "170"), c("low", "high"), c("A1", "A2")),
                                 names = c("Temperature", "Pressure", "Material"))
options$codedOutput <- FALSE
results <- runAnalysis("doeTaguchiDesign", NULL, options, view = FALSE)

test_that("L8 design summary table matches", {
  table <- results[["results"]][["designSummaryTable"]]
  jaspTools::expect_snapshot_table(table, "taguchi-l8-design-summary")
  expect_equal(table[["data"]][[1]][["runs"]], 8)
  expect_equal(table[["data"]][[1]][["total"]], 16)
})

test_that("L8 design table matches and shows the level labels", {
  table <- results[["results"]][["designTable"]]
  jaspTools::expect_snapshot_table(table, "taguchi-l8-design")
  temperature <- vapply(table[["data"]], function(row) row[["factor1"]], character(1))
  expect_identical(temperature, rep(c("150", "170"), each = 4))
  expect_true(all(vapply(table[["data"]], function(row) row[["Y1"]] == "" && row[["Y2"]] == "", logical(1))))
})

test_that("Confounded two-factor interactions are reported for the standard two-level arrays", {
  footnotes <- function(results) vapply(results[["results"]][["designSummaryTable"]][["footnotes"]], `[[`, character(1), "text")
  # columns 1, 2 and 4 of L8 are a full factorial: no confounding
  expect_false(any(grepl("confounded", footnotes(results))))
  confounded <- runAnalysis("doeTaguchiDesign", NULL, .taguchiDesignOptions("L8", 1:3), view = FALSE)
  expect_true(any(grepl("A × B = C, A × C = B, B × C = A", footnotes(confounded), fixed = TRUE)))
})

# Outer array ####

test_that("Crossed outer array of noise factors gives one response column per noise condition", {
  for (type in c("orthogonalArray", "fullFactorial")) {
    options <- .taguchiDesignOptions("L9", 1:4)
    options$outerArrayType       <- "noiseArray"
    options$numberOfNoiseFactors <- 3L
    options$numberOfNoiseLevels  <- 2L
    options$noiseArrayDesign     <- type
    options$noiseFactors         <- .taguchiNoiseTable(3, 2)
    results <- runAnalysis("doeTaguchiDesign", NULL, options, view = FALSE)
    nConditions <- if (type == "orthogonalArray") 4 else 8
    outer <- results[["results"]][["outerArrayTable"]][["data"]]
    expect_length(outer, nConditions)
    expect_identical(vapply(outer, `[[`, character(1), "response"), paste0("Y", seq_len(nConditions)))
    noise <- sapply(1:3, function(i) vapply(outer, `[[`, character(1), paste0("noise", i)))
    expect_true(.taguchiPairwiseBalanced(noise), info = type)
    expect_false(anyDuplicated(apply(noise, 1, paste, collapse = "")) > 0, info = type)
    designRow <- results[["results"]][["designTable"]][["data"]][[1]]
    expect_true(all(paste0("Y", seq_len(nConditions)) %in% names(designRow)), info = type)
    summary <- results[["results"]][["designSummaryTable"]][["data"]][[1]]
    expect_equal(summary[["total"]], 9 * nConditions, info = type)
  }
})

test_that("Outer array table matches", {
  options <- .taguchiDesignOptions("L4", 1:3)
  options$outerArrayType       <- "noiseArray"
  options$numberOfNoiseFactors <- 2L
  options$numberOfNoiseLevels  <- 3L
  options$noiseFactors         <- .taguchiNoiseTable(2, 3)
  options$codedOutput          <- FALSE
  results <- runAnalysis("doeTaguchiDesign", NULL, options, view = FALSE)
  jaspTools::expect_snapshot_table(results[["results"]][["outerArrayTable"]], "taguchi-outer-array-two-three-level-noise-factors")
})

# Export ####

test_that("Exported worksheet has the factor names and empty response columns Y1..Yn", {
  options <- .taguchiDesignOptions("L9", 1:3, labels = rep(list(c("a", "b", "c")), 3), names = c("Speed", "Feed", "Depth"))
  options$numberOfNoiseReplicates <- 3L
  options$codedOutput             <- FALSE
  options$exportDesignFile        <- tempfile(fileext = ".csv")
  options$actualExporter          <- TRUE
  on.exit(unlink(options$exportDesignFile))
  results  <- runAnalysis("doeTaguchiDesign", NULL, options, view = FALSE)
  exported <- read.csv(options$exportDesignFile, check.names = FALSE, colClasses = "character")
  expect_identical(names(exported), c("RunOrder", "StandardOrder", "Speed", "Feed", "Depth", "Y1", "Y2", "Y3"))
  expect_equal(nrow(exported), 9)
  expect_true(all(exported[c("Y1", "Y2", "Y3")] == ""))
  expect_true(all(unlist(exported[c("Speed", "Feed", "Depth")]) %in% c("a", "b", "c")))
})

test_that("An export that cannot be written does not stop the analysis", {
  options <- .taguchiDesignOptions("L8", 1:3)
  # a directory cannot be written as a file: the analysis completes and the summary says that nothing was written
  options$exportDesignFile <- tempdir()
  options$actualExporter   <- TRUE
  results <- runAnalysis("doeTaguchiDesign", NULL, options, view = FALSE)
  expect_identical(results[["status"]], "complete")
  footnotes <- vapply(results[["results"]][["designSummaryTable"]][["footnotes"]], `[[`, character(1), "text")
  expect_true(any(grepl("could not be written", footnotes)))
  expect_false(any(grepl("is exported as", footnotes)))
})

# Input errors ####

test_that("Invalid factor input gives a clear error", {
  tooMany <- .taguchiDesignOptions("L8", 1:3)
  tooMany$taguchiArray <- "L4"
  tooMany$numberOfFactors <- 4L
  tooMany$factors <- .taguchiFactorTable("L8", 1:4)
  # the form limits the number of factors to the columns of the array; the R check guards against stale values
  expect_match(jaspQualityControl:::.doeTaguchiDesignSpec(tooMany), "at most 3 factors")

  sameColumn <- .taguchiDesignOptions("L8", c(1, 1, 2))
  results <- runAnalysis("doeTaguchiDesign", NULL, sameColumn, view = FALSE)
  expect_match(results[["results"]][["designSummaryTable"]][["error"]][["errorMessage"]], "column 1 is used more than once")

  # a column number with a leading zero is accepted; a non-integer column is not
  leadingZero <- .taguchiDesignOptions("L8", c(1, 2, 4))
  leadingZero$factors[[2]]$values[[3]] <- "04"
  results <- runAnalysis("doeTaguchiDesign", NULL, leadingZero, view = FALSE)
  expect_identical(results[["status"]], "complete")
  expect_true(any(grepl("C = 4", vapply(results[["results"]][["designSummaryTable"]][["footnotes"]], `[[`, character(1), "text"))))
  leadingZero$factors[[2]]$values[[3]] <- "2.5"
  results <- runAnalysis("doeTaguchiDesign", NULL, leadingZero, view = FALSE)
  expect_match(results[["results"]][["designSummaryTable"]][["error"]][["errorMessage"]], "must be a whole number")

  # the third level of the two-level column of L18 is not used; a three-level column needs a third label
  l18 <- .taguchiDesignOptions("L18", 1:3)
  results <- runAnalysis("doeTaguchiDesign", NULL, l18, view = FALSE)
  expect_identical(results[["status"]], "complete")
  l18$factors[[5]]$values[[2]] <- ""
  results <- runAnalysis("doeTaguchiDesign", NULL, l18, view = FALSE)
  expect_match(results[["results"]][["designSummaryTable"]][["error"]][["errorMessage"]], "3 levels of factor 'B'")
})

test_that("All options of the form are listed by analysisOptions()", {
  options <- analysisOptions("doeTaguchiDesign")
  expected <- c("taguchiArray", "numberOfFactors", "factors", "outerArrayType", "numberOfNoiseReplicates", "numberOfNoiseFactors",
                "numberOfNoiseLevels", "noiseArrayDesign", "noiseFactors", "displayDesign", "codedOutput", "runOrder",
                "exportDesignFile", "actualExporter", "setSeed", "seed", "randomSeed")
  expect_true(all(expected %in% names(options)))
  expect_identical(options$taguchiArray, "L8")
  expect_identical(options$outerArrayType, "replicates")
})
