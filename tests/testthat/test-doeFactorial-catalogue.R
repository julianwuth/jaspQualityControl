context("[Quality Control] DoE Factorial Design - design catalogue")

# The design table of the form (inst/qml/doeFactorial.qml) and the designs generated in R (R/doeFactorial.R) come from two
# copies of the catalogue of two-level designs; these tests keep them equal and equal to the FrF2 catalogue.

qmlTwoLevelCatalogue <- function() {
  qml <- readLines(testthat::test_path("..", "..", "inst", "qml", "doeFactorial.qml"), warn = FALSE)
  first <- grep("property var twoLevelCatalogue", qml, fixed = TRUE)
  last <- first + which(grepl("^\\s*\\}\\)\\s*$", qml[-seq_len(first)]))[1]
  rows <- regmatches(qml[first:last], regexec("^\\s*([0-9]+):\\s*\\[(.*)\\],?\\s*$", qml[first:last]))
  rows <- rows[lengths(rows) == 3]
  do.call(rbind, lapply(rows, function(row) {
    designs <- regmatches(row[3], gregexpr("\\[([0-9]+), \"([A-Za-z-]+)\"\\]", row[3]))[[1]]
    data.frame(
      factors    = as.numeric(row[2]),
      runs       = as.numeric(sub("^\\[([0-9]+),.*$", "\\1", designs)),
      resolution = sub("^.*\"([A-Za-z-]+)\"\\]$", "\\1", designs)
    )
  }))
}

catalogueOptions <- function(nFactors) {
  list(numberOfCategorical = nFactors, factorialType = "factorialTypeDefault", replications = 1, repetitions = 0,
       centerpoints = 0, blocks = "1", categoricalNoLevels = 2)
}

designTableRows <- function(nFactors) {
  options <- catalogueOptions(nFactors)
  nRows <- jaspQualityControl:::.getMaximumRow(options)
  do.call(rbind, lapply(seq_len(nRows), function(row) {
    design <- jaspQualityControl:::.doeFactorialDefaultDesigns(NULL, options, row)
    data.frame(name = design[["name"]], runs = design[["runs"]], resolution = design[["resolution"]])
  }))
}

test_that("The design table of the form lists the same designs as R", {
  catalogue <- jaspQualityControl:::.doeFactorialTwoLevelCatalogue()
  expect_equal(qmlTwoLevelCatalogue(), catalogue)
  expect_equal(sort(unique(catalogue[["factors"]])), 2:20)
})

test_that("The catalogue holds the designs FrF2 creates by default, with their resolution", {
  catalogue <- jaspQualityControl:::.doeFactorialTwoLevelCatalogue()
  catlg <- FrF2::catlg
  catlgFactors <- vapply(catlg, function(entry) entry[["nfac"]], numeric(1))
  catlgRuns <- vapply(catlg, function(entry) entry[["nruns"]], numeric(1))
  for (i in seq_len(nrow(catalogue))) {
    k <- catalogue[["factors"]][i]
    runs <- catalogue[["runs"]][i]
    if (runs == 2^k) {
      expect_equal(catalogue[["resolution"]][i], "Full")
    } else if (runs <= k) { # the 16-run row kept for 16 to 20 factors: 16 runs hold at most 15 factors
      expect_equal(catalogue[["resolution"]][i], "-")
    } else {
      first <- which(catlgFactors == k & catlgRuns == runs)[1] # FrF2 uses the first (minimum aberration) design
      expect_false(is.na(first), label = paste(k, "factors in", runs, "runs"))
      expect_equal(catalogue[["resolution"]][i], as.character(utils::as.roman(catlg[[first]][["res"]])), label = paste(k, "factors in", runs, "runs"))
    }
  }
  # 16 to 128 runs for every number of factors from 8 on (as in earlier versions, so the row numbers stay the same)
  for (k in 8:20)
    expect_equal(catalogue[["runs"]][catalogue[["factors"]] == k], c(16, 32, 64, 128))
})

test_that("The designs for up to 12 factors are unchanged", {
  # name, runs and resolution of every row of the design table for 2 to 12 factors, so that saved analyses keep their design
  expected <- list(
    "2"  = list(c("Full factorial"), c(4), c("Full")),
    "3"  = list(c("1/2 fraction", "Full factorial"), c(4, 8), c("III", "Full")),
    "4"  = list(c("1/2 fraction", "Full factorial"), c(8, 16), c("IV", "Full")),
    "5"  = list(c("1/4 fraction", "1/2 fraction", "Full factorial"), c(8, 16, 32), c("III", "V", "Full")),
    "6"  = list(c("1/8 fraction", "1/4 fraction", "1/2 fraction", "Full factorial"), c(8, 16, 32, 64), c("III", "IV", "VI", "Full")),
    "7"  = list(c("1/16 fraction", "1/8 fraction", "1/4 fraction", "1/2 fraction", "Full factorial"), c(8, 16, 32, 64, 128), c("III", "IV", "IV", "VII", "Full")),
    "8"  = list(c("1/16 fraction", "1/8 fraction", "1/4 fraction", "1/2 fraction"), c(16, 32, 64, 128), c("IV", "IV", "V", "VIII")),
    "9"  = list(c("1/32 fraction", "1/16 fraction", "1/8 fraction", "1/4 fraction"), c(16, 32, 64, 128), c("III", "IV", "IV", "VI")),
    "10" = list(c("1/64 fraction", "1/32 fraction", "1/16 fraction", "1/8 fraction"), c(16, 32, 64, 128), c("III", "IV", "IV", "V")),
    "11" = list(c("1/128 fraction", "1/64 fraction", "1/32 fraction", "1/16 fraction"), c(16, 32, 64, 128), c("III", "IV", "IV", "V")),
    "12" = list(c("1/256 fraction", "1/128 fraction", "1/64 fraction", "1/32 fraction"), c(16, 32, 64, 128), c("III", "IV", "IV", "IV"))
  )
  for (k in names(expected)) {
    rows <- designTableRows(as.numeric(k))
    expect_equal(rows[["name"]], expected[[k]][[1]], label = paste(k, "factors"))
    expect_equal(rows[["runs"]], expected[[k]][[2]], label = paste(k, "factors"))
    expect_equal(rows[["resolution"]], expected[[k]][[3]], label = paste(k, "factors"))
  }
})

test_that("Designs for 13 to 20 factors have 16 to 128 runs and the fraction of the full factorial in their name", {
  expect_equal(designTableRows(13)[["name"]], c("1/512 fraction", "1/256 fraction", "1/128 fraction", "1/64 fraction"))
  expect_equal(designTableRows(13)[["resolution"]], c("III", "IV", "IV", "IV"))
  expect_equal(designTableRows(16)[["runs"]], c(16, 32, 64, 128))
  expect_equal(designTableRows(16)[["resolution"]], c("-", "IV", "IV", "IV"))
  expect_equal(designTableRows(20)[["name"]], c("1/65536 fraction", "1/32768 fraction", "1/16384 fraction", "1/8192 fraction"))
  expect_equal(designTableRows(20)[["resolution"]], c("-", "III", "IV", "IV"))
  # more than 20 factors keep the rows of earlier versions
  expect_equal(designTableRows(21)[["runs"]], c(16, 32, 64, 128))
})

manyFactorOptions <- function(nFactors, row) {
  options <- analysisOptions("doeFactorial")
  options$actualExporter <- FALSE
  options$exportDesignFile <- ""
  options$numberOfCategorical <- nFactors
  rowNames <- paste("Row", seq_len(nFactors) - 1)
  options$categoricalVariables <- list(
    list(levels = rowNames, name = "data 1", values = paste0("X", seq_len(nFactors))),
    list(levels = rowNames, name = "data 2", values = rep("a", nFactors)),
    list(levels = rowNames, name = "data 3", values = rep("b", nFactors)))
  options$codedOutput <- TRUE
  options$displayDesign <- TRUE
  options$showDefiningRelation <- TRUE
  options$showAliasStructure <- FALSE
  options$factorialType <- "factorialTypeDefault"
  options$blocks <- "1"
  options$centerpoints <- 0
  options$replications <- 1
  options$runOrder <- "runOrderStandard"
  options$selectedRow <- row
  options$setSeed <- TRUE
  options$seed <- 1
  return(options)
}

definingRelationValue <- function(results, term) {
  rows <- results[["results"]][["showDefiningRelation"]][["data"]]
  for (row in rows)
    if (row[["term"]] == term)
      return(row[["value"]])
  return(NULL)
}

test_that("Saved analyses with 16 to 20 factors keep their row numbers: rows 1, 2 and 3 have 32, 64 and 128 runs", {
  for (nFactors in 16:20) {
    for (row in 1:3) {
      options <- c(catalogueOptions(nFactors), selectedRow = row)
      expect_equal(jaspQualityControl:::.doeFactorialGetSelectedDesign(NULL, options)[["runs"]], c(32, 64, 128)[row], label = paste(nFactors, "factors, row", row))
      expect_null(jaspQualityControl:::.doeFactorialDesignError(options))
    }
  }
})

summaryTable <- function(results) results[["results"]][["doeFactorialDesignSummaryTable"]]

test_that("The 16-run row for 16 to 20 factors gives an error; a row that does not exist asks to select a row", {
  for (nFactors in c(16:20, 21)) {
    set.seed(1)
    results <- runAnalysis("doeFactorial", "debug.csv", manyFactorOptions(nFactors, 0), view = FALSE, quiet = TRUE)
    expect_equal(summaryTable(results)[["error"]][["errorMessage"]],
                 "A 16-run design holds at most 15 two-level factors. Select a design with 32 or more runs.", label = paste(nFactors, "factors"))
    expect_null(results[["results"]][["displayDesign"]])
    expect_null(results[["results"]][["errorTable"]])
  }
  # e.g. row 4 left over after lowering the number of factors from 7 (5 rows) to 6 (4 rows)
  set.seed(1)
  results <- runAnalysis("doeFactorial", "debug.csv", manyFactorOptions(6, 4), view = FALSE, quiet = TRUE)
  expect_equal(results[["status"]], "complete")
  expect_true("Please select a row in the design table." %in% vapply(summaryTable(results)[["footnotes"]], `[[`, character(1), "text"))
  expect_null(results[["results"]][["displayDesign"]])
  expect_equal(length(jaspQualityControl:::.doeFactorialGetSelectedDesign(NULL, c(catalogueOptions(6), selectedRow = 4))), 0)
})

test_that("Designs with 13, 16 and 20 factors are generated with the runs and resolution of the design table", {
  for (nFactors in c(13, 16, 20)) {
    rows <- designTableRows(nFactors)
    for (row in which(rows[["runs"]] > nFactors)) {
      set.seed(1)
      results <- runAnalysis("doeFactorial", "debug.csv", manyFactorOptions(nFactors, row - 1), view = FALSE, quiet = TRUE)
      label <- paste(nFactors, "factors in", rows[["runs"]][row], "runs")
      expect_equal(results[["status"]], "complete", label = label)
      summary <- results[["results"]][["doeFactorialDesignSummaryTable"]][["data"]][[1]]
      expect_equal(summary[["baseRuns"]], rows[["runs"]][row], label = label)
      expect_equal(summary[["catFactors"]], nFactors, label = label)
      design <- do.call(rbind, lapply(results[["results"]][["displayDesign"]][["data"]], as.data.frame))
      expect_equal(nrow(design), rows[["runs"]][row], label = label)
      factors <- as.matrix(design[paste0("X", seq_len(nFactors))])
      expect_true(all(factors %in% c(-1, 1)), label = label)
      expect_equal(unname(colSums(factors)), rep(0, nFactors), label = label) # balanced
      expect_equal(unname(crossprod(factors)), diag(rows[["runs"]][row], nFactors), label = label) # orthogonal main effects
      expect_equal(definingRelationValue(results, "Resolution"), rows[["resolution"]][row], label = label)
    }
  }
})
