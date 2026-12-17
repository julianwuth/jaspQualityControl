context("[Quality Control] DoE Factorial Design - generators and defining relation")

relationOptions <- function(nFactors, row, type = "factorialTypeDefault", generators = "", blocks = "1", centerpoints = 0) {
  options <- analysisOptions("doeFactorial")
  options$actualExporter <- FALSE
  options$exportDesignFile <- ""
  options$numberOfCategorical <- nFactors
  rowNames <- paste("Row", seq_len(nFactors) - 1)
  options$categoricalVariables <- list(
    # the factor names are the letters of the defining relation (which skip I)
    list(levels = rowNames, name = "data 1", values = LETTERS[-9][seq_len(nFactors)]),
    list(levels = rowNames, name = "data 2", values = rep("a", nFactors)),
    list(levels = rowNames, name = "data 3", values = rep("b", nFactors)))
  options$categoricalNoLevels <- 2
  options$codedOutput <- TRUE
  options$displayDesign <- TRUE
  options$showDefiningRelation <- TRUE
  options$showAliasStructure <- TRUE
  options$factorialType <- type
  options$factorialTypeSpecifyGenerators <- generators
  options$factorialDesignTypeSplitPlotNumberHardToChangeFactors <- 1
  options$blocks <- blocks
  options$centerpoints <- centerpoints
  options$replications <- 1
  options$runOrder <- "runOrderStandard"
  options$selectedRow <- row
  options$setSeed <- TRUE
  options$seed <- 1
  return(options)
}

relationResults <- function(...) {
  set.seed(1)
  return(runAnalysis("doeFactorial", "debug.csv", relationOptions(...), view = FALSE, quiet = TRUE))
}

relationRows <- function(results) {
  rows <- results[["results"]][["showDefiningRelation"]][["data"]]
  setNames(vapply(rows, `[[`, character(1), "value"), vapply(rows, `[[`, character(1), "term"))
}

relationFootnotes <- function(results) {
  vapply(results[["results"]][["showDefiningRelation"]][["footnotes"]], `[[`, character(1), "text")
}

aliasRows <- function(results) {
  vapply(results[["results"]][["showAliasStructure"]][["data"]], `[[`, character(1), "Aliases")
}

designData <- function(results) {
  do.call(rbind, lapply(results[["results"]][["displayDesign"]][["data"]], as.data.frame))
}

# the words of "I = ABCE = -BCDF", as a list of letters with their sign
relationWords <- function(relation) {
  words <- strsplit(relation, " = ", fixed = TRUE)[[1]][-1]
  lapply(words, function(word) list(sign = if (startsWith(word, "-")) -1 else 1, letters = strsplit(sub("^-", "", word), "")[[1]]))
}

# every word of the defining relation is a product of factor columns that equals its sign in every (non-centre) run
expectWordsHoldInDesign <- function(results) {
  design <- designData(results)
  for (word in relationWords(relationRows(results)[["Defining relation"]])) {
    product <- Reduce(`*`, design[word$letters])
    product <- product[product != 0]
    expect_true(all(product == word$sign), label = paste(word$letters, collapse = ""))
  }
}

test_that("Half fraction of three factors in four runs: C = AB, I = ABC, resolution III, A aliased with BC", {
  results <- relationResults(3, 0)
  rows <- relationRows(results)
  expect_equal(rows[["Generators"]], "C = AB")
  expect_equal(rows[["Defining relation"]], "I = ABC")
  expect_equal(rows[["Resolution"]], "III")
  expect_equal(rows[["Word length pattern"]], "A3 = 1")
  expect_equal(aliasRows(results), c("A=BC", "B=AC", "C=AB"))
  design <- designData(results)
  expect_equal(nrow(design), 4)
  expect_equal(design[["A"]] * design[["B"]] * design[["C"]], rep(1, 4))
  expectWordsHoldInDesign(results)
})

test_that("Specified generators E = ABC and F = BCD give I = ABCE = BCDF = ADEF (resolution IV) in 16 runs", {
  results <- relationResults(6, 1, type = "factorialTypeSpecify", generators = "E=ABC\nF=BCD")
  rows <- relationRows(results)
  expect_equal(rows[["Generators"]], "E = ABC, F = BCD")
  expect_equal(rows[["Defining relation"]], "I = ABCE = BCDF = ADEF")
  expect_equal(rows[["Resolution"]], "IV")
  expect_equal(rows[["Word length pattern"]], "A3 = 0, A4 = 3")
  design <- designData(results)
  expect_equal(nrow(design), 16)
  expect_equal(design[["E"]], design[["A"]] * design[["B"]] * design[["C"]])
  expect_equal(design[["F"]], design[["B"]] * design[["C"]] * design[["D"]])
  expectWordsHoldInDesign(results)
  # the alias table is now also shown for specified generators: e.g. AB = CE from ABCE
  expect_true(any(grepl("AB=CE", aliasRows(results), fixed = TRUE)))
  jaspTools::expect_snapshot_table(results[["results"]][["showDefiningRelation"]], "specified-generators-defining-relation")
})

test_that("The default 16-run design for 6 factors has the generators of the FrF2 catalogue design", {
  results <- relationResults(6, 1)
  # FrF2 stores each generator as a column number of the full factorial in the 4 base factors (Yates order)
  generatorColumns <- DoE.base::design.info(FrF2::FrF2(nruns = 16, nfactors = 6))[["catlg.entry"]][[1]][["gen"]]
  generatorWords <- lapply(generatorColumns, function(column) LETTERS[which(bitwAnd(column, 2^(0:3)) > 0)])
  expect_equal(relationRows(results)[["Generators"]], paste(c("E", "F"), "=", vapply(generatorWords, paste, character(1), collapse = ""), collapse = ", "))
  # the defining relation: the two generator words and their product (letters in one word only)
  words <- list(sort(c(generatorWords[[1]], "E")), sort(c(generatorWords[[2]], "F")))
  product <- sort(c(setdiff(words[[1]], words[[2]]), setdiff(words[[2]], words[[1]])))
  expected <- paste("I", paste(words[[1]], collapse = ""), paste(words[[2]], collapse = ""), paste(product, collapse = ""), sep = " = ")
  expect_equal(relationRows(results)[["Defining relation"]], expected)
  expect_equal(relationRows(results)[["Resolution"]], "IV")
  expectWordsHoldInDesign(results)
})

test_that("A full factorial has no generators", {
  results <- relationResults(3, 1)
  rows <- relationRows(results)
  expect_equal(unname(rows), c("None (full factorial)", "I", "Full"))
  expect_equal(names(rows), c("Generators", "Defining relation", "Resolution"))
})

test_that("A generator with a minus sign gives a word with a minus sign", {
  results <- relationResults(3, 0, type = "factorialTypeSpecify", generators = "C=-AB")
  rows <- relationRows(results)
  expect_equal(rows[["Generators"]], "C = -AB")
  expect_equal(rows[["Defining relation"]], "I = -ABC")
  expectWordsHoldInDesign(results)
})

test_that("Split-plot designs show their defining relation and alias structure", {
  results <- relationResults(4, 0, type = "factorialTypeSplit")
  rows <- relationRows(results)
  expect_equal(rows[["Defining relation"]], "I = ABCD")
  expect_equal(rows[["Resolution"]], "IV")
  expect_equal(aliasRows(results), c("AB=CD", "AC=BD", "AD=BC"))
  expectWordsHoldInDesign(results)
})

test_that("General full factorial designs have no defining relation and no alias table", {
  options <- relationOptions(3, 0, type = "generalFullFactorial")
  options$categoricalNoLevels <- 3
  options$categoricalVariables[[4]] <- list(levels = paste("Row", 0:2), name = "data 4", values = rep("c", 3))
  set.seed(1)
  results <- runAnalysis("doeFactorial", "debug.csv", options, view = FALSE, quiet = TRUE)
  expect_null(results[["results"]][["showDefiningRelation"]])
  expect_null(results[["results"]][["showAliasStructure"]])
  expect_equal(length(results[["results"]][["displayDesign"]][["data"]]), 27)
})

test_that("Blocked designs and centre points: the defining relation is that of the treatment factors", {
  results <- relationResults(6, 1, blocks = "higherOrder2", centerpoints = 2)
  rows <- relationRows(results)
  expect_equal(rows[["Resolution"]], "IV")
  expect_equal(length(relationWords(rows[["Defining relation"]])), 3)
  expectWordsHoldInDesign(results)
  expect_true(any(grepl("effects confounded with the blocks are shown in the Alias Structure", relationFootnotes(results), fixed = TRUE)))
})

test_that("Long defining relations show the shortest words and the full word length pattern", {
  results <- relationResults(13, 0) # 13 factors in 16 runs: 9 generators, 511 words
  rows <- relationRows(results)
  expect_equal(length(strsplit(rows[["Generators"]], ", ", fixed = TRUE)[[1]]), 9)
  words <- relationWords(rows[["Defining relation"]])
  expect_equal(length(words), 63)
  pattern <- as.numeric(sub("^A[0-9]+ = ", "", strsplit(rows[["Word length pattern"]], ", ", fixed = TRUE)[[1]]))
  expect_equal(sum(pattern), 511)
  expect_equal(min(lengths(lapply(words, `[[`, "letters"))), 3)
  expect_true("The defining relation has 511 words; only the 63 shortest are shown." %in% relationFootnotes(results))
  expectWordsHoldInDesign(results)
})

test_that("The defining relation is found from the design matrix for every two-level design type", {
  relation <- jaspQualityControl:::.doeFactorialDefiningRelation
  # a full factorial with replications and centre points
  expect_equal(relation(FrF2::FrF2(nruns = 8, nfactors = 3, ncenter = 2, replications = 2, seed = 1))[["generators"]], character(0))
  # the words of the 2^(7-3) design: 2^3 - 1 = 7 words, all constant in the design
  result <- relation(FrF2::FrF2(nruns = 16, nfactors = 7, seed = 1))
  expect_equal(length(result[["words"]]), 7)
  expect_equal(min(result[["lengths"]]), 4)
  design <- as.data.frame(FrF2::FrF2(nruns = 16, nfactors = 7, seed = 1))
  design[] <- lapply(design, function(column) as.numeric(as.character(column)))
  for (word in result[["words"]])
    expect_equal(length(unique(Reduce(`*`, design[strsplit(word, "")[[1]]]))), 1, label = word)
})

test_that("Generators for 9 or more factors use the letters of the output, which skip I", {
  generators <- "E=ABC\nF=ABD\nG=ACD\nH=BCD\nJ=ABCD\nK=AB"
  results <- relationResults(10, 0, type = "factorialTypeSpecify", generators = generators) # 10 factors in 16 runs
  rows <- relationRows(results)
  expect_equal(rows[["Generators"]], "E = ABC, F = ABD, G = ACD, H = BCD, J = ABCD, K = AB")
  expect_equal(rows[["Resolution"]], "III")
  expectWordsHoldInDesign(results)
  design <- designData(results)
  expect_equal(design[["J"]], design[["A"]] * design[["B"]] * design[["C"]] * design[["D"]])
  expect_equal(design[["K"]], design[["A"]] * design[["B"]])
  # inputs of earlier versions, which called the 9th factor I, give the same design
  oldInput <- relationResults(10, 0, type = "factorialTypeSpecify", generators = "E=ABC\nF=ABD\nG=ACD\nH=BCD\nI=ABCD\nJ=AB")
  expect_equal(relationRows(oldInput), rows)
  expect_equal(designData(oldInput), design)
})

test_that("Without generators the tables ask for them", {
  results <- relationResults(5, 1, type = "factorialTypeSpecify", generators = "")
  note <- "Enter the design generators (e.g. E=ABC) to show this table."
  expect_true(note %in% relationFootnotes(results))
  expect_true(note %in% vapply(results[["results"]][["showAliasStructure"]][["footnotes"]], `[[`, character(1), "text"))
})

test_that("an export that cannot be written does not stop the factorial worksheet", {
  options <- relationOptions(3, 0)
  # a directory cannot be written as a file
  options$exportDesignFile <- tempdir()
  options$actualExporter   <- TRUE
  set.seed(1)
  results <- runAnalysis("doeFactorial", "debug.csv", options, view = FALSE, quiet = TRUE)
  expect_identical(results[["status"]], "complete")
  expect_gt(length(designData(results)), 0)
})

test_that("The design summary says whether the factorial worksheet was written", {
  summaryFootnotes <- function(results)
    vapply(results[["results"]][["doeFactorialDesignSummaryTable"]][["footnotes"]], `[[`, character(1), "text")
  options <- relationOptions(3, 0)
  options$actualExporter   <- TRUE
  options$exportDesignFile <- tempfile(fileext = ".csv")
  on.exit(unlink(options$exportDesignFile))
  set.seed(1)
  results <- runAnalysis("doeFactorial", "debug.csv", options, view = FALSE, quiet = TRUE)
  expect_true(file.exists(options$exportDesignFile))
  expect_true(gettextf("The design is exported as '%1$s'.", basename(options$exportDesignFile)) %in% summaryFootnotes(results))

  options$exportDesignFile <- file.path(tempfile(), "design.csv") # the folder does not exist
  set.seed(1)
  results <- runAnalysis("doeFactorial", "debug.csv", options, view = FALSE, quiet = TRUE)
  expect_identical(results[["status"]], "complete")
  footnotes <- summaryFootnotes(results)
  expect_true(any(grepl("could not be written", footnotes, fixed = TRUE)))
  expect_false(any(grepl("is exported as", footnotes, fixed = TRUE)))
  expect_gt(length(designData(results)), 0)
})
