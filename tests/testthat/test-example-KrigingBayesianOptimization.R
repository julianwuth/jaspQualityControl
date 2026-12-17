context("Example: KrigingBayesianOptimization")

# The JASP file is stored in the module's inst/examples/ folder.

test_that("doeSurrogateOptimization results match", {

  # Run the R syntax of analysis 1 of the JASP example file on the data of the file
  jaspFile <- exampleJaspFile("KrigingBayesianOptimization.jasp")
  set.seed(1)
  results <- jaspTools::runAnalysisSyntax(jaspFile = jaspFile, jaspQualityControl::doeSurrogateOptimization(
          data = NULL,
          version = "0.98.6",
          constrainedSpacePlot = TRUE,
          infillPathPlot = TRUE,
          inputs = ~ x1 + x2,
          leaveOneOutTable = TRUE,
          linearConstraints = "x1 + x2 <= 5",
          nuggetEstimate = TRUE,
          plotHorizontalInput = "x1",
          plotVerticalInput = "x2",
          randomSeed = 165249,
          response = ~ Score,
          searchBounds = list(optionKey = "variable", types = list("scale", "scale"), value = list(list(lowerSearchBound = "0", upperSearchBound = "5", variable = "x1"), list(lowerSearchBound = "0", upperSearchBound = "5", variable = "x2"))),
          setSeed = TRUE))

  for (name in c("modelSummaryTable", "hyperparameterTable", "leaveOneOutTable", "suggestionsTable")) {
    snapshotTableNode <- results[["results"]][[name]]
    jaspTools::expect_snapshot_table(snapshotTableNode, gsub("([A-Z])", "-\\L\\1", name, perl = TRUE))
  }

  for (name in c("predictedMeanPlot", "acquisitionPlot", "infillPathPlot", "convergencePlot", "constrainedSpacePlot"))
    expect_identical(results[["results"]][[name]][["status"]], "complete", info = name)

})
