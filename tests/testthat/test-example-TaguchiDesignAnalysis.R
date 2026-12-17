context("Example: TaguchiDesignAnalysis")

# The JASP file is stored in the module's inst/examples/ folder.

test_that("doeTaguchiAnalysis results match", {

  # Run the R syntax of analysis 1 of the JASP example file on the data of the file
  jaspFile <- exampleJaspFile("TaguchiDesignAnalysis.jasp")
  set.seed(1)
  results <- jaspTools::runAnalysisSyntax(jaspFile = jaspFile, jaspQualityControl::doeTaguchiAnalysis(
          data = NULL,
          version = "0.98.6",
          anovaTable = TRUE,
          factors = ~ A + B + C,
          responses = ~ y1 + y2))

  for (name in c("runTable", "responseTableSignalToNoise", "responseTableMeans", "optimalLevelsTable", "predictionTable",
                 "anovaTable")) {
    snapshotTableNode <- results[["results"]][[name]]
    jaspTools::expect_snapshot_table(snapshotTableNode, gsub("([A-Z])", "-\\L\\1", name, perl = TRUE))
  }

  for (name in c("mainEffectsPlotSignalToNoise", "mainEffectsPlotMeans"))
    expect_identical(results[["results"]][[name]][["status"]], "complete", info = name)

})
