context("[Quality Control] DoE Response surface methodology - default designs")

# The design table of the form (inst/qml/doeResponseSurfaceMethodology.qml) shows the default central composite designs that
# R generates (.doeRsmDefaultDesigns in R/doeResponseSurfaceMethodology.R); both copies must describe the same designs.

qmlCentralCompositeDesigns <- function() {
  qml <- readLines(testthat::test_path("..", "..", "inst", "qml", "doeResponseSurfaceMethodology.qml"), warn = FALSE)
  first <- grep("if (centralCompositeDesign.checked) // CCD", qml, fixed = TRUE)
  last <- grep("else // BBD", qml, fixed = TRUE)
  lines <- qml[first:last]
  designs <- NULL
  k <- NA
  for (line in lines) {
    if (grepl("case [0-9]+:", line))
      k <- as.numeric(sub("^.*case ([0-9]+):.*$", "\\1", line))
    if (grepl("^\\s*\"(Full|Half)\",", line)) {
      values <- trimws(strsplit(sub("//.*$", "", line), ",")[[1]])
      values <- values[nzchar(values)]
      designs <- rbind(designs, data.frame(k = k, type = gsub("\"", "", values[1]), runs = as.numeric(values[2]),
                                           total = as.numeric(values[3]), alpha = as.numeric(values[6])))
    }
  }
  return(designs)
}

test_that("The central composite designs of the form are the designs that R generates", {
  qmlDesigns <- qmlCentralCompositeDesigns()
  expect_equal(sort(unique(qmlDesigns[["k"]])), 2:10)
  for (k in unique(qmlDesigns[["k"]])) {
    rows <- qmlDesigns[qmlDesigns[["k"]] == k, ]
    for (row in seq_len(nrow(rows))) {
      options <- list(selectedRow = row - 1, numberOfContinuous = k, designType = "centralCompositeDesign",
                      centerPointType = "default", alphaType = "default", separateAxialBlock = FALSE, cubeBlocks = "1", replicates = 1)
      spec <- jaspQualityControl:::.doeGetSelectedDesign(options)
      label <- paste(k, "factors, row", row)
      expect_equal(spec[["designType"]], if (rows[["type"]][row] == "Half") 1 else 0, label = label)
      expect_equal(spec[["runs"]], rows[["runs"]][row], label = label)
      expect_equal(spec[["cube"]] + spec[["axial"]], rows[["total"]][row], label = label)
      expect_equal(spec[["alpha"]], rows[["alpha"]][row], tolerance = 0.005, label = label)
    }
  }
  # every number of factors from 5 on has a half-fraction cube as its last row
  expect_equal(qmlDesigns[["k"]][qmlDesigns[["type"]] == "Half"], 5:10)
})

test_that("The half-fraction rows follow from the stated rule for the centre points and alpha", {
  # cube: the 2^(k - 1) half fraction, F cube points, F0 centre points in the cube and a0 in the axial part (both >= 1);
  # orthogonal blocking of the cube and the axial block needs alpha^2 = F (2k + a0) / (2 (F + F0))
  orthogonalAlpha <- function(k, F0, a0) sqrt(2^(k - 1) * (2 * k + a0) / (2 * (2^(k - 1) + F0)))
  for (k in 5:10) {
    nCubePoints <- 2^(k - 1)
    if (k <= 8) {
      # rotatable alpha F^(1/4); (F0, a0) with the smallest F0 + a0, then the smallest difference, whose orthogonal
      # blocking alpha is within 0.01 of it
      alpha <- nCubePoints^(1 / 4)
      grid <- expand.grid(F0 = 1:20, a0 = 1:20)
      grid[["difference"]] <- abs(orthogonalAlpha(k, grid[["F0"]], grid[["a0"]]) - alpha)
      grid <- grid[grid[["difference"]] < 0.01, ]
      best <- grid[order(grid[["F0"]] + grid[["a0"]], grid[["difference"]])[1], ]
      F0 <- best[["F0"]]
      a0 <- best[["a0"]]
    } else {
      # the centre points of the blocked full-cube row (row 2) of the same number of factors, alpha for orthogonal blocking
      fullCube <- jaspQualityControl:::.doeRsmDefaultDesigns(k, 2, "centralCompositeDesign")
      F0 <- fullCube[["cube"]]
      a0 <- fullCube[["axial"]]
      alpha <- orthogonalAlpha(k, F0, a0)
    }
    options <- list(selectedRow = 2, numberOfContinuous = k, designType = "centralCompositeDesign",
                    centerPointType = "default", alphaType = "default", separateAxialBlock = FALSE, cubeBlocks = "1", replicates = 1)
    spec <- jaspQualityControl:::.doeGetSelectedDesign(options)
    label <- paste(k, "factors")
    expect_equal(spec[["designType"]], 1, label = label)
    expect_equal(c(spec[["cube"]], spec[["axial"]]), c(F0, a0), label = label)
    expect_equal(spec[["runs"]], nCubePoints + 2 * k + F0 + a0, label = label)
    expect_equal(spec[["alpha"]], alpha, tolerance = 1e-8, label = label)
  }
})
