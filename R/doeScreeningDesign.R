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
doeScreeningDesignInternal <- function(jaspResults, dataset, options, ...) {

  .doeScreeningSelectionGuideTable(jaspResults, options)

  design <- try(.doeScreeningGenerateDesign(options))
  if (isTryError(design)) {
    tb <- createJaspTable(title = gettext("Design Summary"), position = 2L)
    tb$dependOn(options = .doeScreeningBaseDependencies())
    tb$setError(gettextf("The design could not be created: %s", .extractErrorMessage(design)))
    jaspResults[["doeScreeningErrorTable"]] <- tb
    return()
  }

  # export first, so that the summary table can say whether the file was written
  exported <- .doeWorksheetExport(options, design[["display"]], design[["factorNames"]], 2L + seq_along(design[["factorNames"]]))

  .doeScreeningSummaryTable(jaspResults, options, design, exported)
  .doeScreeningDesignTable(jaspResults, options, design)
  .doeScreeningCorrelationMapPlot(jaspResults, options, design)
}

# Options that change the base design (the runs before centre points, replication and randomization)
.doeScreeningDesignDependencies <- function() {
  return(c("screeningDesignType", "numberOfFactors", "numberOfTwoLevelFactors", "plackettBurmanRuns",
           "continuousFactors", "categoricalFactors"))
}

.doeScreeningBaseDependencies <- function() {
  return(c(.doeScreeningDesignDependencies(), "centerpoints", "replications", "setSeed", "seed", "randomSeed"))
}

# Writes the worksheet of a design generator when 'Export design' is checked. Returns NA when no export is asked for,
# otherwise whether the file was written: writing can fail, e.g. for a folder that JASP may not write to.
.doeWorksheetExport <- function(options, design, factorNames, factorIndices, responseNames = "Response") {
  if (options[["exportDesignFile"]] == "" || !options[["actualExporter"]])
    return(NA)
  written <- try(.doeRsmExportDesign(options, design, factorNames, factorIndices, responseNames = responseNames), silent = TRUE)
  return(!isTryError(written) && dir.exists(dirname(options[["exportDesignFile"]])))
}

# Footnote on the export for the summary table of a design generator; exported as returned by .doeWorksheetExport()
.doeWorksheetExportFootnote <- function(table, options, exported) {
  if (options[["exportDesignFile"]] == "")
    return()
  if (!options[["actualExporter"]]) {
    table$addFootnote(gettext("The design is not exported until 'Export design' is checked."))
  } else if (isTRUE(exported)) {
    table$addFootnote(gettextf("The design is exported as '%1$s'.", basename(options[["exportDesignFile"]])))
  } else {
    table$addFootnote(gettextf("The design could not be written to '%1$s'. Check that the folder exists and that JASP may write to it.", options[["exportDesignFile"]]))
  }
}

# Antisymmetric conference matrix of order 12 (Paley construction from the quadratic residues modulo 11):
# C has zeros on the diagonal, +1 or -1 elsewhere, and t(C) %*% C = 11 * I
.doeScreeningConferenceMatrix12 <- function() {
  q        <- 11
  residues <- unique((seq_len(q - 1)^2) %% q)
  quadraticCharacter <- function(a) {
    a <- a %% q
    ifelse(a == 0, 0, ifelse(a %in% residues, 1, -1))
  }
  jacobsthal <- outer(0:(q - 1), 0:(q - 1), function(i, j) quadraticCharacter(j - i))
  return(rbind(c(0, rep(1, q)), cbind(rep(-1, q), jacobsthal)))
}

# Definitive screening design from a conference matrix: every row followed by its mirror image, and one centre run
.doeScreeningFoldOver <- function(conference) {
  pairs <- do.call(rbind, lapply(seq_len(nrow(conference)), function(i) rbind(conference[i, ], -conference[i, ])))
  return(rbind(pairs, 0))
}

# Factor names and levels as entered in the two tables of the form; only the first n rows are used
.doeScreeningFactorTable <- function(tableView, n, numericLevels) {
  if (n == 0)
    return(data.frame(name = character(0), low = numeric(0), high = numeric(0)))
  columns <- lapply(tableView, function(column) unlist(column[["values"]]))
  if (length(columns) < 3 || any(lengths(columns) < n))
    stop(gettext("The factor table is incomplete."))
  columns <- lapply(columns, `[`, seq_len(n))
  names <- trimws(as.character(columns[[1]]))
  if (numericLevels) {
    low  <- as.numeric(columns[[2]])
    high <- as.numeric(columns[[3]])
  } else {
    low  <- trimws(as.character(columns[[2]]))
    high <- trimws(as.character(columns[[3]]))
  }
  return(data.frame(name = names, low = low, high = high, stringsAsFactors = FALSE))
}

.doeScreeningFactors <- function(options) {
  continuous  <- .doeScreeningFactorTable(options[["continuousFactors"]],  options[["numberOfFactors"]],         numericLevels = TRUE)
  categorical <- .doeScreeningFactorTable(options[["categoricalFactors"]], options[["numberOfTwoLevelFactors"]], numericLevels = FALSE)
  factorNames <- c(continuous[["name"]], categorical[["name"]])

  if (length(factorNames) < 2)
    stop(gettext("At least two factors are needed."))
  if (any(factorNames == ""))
    stop(gettext("Every factor needs a name."))
  if (anyDuplicated(factorNames))
    stop(gettextf("Duplicate factor names are not allowed: %s.", paste(unique(factorNames[duplicated(factorNames)]), collapse = ", ")))
  for (i in seq_len(nrow(continuous))) {
    if (is.na(continuous[["low"]][i]) || is.na(continuous[["high"]][i]))
      stop(gettextf("The low and high levels of factor '%s' must be numbers.", continuous[["name"]][i]))
    if (continuous[["low"]][i] == continuous[["high"]][i])
      stop(gettextf("The low and high levels of factor '%s' must differ.", continuous[["name"]][i]))
  }
  for (i in seq_len(nrow(categorical))) {
    if (categorical[["low"]][i] == "" || categorical[["high"]][i] == "" || categorical[["low"]][i] == categorical[["high"]][i])
      stop(gettextf("Categorical factor '%s' needs two different level names.", categorical[["name"]][i]))
  }
  return(list(continuous = continuous, categorical = categorical, names = factorNames))
}

# The design in coded units (-1, 0, 1) and in standard order, as given by the package that constructs it.
# Continuous factors come first, the two-level categorical factors last.
.doeScreeningBaseDesign <- function(type, nContinuous, nCategorical, nRuns) {
  nFactors <- nContinuous + nCategorical
  note     <- character(0)
  if (type == "plackettBurman") {
    if (length(nRuns) != 1 || is.na(nRuns))
      stop(gettext("Select the number of runs of the Plackett-Burman design."))
    if (nRuns <= nFactors)
      stop(gettextf("A Plackett-Burman design with %1$s runs can hold at most %2$s factors.", nRuns, nRuns - 1))
    # pb() prints (cat) and warns about aliasing; the aliasing is reported in the summary table instead
    utils::capture.output(design <- suppressWarnings(FrF2::pb(nruns = nRuns, nfactors = nFactors, randomize = FALSE)))
    coded <- DoE.base::desnum(design)
  } else {
    # the form limits these, but a value can stay above a lowered maximum after switching the design type
    if (nContinuous < 4 || nContinuous > 12)
      stop(gettextf("A definitive screening design needs 4 to 12 continuous factors, not %1$s.", nContinuous))
    if (nCategorical > 4)
      stop(gettextf("A definitive screening design takes at most 4 categorical factors, not %1$s.", nCategorical))
    if (nCategorical > 0) {
      coded <- as.matrix(daewr::DefScreen(m = nContinuous, c = nCategorical))
      note  <- gettext("With categorical factors, the design gets extra runs in which the continuous factors are at their centre and the categorical factors at either level, instead of a single centre run (Jones & Nachtsheim, 2013). Centre points cannot be added.")
    } else if (nContinuous %% 2 == 1) {
      # For an odd number of factors, the design for one factor more without its last column keeps all main effects
      # uncorrelated; it has two runs more than the smallest design (2k + 3 instead of 2k + 1 runs).
      coded <- .doeScreeningDefinitiveDesign(nContinuous + 1)[, seq_len(nContinuous), drop = FALSE]
      note  <- gettextf("For an odd number of factors, the design for %1$s factors without its last column is used: %2$s runs instead of %3$s, so that the main effects stay uncorrelated.", nContinuous + 1, nrow(coded), 2 * nContinuous + 1)
    } else {
      coded <- .doeScreeningDefinitiveDesign(nContinuous)
    }
  }
  coded <- unname(coded)
  storage.mode(coded) <- "double"
  return(list(coded = coded, note = note))
}

# Definitive screening design without categorical factors for an even number of factors. daewr gives designs from
# conference matrices up to 10 factors; its 12-factor design has correlated main effects, so that one is built from
# the conference matrix of order 12.
.doeScreeningDefinitiveDesign <- function(nFactors) {
  if (nFactors == 12)
    return(.doeScreeningFoldOver(.doeScreeningConferenceMatrix12()))
  return(as.matrix(daewr::DefScreen(m = nFactors)))
}

.doeScreeningGenerateDesign <- function(options) {
  type         <- options[["screeningDesignType"]]
  factors      <- .doeScreeningFactors(options)
  nContinuous  <- options[["numberOfFactors"]]
  nCategorical <- options[["numberOfTwoLevelFactors"]]
  nRuns        <- if (type == "plackettBurman") suppressWarnings(as.integer(options[["plackettBurmanRuns"]])) else NA_integer_

  base <- .doeScreeningBaseDesign(type, nContinuous, nCategorical, nRuns)

  # Centre points need all factors to be continuous; the form disables the field otherwise, but a disabled field keeps its value
  nCenter      <- if (nCategorical == 0) options[["centerpoints"]] else 0L
  replications <- options[["replications"]]
  nFactors     <- nContinuous + nCategorical
  coded        <- rbind(base[["coded"]], matrix(0, nrow = nCenter, ncol = nFactors))
  nPerReplicate <- nrow(coded)

  # every replicate is randomized on its own (as in the factorial worksheet), centre points included
  seed <- .doeGetSeed(options)
  set.seed(seed)
  runOrder <- unlist(lapply(seq_len(replications), function(r) (r - 1L) * nPerReplicate + sample.int(nPerReplicate)))

  codedAll <- coded[rep(seq_len(nPerReplicate), replications), , drop = FALSE]
  factorKeys <- .doeFactorialFactorKeys(factors[["names"]])
  display <- data.frame(ro = runOrder, sro = seq_len(nPerReplicate * replications))
  isContinuous <- seq_len(nFactors) <= nContinuous
  for (j in seq_len(nFactors)) {
    column <- codedAll[, j]
    if (!options[["codedOutput"]]) {
      if (isContinuous[j]) {
        low    <- factors[["continuous"]][["low"]][j]
        high   <- factors[["continuous"]][["high"]][j]
        column <- (high + low) / 2 + column * (high - low) / 2
      } else {
        levels <- factors[["categorical"]][j - nContinuous, c("low", "high")]
        column <- ifelse(column < 0, levels[["low"]], levels[["high"]])
      }
    }
    display[[factorKeys[j]]] <- column
  }
  if (replications > 1)
    display[["Replication"]] <- rep(seq_len(replications), each = nPerReplicate)
  display <- .doeFactorialSetDisplayOrder(options, display)
  rownames(display) <- NULL

  return(list(
    type          = type,
    base          = base[["coded"]],
    note          = base[["note"]],
    display       = display,
    factorNames   = factors[["names"]],
    factorKeys    = factorKeys,
    isContinuous  = isContinuous,
    nContinuous   = nContinuous,
    nCategorical  = nCategorical,
    nCenter       = nCenter,
    replications  = replications,
    seed          = seed
  ))
}

# Model columns for the correlations: main effects, two-factor interactions and (for three-level factors) squared terms
.doeScreeningModelColumns <- function(coded, factorNames, squared, interactions = TRUE) {
  columns <- coded
  colnames(columns) <- factorNames
  terms <- data.frame(term = factorNames, kind = "main", stringsAsFactors = FALSE)
  nFactors <- ncol(coded)
  if (interactions && nFactors > 1) {
    pairs <- utils::combn(nFactors, 2)
    interactionColumns <- coded[, pairs[1, ], drop = FALSE] * coded[, pairs[2, ], drop = FALSE]
    colnames(interactionColumns) <- paste0(factorNames[pairs[1, ]], "\u00D7", factorNames[pairs[2, ]])
    columns <- cbind(columns, interactionColumns)
    terms <- rbind(terms, data.frame(term = colnames(interactionColumns), kind = "interaction", stringsAsFactors = FALSE))
  }
  if (any(squared)) {
    squaredColumns <- coded[, squared, drop = FALSE]^2
    colnames(squaredColumns) <- paste0(factorNames[squared], "\u00B2")
    columns <- cbind(columns, squaredColumns)
    terms <- rbind(terms, data.frame(term = colnames(squaredColumns), kind = "squared", stringsAsFactors = FALSE))
  }
  return(list(columns = columns, terms = terms))
}

.doeScreeningAbsCorrelation <- function(x, y) {
  r <- suppressWarnings(stats::cor(x, y))
  r[is.na(r)] <- 0 # a constant column is uncorrelated with all others
  return(abs(r))
}

# Largest p such that every set of p factors contains all 2^p level combinations (checked up to maxSubsets sets of
# factors per p). Returns the confirmed projectivity and whether a larger one could not be checked.
.doeScreeningProjectivity <- function(coded, maxSubsets = 2e4) {
  nRuns    <- nrow(coded)
  nFactors <- ncol(coded)
  bits     <- (coded > 0) * 1
  projectivity <- 1L
  for (p in seq_len(nFactors)[-1]) {
    if (2^p > nRuns)
      return(list(projectivity = projectivity, unchecked = FALSE))
    if (choose(nFactors, p) > maxSubsets)
      return(list(projectivity = projectivity, unchecked = TRUE))
    subsets  <- utils::combn(nFactors, p)
    weights  <- 2^(seq_len(p) - 1)
    complete <- apply(subsets, 2, function(subset) length(unique(bits[, subset, drop = FALSE] %*% weights)) == 2^p)
    if (!all(complete))
      return(list(projectivity = projectivity, unchecked = FALSE))
    projectivity <- p
  }
  return(list(projectivity = projectivity, unchecked = FALSE))
}

.doeScreeningSummaryTable <- function(jaspResults, options, design, exported) {
  if (!is.null(jaspResults[["doeScreeningSummaryTable"]]))
    return()

  isPb <- design[["type"]] == "plackettBurman"
  tb <- createJaspTable(title = gettext("Design Summary"), position = 2L)
  tb$addColumnInfo(name = "title",        title = gettext("Variable"),                type = "string")
  tb$addColumnInfo(name = "design",       title = gettext("Design"),                  type = "string")
  tb$addColumnInfo(name = "contFactors",  title = gettext("Continuous factors"),      type = "integer")
  tb$addColumnInfo(name = "catFactors",   title = gettext("Categorical factors"),     type = "integer")
  tb$addColumnInfo(name = "baseRuns",     title = gettext("Base runs"),               type = "integer")
  tb$addColumnInfo(name = "centerpoints", title = gettext("Added centre points"),      type = "integer")
  tb$addColumnInfo(name = "replications", title = gettext("Replications"),            type = "integer")
  tb$addColumnInfo(name = "totalRuns",    title = gettext("Total runs"),              type = "integer")
  tb$addColumnInfo(name = "corMain",        title = gettext("Max. |r| between main effects"),                       type = "number")
  tb$addColumnInfo(name = "corInteraction", title = gettext("Max. |r| main effect vs. two-factor interaction"),      type = "number")
  if (!isPb)
    tb$addColumnInfo(name = "corSquared",   title = gettext("Max. |r| main effect vs. squared term"),               type = "number")
  if (isPb)
    tb$addColumnInfo(name = "projectivity", title = gettext("Projectivity"),                                        type = "string")
  tb$transpose <- TRUE
  # the seed only changes the run order, which the summary does not show
  tb$dependOn(options = c("displayDesign", "actualExporter", "exportDesignFile", "centerpoints", "replications", .doeScreeningDesignDependencies()))
  if (isPb) {
    tb$addCitation(gettext("Plackett, R. L., & Burman, J. P. (1946). The design of optimum multifactorial experiments. Biometrika, 33(4), 305-325."))
  } else {
    tb$addCitation(gettext("Jones, B., & Nachtsheim, C. J. (2011). A class of three-level designs for definitive screening in the presence of second-order effects. Journal of Quality Technology, 43(1), 1-15."))
    if (design[["nCategorical"]] > 0)
      tb$addCitation(gettext("Jones, B., & Nachtsheim, C. J. (2013). Definitive screening designs with added two-level categorical factors. Journal of Quality Technology, 45(2), 121-129."))
  }
  jaspResults[["doeScreeningSummaryTable"]] <- tb

  base     <- design[["base"]]
  baseRuns <- nrow(base)
  squared  <- if (isPb) rep(FALSE, ncol(base)) else design[["isContinuous"]]
  model    <- .doeScreeningModelColumns(base, design[["factorNames"]], squared)
  main     <- model[["terms"]][["kind"]] == "main"
  corMain  <- .doeScreeningAbsCorrelation(model[["columns"]][, main, drop = FALSE], model[["columns"]][, main, drop = FALSE])
  corMain  <- max(corMain[upper.tri(corMain)])
  interaction <- model[["terms"]][["kind"]] == "interaction"
  corInteraction <- if (any(interaction)) max(.doeScreeningAbsCorrelation(model[["columns"]][, main, drop = FALSE], model[["columns"]][, interaction, drop = FALSE])) else NA

  tb[["title"]]          <- gettext("Value")
  tb[["design"]]         <- if (isPb) gettext("Plackett-Burman") else gettext("Definitive screening")
  tb[["contFactors"]]    <- design[["nContinuous"]]
  tb[["catFactors"]]     <- design[["nCategorical"]]
  tb[["baseRuns"]]       <- baseRuns
  tb[["centerpoints"]]   <- design[["nCenter"]]
  tb[["replications"]]   <- design[["replications"]]
  tb[["totalRuns"]]      <- (baseRuns + design[["nCenter"]]) * design[["replications"]]
  tb[["corMain"]]        <- corMain
  tb[["corInteraction"]] <- corInteraction
  if (!isPb) {
    squaredTerms <- model[["terms"]][["kind"]] == "squared"
    tb[["corSquared"]] <- max(.doeScreeningAbsCorrelation(model[["columns"]][, main, drop = FALSE], model[["columns"]][, squaredTerms, drop = FALSE]))
  }

  if (isPb) {
    projectivity <- .doeScreeningProjectivity(base)
    p <- projectivity[["projectivity"]]
    if (projectivity[["unchecked"]]) {
      tb[["projectivity"]] <- paste0("\u2265 ", p)
      tb$addFootnote(gettextf("Projectivity at least %1$s: every set of %1$s factors contains all level combinations of a full factorial, so if no more than %1$s factors are active, their main effects and interactions can all be estimated. Larger sets of factors were not checked.", p))
    } else {
      tb[["projectivity"]] <- as.character(p)
      tb$addFootnote(gettextf("Projectivity %1$s: every set of %1$s factors contains all level combinations of a full factorial, so if no more than %1$s factors are active, their main effects and interactions can all be estimated.", p))
    }
    if (!is.na(corInteraction) && corInteraction > 1 - 1e-8) {
      tb$addFootnote(gettext("Some main effects are completely aliased with two-factor interactions."))
    } else if (!is.na(corInteraction) && corInteraction > 1e-8) {
      tb$addFootnote(gettext("The main effects are partially aliased with two-factor interactions: an active interaction biases the main effects that are correlated with it, but no main effect is completely aliased with an interaction. Analyse the design with main effects only."))
    } else {
      tb$addFootnote(gettext("Main effects are uncorrelated with all two-factor interactions."))
    }
  } else {
    tb$addFootnote(gettext("Main effects are uncorrelated with all two-factor interactions and squared terms, so curvature and interactions do not bias them."))
  }
  for (note in design[["note"]])
    tb$addFootnote(note)
  tb$addFootnote(gettext("|r|: absolute correlation between the model columns of the base design in coded units."))

  if (!options[["displayDesign"]])
    tb$addFootnote(gettext("Click 'Display design' to show the design."))
  .doeWorksheetExportFootnote(tb, options, exported)
}

.doeScreeningDesignTable <- function(jaspResults, options, design) {
  if (!is.null(jaspResults[["doeScreeningDesignTable"]]) || !options[["displayDesign"]])
    return()

  title <- if (design[["type"]] == "plackettBurman") gettext("Plackett-Burman Design") else gettext("Definitive Screening Design")
  tb <- createJaspTable(title = title, position = 3L)
  factorNames   <- design[["factorNames"]]
  metadataTitle <- function(title) if (title %in% factorNames) gettextf("%s (design)", title) else title
  tb$addColumnInfo(name = "ro",  title = metadataTitle(gettext("Run Order")),      type = "integer")
  tb$addColumnInfo(name = "sro", title = metadataTitle(gettext("Standard Order")), type = "integer")
  for (j in seq_along(factorNames)) {
    type <- if (options[["codedOutput"]]) "integer" else if (design[["isContinuous"]][j]) "number" else "string"
    overtitle <- if (design[["isContinuous"]][j]) gettext("Continuous factors") else gettext("Categorical factors")
    tb$addColumnInfo(name = design[["factorKeys"]][j], title = factorNames[j], type = type, overtitle = overtitle)
  }
  if ("Replication" %in% colnames(design[["display"]]))
    tb$addColumnInfo(name = "Replication", title = metadataTitle(gettext("Replication")), type = "integer")
  tb$dependOn(options = c("displayDesign", "codedOutput", "runOrder", .doeScreeningBaseDependencies()))
  tb$addFootnote(gettextf("Run order randomized with seed %1$s.", design[["seed"]]))
  jaspResults[["doeScreeningDesignTable"]] <- tb
  tb$setData(design[["display"]])
}

.doeScreeningCorrelationMapPlot <- function(jaspResults, options, design) {
  if (!is.null(jaspResults[["correlationMapPlot"]]) || !options[["correlationMapPlot"]])
    return()

  isPb         <- design[["type"]] == "plackettBurman"
  nFactors     <- length(design[["factorNames"]])
  interactions <- nFactors <= 12
  squared      <- if (isPb) rep(FALSE, nFactors) else design[["isContinuous"]]
  model        <- .doeScreeningModelColumns(design[["base"]], design[["factorNames"]], squared, interactions)
  nTerms       <- ncol(model[["columns"]])
  size         <- min(1000, max(450, 120 + 13 * nTerms))

  # with more than 12 factors the interactions would make the map unreadable; the title says that they are left out
  title <- if (interactions) gettext("Correlation Map") else gettext("Correlation Map of the Main Effects (Interactions Left Out Above 12 Factors)")
  plot <- createJaspPlot(title = title, width = size + 70, height = size, position = 4L)
  plot$dependOn(options = c("correlationMapPlot", .doeScreeningDesignDependencies()))
  jaspResults[["correlationMapPlot"]] <- plot
  plot$plotObject <- .doeScreeningCorrelationMap(model, showValues = nTerms <= 16)
}

.doeScreeningCorrelationMap <- function(model, showValues) {
  terms <- model[["terms"]][["term"]]
  r     <- .doeScreeningAbsCorrelation(model[["columns"]], model[["columns"]])
  plotData <- data.frame(
    x = factor(rep(terms, each = length(terms)), levels = terms),
    y = factor(rep(terms, times = length(terms)), levels = rev(terms)),
    r = as.vector(r)
  )
  axisTextSize <- if (length(terms) > 40) 7 else if (length(terms) > 20) 10 else 14
  p <- ggplot2::ggplot(plotData, ggplot2::aes(x = x, y = y, fill = r)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.2) +
    ggplot2::scale_fill_gradient(name = "|r|", low = "white", high = "#1F78B4", limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1)) +
    ggplot2::coord_equal() +
    ggplot2::labs(x = NULL, y = NULL) +
    jaspGraphs::themeJaspRaw(legend.position = "right") +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, size = axisTextSize),
      axis.text.y = ggplot2::element_text(size = axisTextSize),
      axis.ticks  = ggplot2::element_blank(),
      axis.line   = ggplot2::element_blank(),
      legend.title = ggplot2::element_text(margin = ggplot2::margin(b = 10))
    )
  if (showValues)
    p <- p + ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", r), colour = r > 0.6), size = 3.5, show.legend = FALSE) +
      ggplot2::scale_colour_manual(values = c("FALSE" = "black", "TRUE" = "white"))
  return(p)
}

# Design selection guide ----

.doeScreeningSelectionGuideTable <- function(jaspResults, options) {
  if (!is.null(jaspResults[["designSelectionGuide"]]) || !options[["designSelectionGuide"]])
    return()

  tb <- createJaspTable(title = gettext("Design Selection Guide"), position = 1L)
  tb$addColumnInfo(name = "rank",   title = "",                             type = "string")
  tb$addColumnInfo(name = "design", title = gettext("Design"),              type = "string")
  tb$addColumnInfo(name = "reason", title = gettext("Why"),                 type = "string")
  tb$dependOn(options = c("designSelectionGuide", "responseComplexity", "experimentEnvironment", "numberOfFactors", "numberOfTwoLevelFactors"))
  jaspResults[["designSelectionGuide"]] <- tb

  nContinuous  <- options[["numberOfFactors"]]
  nCategorical <- options[["numberOfTwoLevelFactors"]]
  guide <- .doeScreeningRecommendDesign(nContinuous, nCategorical, options[["responseComplexity"]], options[["experimentEnvironment"]])
  tb$setData(guide)
  tb$addFootnote(gettextf("Recommendation for %1$s continuous and %2$s categorical factors. Screening designs suit 6 or more factors; with 2 to 5 factors a response surface design can be run directly. Use it as a starting point; the aim of the study, the budget and the process may favour another design.", nContinuous, nCategorical))
}

# Recommended design families by the number of factors, the expected complexity of the response and the environment of the
# experiment (Montgomery, 2020; Myers et al., 2016). Returns the recommendation and possible alternatives.
.doeScreeningRecommendDesign <- function(nContinuous, nCategorical, responseComplexity, environment) {
  nFactors    <- nContinuous + nCategorical
  manyFactors <- nFactors >= 6
  simulation  <- environment == "computerSimulation"
  # the limits of the definitive screening designs this worksheet creates
  dsdPossible <- nContinuous >= 4 && nContinuous <= 12 && nCategorical <= 4
  rows <- list()
  add <- function(design, reason) rows[[length(rows) + 1]] <<- c(design = design, reason = reason)

  pbReason   <- gettext("Estimates all main effects in few runs (a multiple of 4), so that the few important factors can be separated from the many unimportant ones. Interactions are not estimated; they can bias the main effects.")
  ffReason   <- gettext("Two-level fraction with 2^(k-p) runs. Main effects are clear of each other; with resolution IV also clear of two-factor interactions. Add centre points to detect curvature.")
  dsdReason  <- gettext("Three levels per factor in about 2k + 1 runs. Main effects are not biased by two-factor interactions or curvature, and squared terms of the few active factors can be estimated.")
  noDsdReason <- gettext("A definitive screening design needs 4 to 12 continuous factors and at most 4 categorical factors, so screen with a two-level design; curvature can be studied afterwards with the active factors.")
  ccdReason  <- gettext("Factorial runs plus axial and centre runs; estimates the full quadratic model with good precision. The axial runs can lie outside the factorial range, so the extreme settings must be safe.")
  bbdReason  <- gettext("Three levels per factor and no runs with all factors at their extremes at the same time, so it avoids unsafe or impossible corner settings. Needs at least 3 factors.")
  facReason  <- gettext("With few factors, the full factorial (or a resolution V fraction) estimates all main effects and two-factor interactions. Add centre points to check for curvature.")
  taguchiReason <- gettext("Crosses an orthogonal array of control factors with noise conditions and uses signal-to-noise ratios to find settings that make the response insensitive to noise.")
  lhsReason  <- gettext("Space-filling design for deterministic simulations: every factor is spread evenly over its range without repeating a coordinate, which suits non-linear responses fitted with a Gaussian process (kriging) model. A simulator gives the same result for the same settings, so replicated runs, centre points and randomization are not needed.")
  sequenceReason <- gettext("Screen first, then build a response surface design with the few active factors.")
  lhsAfterReason <- gettext("If the response is highly non-linear and runs are cheap, a space-filling design with more runs describes it better than a quadratic model.")
  screeningDesign <- function() {
    if (dsdPossible) add(gettext("Definitive screening design"), dsdReason) else add(gettext("Plackett-Burman design"), noDsdReason)
  }

  if (environment == "physicalHighNoise") {
    add(gettext("Taguchi orthogonal array (robust parameter design)"), taguchiReason)
    if (manyFactors)
      add(gettext("Plackett-Burman or fractional factorial first"), gettext("With many control factors, screening first reduces the size of the robust design."))
  } else if (simulation) {
    if (manyFactors && responseComplexity != "highlyNonlinear") {
      if (responseComplexity == "linear") add(gettext("Plackett-Burman design"), pbReason) else screeningDesign()
      add(gettext("Latin hypercube (space-filling) design on the active inputs"), lhsReason)
    } else {
      add(gettext("Latin hypercube (space-filling) design"), lhsReason)
      if (manyFactors) {
        add(if (dsdPossible) gettext("Definitive screening design first") else gettext("Plackett-Burman design first"),
            gettext("With many inputs, a screening run of the simulator first removes the inactive inputs, so that fewer runs are needed to fill the space."))
      } else if (responseComplexity == "linear") {
        add(gettext("Full factorial design"), gettext("With few inputs and a mainly linear response, the corners of the region estimate all main effects and interactions. A simulator needs no replicated or centre runs."))
      } else if (responseComplexity == "curvature") {
        add(gettext("Central composite design with a single centre run"), gettext("Estimates the full quadratic model. A simulator gives the same result for the same settings, so the centre run is not replicated."))
      }
    }
  } else if (manyFactors) {
    if (responseComplexity == "linear") {
      add(gettext("Plackett-Burman design"), pbReason)
      add(gettext("Fractional factorial design (resolution III or IV)"), ffReason)
    } else {
      screeningDesign()
      add(if (environment == "physicalUnsafeExtremes") gettext("Box-Behnken design on the active factors") else gettext("Central composite design on the active factors"), sequenceReason)
      if (responseComplexity == "highlyNonlinear")
        add(gettext("Latin hypercube (space-filling) design"), lhsAfterReason)
    }
  } else {
    if (responseComplexity == "linear") {
      add(gettext("Full or fractional factorial design with centre points"), facReason)
    } else {
      if (environment == "physicalUnsafeExtremes") {
        if (nFactors >= 3) {
          add(gettext("Box-Behnken design"), bbdReason)
        } else {
          add(gettext("Face-centred central composite design"), gettext("Box-Behnken designs need at least 3 factors. A face-centred design keeps all runs within the factor ranges, but still has runs at the corners; check that they are safe."))
        }
      } else {
        add(gettext("Central composite design"), ccdReason)
        if (nFactors >= 3)
          add(gettext("Box-Behnken design"), bbdReason)
      }
      if (responseComplexity == "highlyNonlinear")
        add(gettext("Latin hypercube (space-filling) design"), lhsAfterReason)
    }
  }

  guide <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
  guide <- cbind(rank = c(gettext("Recommended"), rep(gettext("Alternative / next step"), nrow(guide) - 1)), guide)
  return(guide)
}
