// Copyright (C) 2013-2026 University of Amsterdam
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU Affero General Public License as
// published by the Free Software Foundation, either version 3 of the
// License, or (at your option) any later version.
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU Affero General Public License for more details.
// You should have received a copy of the GNU Affero General Public
// License along with this program.  If not, see
// <http://www.gnu.org/licenses/>.
//

import QtQuick
import QtQuick.Layouts
import JASP.Controls
import JASP

Form
{
	id: form
	columns: 1
	info: qsTr("A space-filling design spreads a given number of runs evenly over the whole range of every factor. It is the design of choice for computer experiments, in which a deterministic simulation (for example a finite element, flow or process simulation) replaces the physical experiment, and for any study in which the response is expected to be strongly non-linear. This analysis creates a Latin hypercube design: the range of every factor is split into as many intervals of equal width as there are runs, and every interval of every factor contains exactly one run. The design can be displayed, checked with space-filling criteria and a plot, and saved as a worksheet. The results of the runs are typically analysed with a Kriging (Gaussian process) model.")
	infoBottom: "## " + qsTr("Background") + "\n"
				+ "### " + qsTr("Latin hypercube designs") + "\n"
				+ qsTr("A Latin hypercube design with *N* runs and *k* factors is built in the unit cube [0, 1]<sup>*k*</sup>. For every factor *j*, the runs get a random permutation π<sub>1j</sub>, ..., π<sub>Nj</sub> of the numbers 1, ..., *N*, and run *i* is placed at") + "\n\n"
				+ "*x<sub>ij</sub> = (π<sub>ij</sub> − U<sub>ij</sub>) / N*,\n\n"
				+ qsTr("with *U<sub>ij</sub>* uniformly distributed between 0 and 1 (random position within the interval) or *U<sub>ij</sub>* = 0.5 (interval midpoint). So every factor has exactly one run in each of its *N* intervals of width 1/*N*: projected onto any single factor, the runs are spread evenly, and no two runs share a level. A factor that turns out to have no effect therefore does not waste runs, as it does with replicated levels in a factorial design. The values *x* on the unit interval are converted to the factor units with low + *x* × (high − low).") + "\n\n"
				+ qsTr("A random Latin hypercube can still leave runs close together or factors correlated, for example when the runs lie near the diagonal. A *maximin* Latin hypercube maximises the smallest distance between any two runs, so that no two runs are close to each other and the runs are spread over the whole region, not only along every axis.") + "\n\n"
				+ "### " + qsTr("Why no replication, randomisation or blocking") + "\n"
				+ qsTr("A deterministic simulation gives exactly the same result every time it is run with the same input. Replicating a run therefore gives no information about experimental error, randomising the run order protects against nothing because there is no drift or time effect, and blocking has no nuisance variation to remove. All runs are better spent on new factor settings. The run order in the worksheet is only the order in which the runs were generated.") + "\n\n"
				+ "### " + qsTr("When to use a space-filling design") + "\n"
				+ "- " + qsTr("Use a space-filling design for computer experiments, for responses that are expected to be strongly non-linear or to have several optima, and when the model is fitted with a flexible surrogate such as Kriging rather than a low-order polynomial.") + "\n"
				+ "- " + qsTr("Use a classical design (factorial, central composite, Box-Behnken) for physical experiments with random error, where replication, randomisation and blocking matter, and when a first- or second-order polynomial model is expected to be adequate.") + "\n"
				+ "- " + qsTr("A common rule of thumb for a first computer experiment is about 10 runs per factor (Loeppky, Sacks, & Welch, 2009).") + "\n\n"
				+ "---\n"
				+ "## " + qsTr("References") + "\n"
				+ "- Johnson, M. E., Moore, L. M., & Ylvisaker, D. (1990). Minimax and maximin distance designs. *Journal of Statistical Planning and Inference, 26*, 131-148." + "\n"
				+ "- Loeppky, J. L., Sacks, J., & Welch, W. J. (2009). Choosing the sample size of a computer experiment: A practical guide. *Technometrics, 51*(4), 366-376." + "\n"
				+ "- McKay, M. D., Beckman, R. J., & Conover, W. J. (1979). A comparison of three methods for selecting values of input variables in the analysis of output from a computer code. *Technometrics, 21*(2), 239-245." + "\n"
				+ "- Morris, M. D., & Mitchell, T. J. (1995). Exploratory designs for computational experiments. *Journal of Statistical Planning and Inference, 43*, 381-402." + "\n"
				+ "- Sacks, J., Welch, W. J., Mitchell, T. J., & Wynn, H. P. (1989). Design and analysis of computer experiments. *Statistical Science, 4*(4), 409-423." + "\n"
				+ "- Santner, T. J., Williams, B. J., & Notz, W. I. (2018). *The Design and Analysis of Computer Experiments* (2nd ed.). Springer." + "\n"

	Group
	{
		IntegerField
		{
			id:				numberOfFactors
			name:			"numberOfFactors"
			label:			qsTr("Number of factors")
			info:			qsTr("Set the number of continuous factors (inputs) in the design.")
			defaultValue:	2
			min:			2
			max:			20
			property int intValue: defaultValue
			onValueChanged: { intValue = value !== "" ? value : 0 }
		}

		IntegerField
		{
			name:			"numberOfRuns"
			label:			qsTr("Number of runs")
			info:			qsTr("Set the number of runs N. The range of every factor is split into N intervals of equal width, each of which contains exactly one run. About 10 runs per factor is a common starting point.")
			defaultValue:	10
			min:			2
			max:			1000
		}

		TableView
		{
			id:					factorsTable
			infoLabel:			qsTr("Factors")
			info:				qsTr("Set the names and the low and high values of the factors. The low value must be smaller than the high value.")
			modelType:			JASP.Simple

			implicitWidth:		form.implicitWidth
			implicitHeight:		140 * preferencesModel.uiScale // about 3 rows

			initialRowCount:	numberOfFactors.intValue
			initialColumnCount:	3

			rowCount:			numberOfFactors.intValue
			columnCount:		3

			name:				"factors"
			cornerText:			qsTr("Factor")
			columnNames:		[qsTr("Name"), qsTr("Low"), qsTr("High")]
			isFirstColEditable:	true
			itemType:			JASP.Double
			itemTypePerColumn:	[JASP.String] // first column is string, all others are double

			function getRowHeaderText(headerText, rowIndex)	{ return String.fromCharCode(65 + rowIndex);	}
			function getDefaultValue(columnIndex, rowIndex)	{ return columnIndex === 0 ? String.fromCharCode(65 + rowIndex) : columnIndex - 1;	}

			JASPDoubleValidator			{ id: doubleValidator; decimals: 8	}
			RegularExpressionValidator	{ id: stringValidator				}
			function getValidator(columnIndex, rowIndex)	{ return columnIndex === 0 ? stringValidator : doubleValidator	}
		}
	}

	Group
	{
		columns: 2

		RadioButtonGroup
		{
			name:	"lhsType"
			title:	qsTr("Latin hypercube")
			info:	qsTr("Select how the Latin hypercube is constructed.")

			RadioButton
			{
				value:		"random"
				label:		qsTr("Random")
				info:		qsTr("A random Latin hypercube (McKay, Beckman, & Conover, 1979): every factor gets an independent random permutation of the N intervals.")
				checked:	true
			}

			RadioButton
			{
				value:		"maximin"
				label:		qsTr("Maximin")
				info:		qsTr("Start from a random Latin hypercube and increase the smallest distance between two runs (maximin criterion; Johnson, Moore, & Ylvisaker, 1990). In every iteration, the values of two runs are swapped in one factor, which keeps the design a Latin hypercube; a swap is kept if it increases the smallest distance, or keeps it and reduces the number of pairs of runs at or near that distance (the φp criterion of Morris & Mitchell, 1995). The smallest distance never gets worse than that of the random start.")

				IntegerField
				{
					name:			"maximinIterations"
					label:			qsTr("Iterations")
					info:			qsTr("Number of swaps that are tried. More iterations give a better spread, but take longer for designs with many runs.")
					defaultValue:	1000
					min:			1
					max:			100000
				}
			}
		}

		RadioButtonGroup
		{
			name:	"lhsPointPosition"
			title:	qsTr("Position within interval")
			info:	qsTr("Select where the run lies within its interval of each factor.")

			RadioButton
			{
				value:		"random"
				label:		qsTr("Random")
				info:		qsTr("A random position within the interval, as in Latin hypercube sampling.")
				checked:	true
			}

			RadioButton
			{
				value:		"midpoint"
				label:		qsTr("Interval midpoint")
				info:		qsTr("The midpoint of the interval (centred Latin hypercube). The factor levels are then the N equally spaced values (i − 0.5) / N on the unit interval [0, 1], which are easier to set.")
			}
		}

		SetSeed
		{
			info:	qsTr("Set a seed to reproduce a certain design. Without it, a seed is drawn when the analysis is created and saved with it, so the design stays the same when the file is reopened. The seed used is shown below the design summary.")
		}

		// Seed drawn once when the form is created; stored in the options (and the .jasp file) so the design survives reopening
		IntegerField
		{
			name:			"randomSeed"
			defaultValue:	Math.floor(Math.random() * 999999) + 1
			min:			1
			max:			999999
			visible:		false
		}
	}

	Group
	{
		title:	qsTr("Tables and Plots")

		CheckBox
		{
			name:		"designCriteriaTable"
			label:		qsTr("Design criteria")
			info:		qsTr("Show the smallest Euclidean distance between two runs and the largest absolute correlation between two factors, both computed with every factor scaled to the unit interval [0, 1]. A good space-filling design has a large minimum distance and correlations near 0. For a maximin design, the values of the random Latin hypercube from which the search started are shown as well.")
			checked:	true
		}

		CheckBox
		{
			id:			spaceFillingPlot
			name:		"spaceFillingPlot"
			label:		qsTr("Space-filling plot")
			info:		qsTr("Scatter plot of the runs for pairs of factors. The dashed lines are the boundaries of the N intervals of each factor, so every row and every column of the grid contains exactly one run. With more than 50 runs, only the limits of the factors are drawn, as the grid would hide the runs.")
			checked:	true

			RadioButtonGroup
			{
				name:	"spaceFillingPlotType"
				info:	qsTr("Select which pairs of factors are plotted.")

				RadioButton
				{
					value:		"allPairs"
					label:		qsTr("All pairs of factors")
					info:		qsTr("A scatter-plot matrix with one panel for every pair of factors (up to 6 factors).")
					checked:	true
				}

				RadioButton
				{
					value:		"selectedPair"
					label:		qsTr("Selected pair")
					info:		qsTr("One scatter plot of the two selected factors, given by their number in the factors table (1 for A, 2 for B, ...).")

					IntegerField
					{
						name:			"spaceFillingPlotHorizontalFactor"
						label:			qsTr("Factor on horizontal axis")
						info:			qsTr("Number of the factor on the horizontal axis.")
						defaultValue:	1
						min:			1
						// not bound to the number of factors: a value above it would block the whole form after fewer factors are set,
						// even while the plot is off; the plot itself reports a factor that is not in the design
						max:			numberOfFactors.max
					}

					IntegerField
					{
						name:			"spaceFillingPlotVerticalFactor"
						label:			qsTr("Factor on vertical axis")
						info:			qsTr("Number of the factor on the vertical axis.")
						defaultValue:	2
						min:			1
						max:			numberOfFactors.max
					}
				}
			}
		}
	}

	Group
	{
		title:		qsTr("Worksheet")
		columns:	1

		CheckBox
		{
			name:		"displayDesign"
			label:		qsTr("Display design")
			info:		qsTr("Display the design table in the output.")
			checked:	true
		}

		CheckBox
		{
			name:	"codedOutput"
			label:	qsTr("Unit interval [0, 1]")
			info:	qsTr("Show and save the factor levels on the unit interval from 0 (low) to 1 (high), instead of in the units of the factors. Note that these are not the coded levels −1 and +1 of factorial designs. Applies to the design table, the space-filling plot and the saved worksheet.")
		}

		RadioButtonGroup
		{
			name:		"runOrder"
			title:		qsTr("Sort order")
			info:		qsTr("Whether to sort the runs by run order or by standard order, in the design table and in the saved worksheet.")

			RadioButton
			{
				value:		"runOrderRandom"
				label:		qsTr("Sort by run order")
				info:		qsTr("Sort the runs in the order in which they were generated, which is random by construction. For a deterministic simulation the order in which the runs are carried out does not matter.")
				checked:	true
			}

			RadioButton
			{
				value:		"runOrderStandard"
				label:		qsTr("Sort by standard order")
				info:		qsTr("Sort the runs by increasing level of the first factor.")
			}
		}

		// Export the design to a csv
		Group
		{
			FileSelector
			{
				id:					exportDesignFile
				name:				"exportDesignFile"
				label:				qsTr("Save as:")
				info:				qsTr("Option to save the design as a .csv file with the run order, the standard order, one column per factor (with the factor names) and an empty response column. Specify a name and path for the file or use the browse option.")
				placeholderText:	qsTr("e.g. design.csv")
				filter:				"*.csv"
				save:				true
			}

			CheckBox
			{
				name:				"actualExporter"
				label:				qsTr("Export design")
				info:				qsTr("Check to save the design to the specified file.")
				Layout.leftMargin:	25 * preferencesModel.uiScale
				enabled:			exportDesignFile.value != ""
			}
		}
	}
}
