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

import "./common"	as Common

Form
{
	id:			form
	columns:	1
	info:		qsTr("Create a screening design worksheet to identify the most influential factors from a large set with relatively few runs. Plackett-Burman designs screen two-level factors; definitive screening designs use three levels and can also detect curvature.") + "\n\n"
				+ qsTr("Which design fits depends on the number of factors, the expected shape of the response and where the experiment runs:") + "\n"
				+ "- " + qsTr("Many factors (about 6 to 20 or more) and a mainly linear response: screen with a fractional factorial or Plackett-Burman design.") + "\n"
				+ "- " + qsTr("Many factors and possible curvature: screen with a definitive screening design.") + "\n"
				+ "- " + qsTr("Few factors (2 to 5) with curvature and an optimum to find: a central composite design if the extreme settings are safe, a Box-Behnken design if runs with all factors at their extremes must be avoided (see Create Response Surface Worksheet).") + "\n"
				+ "- " + qsTr("A process that must be insensitive to strong noise: a Taguchi orthogonal array (robust parameter design).") + "\n"
				+ "- " + qsTr("A computer simulation with a highly non-linear response: a space-filling Latin hypercube design.") + "\n\n"
				+ qsTr("Check 'Design selection guide' to get this recommendation for the entered number of factors.")
	infoBottom:	"## " + qsTr("Background") + "\n"
				+ "### " + qsTr("Plackett-Burman designs") + "\n"
				+ qsTr("Plackett-Burman designs are two-level designs whose number of runs N is a multiple of 4. They estimate up to N − 1 main effects, and all main effects are uncorrelated (orthogonal): the regression coefficient of a factor in coded units is the sum of x·y over the runs divided by N, where x is the coded level (−1 or +1) and y the response; the effect (the change from the low to the high level) is twice that. In most of these designs, for example with 12, 20 or 24 runs, a two-factor interaction is not completely aliased with a single main effect but partially aliased with several of them (in the 12-run design with a weight of ±1/3), and every set of three factors contains a full 2³ factorial (projectivity 3): if at most three factors turn out to be active, their interactions can still be estimated from the same runs. This does not hold for every combination of runs and factors; with 16 runs and 15 factors or 40 runs and 39 factors, for example, some main effects are completely aliased with two-factor interactions. The design summary reports the aliasing and the projectivity of the chosen design.") + "\n\n"
				+ "### " + qsTr("Definitive screening designs") + "\n"
				+ qsTr("A definitive screening design uses three levels (−1, 0, +1) per factor. It consists of pairs of runs that are mirror images of each other (every non-zero setting changes sign) and a centre run. In each pair one factor is at its centre. Because of this fold-over structure, the main effects are uncorrelated with all two-factor interactions and squared terms, and the squared terms can be estimated. With k factors and k even, the design has 2k + 1 runs (9 runs for 4 factors, 13 runs for 6 factors).") + "\n\n"
				+ "### " + qsTr("Comparison of screening strategies") + "\n"
				+ "- **" + qsTr("Fractional factorial (2<sup>k−p</sup>)") + "**: " + qsTr("the number of runs is a power of 2, two levels per factor, effects are either uncorrelated or completely aliased; centre points are needed to detect curvature (Create Factorial Worksheet).") + "\n"
				+ "- **" + qsTr("Plackett-Burman") + "**: " + qsTr("the number of runs is a multiple of 4 (12, 16, 20, 24, ...), two levels, main effects only; main effects are usually partially aliased with two-factor interactions.") + "\n"
				+ "- **" + qsTr("Definitive screening") + "**: " + qsTr("about 2k + 1 runs, three levels; main effects are not aliased with two-factor interactions and squared terms are estimable.") + "\n"
				+ "- **" + qsTr("Optimal designs (D-, A-, I-optimal)") + "**: " + qsTr("a computer search selects the runs for a given model (linear, with interactions or quadratic) and number of runs from a list of candidate runs, which also allows constrained factor regions.") + "\n\n"
				+ "### " + qsTr("Analysing the experiment") + "\n"
				+ qsTr("Export the worksheet, add the measured responses and analyse them with Analyse Design:") + "\n"
				+ "- " + qsTr("Plackett-Burman design: design type 'Factorial design' with main effects only (highest order interaction term 1). Do not add interactions: they are partially aliased with the main effects.") + "\n"
				+ "- " + qsTr("Definitive screening design: design type 'Response surface design' with the linear and squared terms, then remove the terms that are not significant by backward elimination based on p-values. Two-factor interactions of the few active factors can be added afterwards.") + "\n\n"
				+ "---\n"
				+ "## " + qsTr("References") + "\n"
				+ "- Jones, B., & Nachtsheim, C. J. (2011). A class of three-level designs for definitive screening in the presence of second-order effects. *Journal of Quality Technology, 43*(1), 1-15." + "\n"
				+ "- Jones, B., & Nachtsheim, C. J. (2013). Definitive screening designs with added two-level categorical factors. *Journal of Quality Technology, 45*(2), 121-129." + "\n"
				+ "- Montgomery, D. C. (2019). *Design and analysis of experiments* (10th ed.). Wiley." + "\n"
				+ "- Myers, R. H., Montgomery, D. C., & Anderson-Cook, C. M. (2016). *Response surface methodology: Process and product optimization using designed experiments* (4th ed.). Wiley." + "\n"
				+ "- Plackett, R. L., & Burman, J. P. (1946). The design of optimum multifactorial experiments. *Biometrika, 33*(4), 305-325." + "\n"

	function factorLabel(index)
	{
		return index < 26 ? String.fromCharCode(65 + index) : "X" + (index + 1)
	}

	Common.ShowAndExportDesign {}

	RadioButtonGroup
	{
		id:			screeningDesignType
		name:		"screeningDesignType"
		title:		qsTr("Design type")
		info:		qsTr("Type of screening design: Plackett-Burman (two-level) or definitive screening (three-level).")

		RadioButton
		{
			id:			plackettBurman
			name:		"plackettBurman"
			label:		qsTr("Plackett-Burman design")
			info:		qsTr("Two-level design whose number of runs is a multiple of 4; estimates the main effects of up to one factor fewer than the number of runs. Run sizes that are a power of two (16 and 32) use non-regular designs (Box and Tyssedal for 16 runs, a cyclic design for 32 runs) instead of the regular fractional factorial; with up to 14 factors in 16 runs, no main effect is then completely aliased with a two-factor interaction. The regular fractions are available in Create Factorial Worksheet. The design summary shows how strongly the main effects of the chosen design are aliased with two-factor interactions.")
			checked:	true
		}

		RadioButton
		{
			id:			definitiveScreening
			name:		"definitiveScreening"
			label:		qsTr("Definitive screening design")
			info:		qsTr("Three-level design with 4 to 12 continuous factors and 2k + 1 runs for an even number of factors k. For an odd number of factors, the design for one factor more is used without its last column, giving 2k + 3 runs, so that all main effects stay uncorrelated. Up to 4 two-level categorical factors can be added (Jones & Nachtsheim, 2013).")
		}
	}

	Group
	{
		title:		qsTr("Factors")

		IntegerField
		{
			id:				numberOfFactors
			name:			"numberOfFactors"
			label:			qsTr("Number of continuous factors")
			info:			qsTr("Number of continuous factors. In a Plackett-Burman design they have two levels; in a definitive screening design three levels (low, centre and high), from 4 to 12 factors.")
			defaultValue:	6
			min:			definitiveScreening.checked ? 4 : 0
			max:			definitiveScreening.checked ? 12 : Math.max(0, 47 - numberOfTwoLevelFactors.intValue)
			property int intValue: defaultValue
			onValueChanged:	{ intValue = value !== "" ? value : 0 }
		}

		IntegerField
		{
			id:				numberOfTwoLevelFactors
			name:			"numberOfTwoLevelFactors"
			label:			qsTr("Number of categorical factors (two levels)")
			info:			qsTr("Number of categorical factors with two levels, such as two suppliers or two machine types. A definitive screening design takes up to 4 of them. Centre points cannot be added when there are categorical factors.")
			defaultValue:	0
			min:			0
			max:			definitiveScreening.checked ? 4 : Math.max(0, 47 - numberOfFactors.intValue)
			property int intValue: defaultValue
			onValueChanged:	{ intValue = value !== "" ? value : 0 }
		}

		DropDown
		{
			id:				plackettBurmanRuns
			name:			"plackettBurmanRuns"
			label:			qsTr("Number of runs")
			info:			qsTr("Number of runs of the Plackett-Burman design: a multiple of 4 from 12 to 48 that is larger than the number of factors. Only the run sizes that fit the number of factors are offered. More runs than factors leave degrees of freedom to estimate the error.")
			enabled:		plackettBurman.checked
			values:
			{
				var nFactors = numberOfFactors.intValue + numberOfTwoLevelFactors.intValue
				var runs = []
				for (var n = 12; n <= 48; n += 4)
					if (n > nFactors)
						runs.push(String(n))
				return runs
			}
		}
	}

	Group
	{
		title:		qsTr("Additional Runs")

		IntegerField
		{
			name:			"centerpoints"
			label:			definitiveScreening.checked ? qsTr("Additional centre points") : qsTr("Centre points")
			info:			qsTr("Number of centre runs added to each replicate (all continuous factors halfway between their low and high level). In a Plackett-Burman design they allow a test for curvature; a definitive screening design already has one centre run, and additional ones estimate the pure error. Not available with categorical factors.")
			defaultValue:	0
			min:			0
			max:			20
			enabled:		numberOfTwoLevelFactors.intValue == 0
		}

		IntegerField
		{
			name:			"replications"
			label:			qsTr("Replications")
			info:			qsTr("Number of replications of the whole design. Each replicate is randomized separately.")
			defaultValue:	1
			min:			1
			max:			8
		}

		SetSeed { info: qsTr("Set a seed to reproduce a certain random order. Without it, a seed is drawn when the analysis is created and saved with it, so the run order stays the same when the file is reopened. The seed used is shown below the design table.") }
		// Seed drawn once when the form is created; stored in the options (and the .jasp file) so the run order survives reopening
		IntegerField { name: "randomSeed"; defaultValue: Math.floor(Math.random() * 999999) + 1; min: 1; max: 999999; visible: false }
	}

	TableView
	{
		id:					continuousFactors
		infoLabel:			qsTr("Continuous factors")
		info:				qsTr("Set the names and the low and high levels of the continuous factors. The centre level is halfway between them.")
		visible:			numberOfFactors.intValue > 0
		modelType:			JASP.Simple

		implicitWidth:		form.implicitWidth
		implicitHeight:		140 * preferencesModel.uiScale // about 3 rows

		initialRowCount:	numberOfFactors.intValue
		initialColumnCount:	3
		rowCount:			numberOfFactors.intValue
		columnCount:		3

		name:				"continuousFactors"
		cornerText:			qsTr("Factor")
		columnNames:		[qsTr("Name"), qsTr("Low"), qsTr("High")]
		isFirstColEditable:	true
		itemType:			JASP.Double
		itemTypePerColumn:	[JASP.String] // first column is string, all others are double

		function getRowHeaderText(headerText, rowIndex)	{ return String(rowIndex + 1) }
		function getDefaultValue(columnIndex, rowIndex)	{ return columnIndex === 0 ? form.factorLabel(rowIndex) : 2 * columnIndex - 3 }

		JASPDoubleValidator			{ id: doubleValidator; decimals: 3	}
		RegularExpressionValidator	{ id: stringValidator				}
		function getValidator(columnIndex, rowIndex)	{ return columnIndex === 0 ? stringValidator : doubleValidator }
	}

	TableView
	{
		id:					categoricalFactors
		infoLabel:			qsTr("Categorical factors")
		info:				qsTr("Set the names and the two levels of the categorical factors. Level 1 is coded −1, level 2 is coded +1.")
		visible:			numberOfTwoLevelFactors.intValue > 0
		modelType:			JASP.Simple

		implicitWidth:		form.implicitWidth
		implicitHeight:		140 * preferencesModel.uiScale // about 3 rows

		initialRowCount:	numberOfTwoLevelFactors.intValue
		initialColumnCount:	3
		rowCount:			numberOfTwoLevelFactors.intValue
		columnCount:		3

		name:				"categoricalFactors"
		cornerText:			qsTr("Factor")
		columnNames:		[qsTr("Name"), qsTr("Level 1"), qsTr("Level 2")]
		isFirstColEditable:	true
		itemType:			JASP.String

		function getRowHeaderText(headerText, rowIndex)	{ return String(numberOfFactors.intValue + rowIndex + 1) }
		function getDefaultValue(columnIndex, rowIndex)	{ return columnIndex === 0 ? form.factorLabel(numberOfFactors.intValue + rowIndex) : String.fromCharCode(96 + columnIndex) }
	}

	Group
	{
		title:		qsTr("Output")

		CheckBox
		{
			name:		"correlationMapPlot"
			label:		qsTr("Correlation map")
			info:		qsTr("Heat map of the absolute correlations between the columns of the main effects, the two-factor interactions and (for definitive screening designs) the squared terms, in coded units of the base design. A value of 0 means two effects are estimated independently, a value of 1 that they are completely aliased. For more than 12 factors only the main effects are shown.")
		}

		CheckBox
		{
			name:		"designSelectionGuide"
			label:		qsTr("Design selection guide")
			info:		qsTr("Show a table that recommends a design family for the entered number of factors (continuous and categorical together), the expected shape of the response and the environment of the experiment.")

			DropDown
			{
				name:		"responseComplexity"
				label:		qsTr("Expected response")
				info:		qsTr("The expected relation between the factors and the response: mainly linear (main effects, perhaps some interactions), with curvature and an optimum inside the region, or highly non-linear.")
				values:
				[
					{ label: qsTr("Mainly linear"),			value: "linear"				},
					{ label: qsTr("Curvature (quadratic)"),	value: "curvature"			},
					{ label: qsTr("Highly non-linear"),		value: "highlyNonlinear"	}
				]
			}

			DropDown
			{
				name:		"experimentEnvironment"
				label:		qsTr("Environment")
				info:		qsTr("Where the experiment runs: physical experiments in which the extreme factor settings are safe, physical experiments in which runs with all factors at their extremes must be avoided, physical experiments with strong noise where the process must be made robust, or deterministic computer simulations.")
				values:
				[
					{ label: qsTr("Physical, extreme settings safe"),			value: "physicalSafeExtremes"	},
					{ label: qsTr("Physical, extreme combinations unsafe"),	value: "physicalUnsafeExtremes"	},
					{ label: qsTr("Physical, strong noise (robustness)"),		value: "physicalHighNoise"		},
					{ label: qsTr("Computer simulation"),						value: "computerSimulation"		}
				]
			}
		}
	}
}
