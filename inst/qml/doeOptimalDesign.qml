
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
	id: form
	columns: 1
	info: qsTr("An optimal (computer-generated) design is chosen by an algorithm from a list of candidate runs, so that a given model can be estimated well with a given number of runs. Use it when no standard design fits the problem: an unusual number of runs, a mix of continuous and discrete factors, factor combinations that cannot be run (constraints), or a special model. Specify the factors, the model that will be fitted, the number of runs and the optimality criterion. The candidate runs are all combinations of the candidate levels of the factors that satisfy the constraints; the design is found with Fedorov's exchange algorithm (R package AlgDesign). Analyse the results with 'Analyse Design'.")
	infoBottom: "## " + qsTr("Background") + "\n"
				+ qsTr("Optimality criteria are functions of the information matrix *M* = *X'X*/*n* of the design, where *X* is the model matrix and *n* the number of runs. They reward designs that estimate the model coefficients precisely or predict the response precisely.") + "\n\n"
				+ "- **" + qsTr("D-optimal") + "**: " + qsTr("maximizes the determinant of *M*, i.e. minimizes the volume of the joint confidence region of the coefficients. This is the usual choice for screening and for estimating effects, e.g. when the main question is which factors and interactions matter.") + "\n"
				+ "- **" + qsTr("A-optimal") + "**: " + qsTr("minimizes the trace of *M*<sup>-1</sup>, i.e. the average variance of the coefficient estimates. Like D, it targets the coefficients, but it ignores their covariances and depends on how the factors are coded.") + "\n"
				+ "- **" + qsTr("I-optimal") + "**: " + qsTr("minimizes the average prediction variance over the experimental region (here: over the candidate points). This is the usual choice for response surface studies, where the fitted model is used to predict the response and to find good settings. I-optimal designs put more runs in the interior of the region than D-optimal designs.") + "\n\n"
				+ qsTr("The design summary also reports the G-efficiency, which compares the largest scaled prediction variance over the candidate points with its lower bound, the number of model parameters.") + "\n\n"
				+ qsTr("The exchange algorithm starts from a random design and exchanges design points with candidate points as long as the criterion improves. As it can end in a local optimum, it is repeated from several random starts and the best design is kept. Different starts or seeds can give different designs with the same or nearly the same criterion value; optimal designs are rarely unique.") + "\n\n"
				+ "---\n"
				+ "## " + qsTr("References") + "\n"
				+ "- Fedorov, V. V. (1972). *Theory of optimal experiments*. Academic Press." + "\n"
				+ "- Montgomery, D. C. (2020). *Design and analysis of experiments* (10th ed.). Wiley." + "\n"
				+ "- Myers, R. H., Montgomery, D. C., & Anderson-Cook, C. M. (2016). *Response surface methodology: Process and product optimization using designed experiments* (4th ed.). Wiley." + "\n"
				+ "- Wheeler, R. E. (2004). *optFederov*. AlgDesign. The R project for statistical computing." + "\n"

	Common.ShowAndExportDesign {}

	Group
	{
		IntegerField
		{
			id:				numberOfContinuous
			name:			"numberOfContinuous"
			label:			qsTr("Number of continuous factors")
			info:			qsTr("Set the number of continuous factors, i.e. factors that can be set to any value between a low and a high level.")
			defaultValue:	3
			min:			0
			max:			10
			property int intValue: defaultValue
			onValueChanged: { intValue = value !== "" ? value : 0 }
		}

		IntegerField
		{
			id:				numberOfCategorical
			name:			"numberOfCategorical"
			label:			qsTr("Number of discrete factors")
			info:			qsTr("Set the number of discrete factors, i.e. factors with a fixed set of named levels.")
			defaultValue:	0
			min:			0
			max:			10
			property int intValue: defaultValue
			onValueChanged: { intValue = value !== "" ? value : 0 }
		}

		IntegerField
		{
			id:				numberOfLevels
			name:			"categoricalNoLevels"
			label:			qsTr("Maximum discrete levels")
			info:			qsTr("Set the maximum number of levels of the discrete factors. If a discrete factor has fewer levels, leave the remaining level cells empty.")
			defaultValue:	2
			min:			2
			max:			10
			enabled:		numberOfCategorical.intValue > 0
			property int intValue: defaultValue
			onValueChanged: { intValue = value !== "" ? value : 0 }
		}

		TableView
		{
			id:					continuousVariablesTable
			visible:			numberOfContinuous.intValue > 0
			infoLabel:			qsTr("Continuous factors")
			info:				qsTr("Set the name, the low and high level and the number of candidate levels of each continuous factor. The candidate levels are equally spaced from low to high; in coded units low is -1 and high is 1. Use 2 levels when the factor only needs a linear effect, and at least 3 levels for a quadratic model: squared terms are only included for factors with at least 3 candidate levels. More levels give the algorithm more choice, but make the candidate set larger.")
			modelType:			JASP.Simple

			implicitWidth:		form.implicitWidth
			implicitHeight:		140 * preferencesModel.uiScale // about 3 rows

			initialRowCount:	numberOfContinuous.intValue
			initialColumnCount:	4

			rowCount:			numberOfContinuous.intValue
			columnCount:		4

			name:				"continuousVariables"
			cornerText:			qsTr("Factor")
			columnNames:		[qsTr("Name"), qsTr("Low"), qsTr("High"), qsTr("Levels")]
			isFirstColEditable:	true
			itemType:			JASP.Double
			itemTypePerColumn:	[JASP.String] // first column is string, all others are double

			function getRowHeaderText(headerText, rowIndex)	{ return String.fromCharCode(65 + rowIndex); }
			function getDefaultValue(columnIndex, rowIndex)
			{
				switch (columnIndex)
				{
					case 0:		return String.fromCharCode(65 + rowIndex);
					case 1:		return -1;
					case 2:		return 1;
					default:	return 3;
				}
			}

			JASPDoubleValidator			{ id: doubleValidator; decimals: 3	}
			JASPDoubleValidator			{ id: levelsValidator; decimals: 0; bottom: 2; top: 21	}
			RegularExpressionValidator	{ id: stringValidator				}
			function getValidator(columnIndex, rowIndex)	{ return columnIndex === 0 ? stringValidator : (columnIndex === 3 ? levelsValidator : doubleValidator); }
		}

		TableView
		{
			id:					categoricalVariables
			visible:			numberOfCategorical.intValue > 0
			infoLabel:			qsTr("Discrete factors")
			info:				qsTr("Set the names of the discrete factors and give the values for each level. Every level is a candidate level.")

			implicitWidth:		form.implicitWidth
			implicitHeight:		140 * preferencesModel.uiScale // about 3 rows

			modelType:			JASP.Simple
			isFirstColEditable:	true

			initialRowCount:	numberOfCategorical.intValue
			initialColumnCount:	1 + numberOfLevels.intValue

			rowCount:			numberOfCategorical.intValue
			columnCount:		1 + numberOfLevels.intValue
			name:				"categoricalVariables"
			cornerText:			qsTr("Factor")
			itemType:			JASP.String

			function getColHeaderText(headerText, colIndex)	{ return colIndex === 0 ? qsTr("Name") : qsTr("Level %1").arg(colIndex); }
			function getRowHeaderText(headerText, rowIndex)	{ return String.fromCharCode(65 + rowIndex + numberOfContinuous.intValue); }
			function getDefaultValue(columnIndex, rowIndex)	{ return String.fromCharCode(columnIndex === 0 ? 65 + rowIndex + numberOfContinuous.intValue : 97 + columnIndex - 1); }
		}
	}

	Group
	{
		columns: 2

		RadioButtonGroup
		{
			name:		"modelOrder"
			title:		qsTr("Model")
			info:		qsTr("The model that will be fitted to the results. The design is optimized for this model, so choose the most complex model you expect to need.")

			RadioButton
			{
				value:		"linear"
				label:		qsTr("Linear")
				info:		qsTr("Intercept and main effects.")
			}

			RadioButton
			{
				value:		"interactions"
				label:		qsTr("Linear + two-factor interactions")
				info:		qsTr("Intercept, main effects and all two-factor interactions.")
			}

			RadioButton
			{
				value:		"quadratic"
				label:		qsTr("Quadratic")
				info:		qsTr("Full second-order model: intercept, main effects, all two-factor interactions and the squared terms of the continuous factors with at least 3 candidate levels.")
				checked:	true
			}
		}

		RadioButtonGroup
		{
			name:		"optimalityCriterion"
			title:		qsTr("Optimality criterion")
			info:		qsTr("The criterion that the design optimizes. See the background section below.")

			RadioButton
			{
				value:		"dOptimal"
				label:		qsTr("D-optimal")
				info:		qsTr("Precise estimates of the model coefficients (smallest joint confidence region). Recommended for screening and for estimating effects.")
				checked:	true
			}

			RadioButton
			{
				value:		"aOptimal"
				label:		qsTr("A-optimal")
				info:		qsTr("Smallest average variance of the coefficient estimates.")
			}

			RadioButton
			{
				value:		"iOptimal"
				label:		qsTr("I-optimal")
				info:		qsTr("Smallest average prediction variance over the candidate points. Recommended when the model will be used for prediction and optimization, e.g. in response surface studies.")
			}
		}

		IntegerField
		{
			name:			"numberOfRuns"
			label:			qsTr("Number of runs")
			info:			qsTr("The number of runs of the design. It must be at least the number of model parameters (shown in the design summary); a few more runs allow the error variance and lack of fit to be estimated.")
			defaultValue:	15
			min:			1
			max:			1000
		}

		CheckBox
		{
			name:			"allowRepeatedRuns"
			label:			qsTr("Allow repeated runs")
			info:			qsTr("Allow a candidate point to occur more than once in the design. Repeated runs estimate the pure error, and an optimal design often repeats some points instead of using poorer ones. Without repeated runs, the number of runs cannot exceed the number of candidate points.")
			checked:		true
		}
	}

	TextField
	{
		name:				"candidateConstraints"
		label:				qsTr("Constraints")
		info:				qsTr("Linear constraints that remove candidate points that cannot or should not be run. Write each constraint as a linear combination of continuous factor names (as entered in the factor table) compared with a number, e.g. 'A + B <= 1.5' or '2*A - C >= 0', and separate several constraints with a semicolon. Constraints use the units of the factor table (low and high levels) and can use <=, >=, < and >. Leave empty for no constraints.")
		placeholderText:	qsTr("e.g. A + B <= 1.5; 2*A - C >= 0")
		fieldWidth:			300 * preferencesModel.uiScale
	}

	Section
	{
		title: qsTr("Advanced Options")

		IntegerField
		{
			name:			"optimizationRepeats"
			label:			qsTr("Random starts")
			info:			qsTr("The number of times the exchange algorithm is started from a random design; the best design is kept. More starts make it more likely to find the best design, but take longer; very large searches are refused.")
			defaultValue:	10
			min:			1
			max:			50
		}

		SetSeed { info: qsTr("Set a seed to reproduce the random starts and the run order. Without it, a seed is drawn when the analysis is created and saved with it, so the design stays the same when the file is reopened. The seed used is shown below the design summary.") }
		// Seed drawn once when the form is created; stored in the options (and the .jasp file) so the design survives reopening
		IntegerField { name: "randomSeed"; defaultValue: Math.floor(Math.random() * 999999) + 1; min: 1; max: 999999; visible: false }
	}
}
