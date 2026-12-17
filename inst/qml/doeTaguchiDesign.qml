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
	info:		qsTr("A Taguchi design is a robust parameter design: the control factors are assigned to the columns of an orthogonal array (the inner array), and every run is measured several times, either as replicates or under the conditions of an outer array of noise factors. The settings of the control factors that make the response least sensitive to the noise are then found with the signal-to-noise ratios in 'Analyse Taguchi Design'. This worksheet lists the runs with empty response columns Y1, Y2, ... in which the measurements of each run are entered.")
	infoBottom:	"## " + qsTr("Orthogonal arrays") + "\n"
				+ qsTr("In an orthogonal array every pair of columns contains each combination of levels equally often, so the main effects of the factors in the columns can be estimated independently of each other.") + "\n\n"
				+ "- **L4, L8, L16**: " + qsTr("two-level arrays with 3, 7 and 15 columns. The columns are numbered as in the standard Taguchi arrays: column j is the product of the basic columns given by the binary digits of j, so the interaction of the factors in columns 1 and 2 is in column 3, that of columns 1 and 4 in column 5, and so on. The usual interaction tables (linear graphs) therefore apply, and the design summary lists the two-factor interactions that are confounded with the main effect of another factor (it does not list two-factor interactions that are confounded with each other). To keep interactions clear, leave their columns free: e.g. three factors in columns 1, 2 and 4 of L8 give a full factorial.") + "\n"
				+ "- **L12**: " + qsTr("two-level array with 11 columns (a Plackett-Burman design). Two-factor interactions are spread over all columns, so use it for main effects only.") + "\n"
				+ "- **L9, L27**: " + qsTr("three-level arrays with 4 and 13 columns.") + "\n"
				+ "- **L18**: " + qsTr("mixed array with one two-level column (column 1) and seven three-level columns, so the factor in column 1 has two levels. As in the standard L18 array, the interaction of the factors in columns 1 and 2 is orthogonal to the other columns, so it can be estimated separately from their main effects.") + "\n"
				+ "- **L25**: " + qsTr("five-level array with 6 columns.") + "\n\n"
				+ qsTr("The arrays are generated with the R package DoE.base. Apart from L4, L8, L16 and the first two columns of L18, the columns are in the order of DoE.base. These arrays have the same properties as the published Taguchi arrays (every pair of columns is balanced), but their columns and level numbers can be arranged differently, so do not use published interaction tables for them.") + "\n\n"
				+ "---\n"
				+ "## " + qsTr("References") + "\n"
				+ "- Montgomery, D. C. (2020). *Design and analysis of experiments* (10th ed.). Wiley." + "\n"
				+ "- Myers, R. H., Montgomery, D. C., & Anderson-Cook, C. M. (2016). *Response surface methodology: Process and product optimization using designed experiments* (4th ed.). Wiley." + "\n"
				+ "- Phadke, M. S. (1989). *Quality engineering using robust design*. Prentice Hall." + "\n"
				+ "- Taguchi, G. (1987). *System of experimental design: Engineering methods to optimize quality and minimize cost*. Unipub Kraus International Publications." + "\n"
				+ "\n---\n"
				+ "## " + qsTr("R Packages") + "\n"
				+ "- DoE.base\n"

	// number of columns and maximum number of levels of each array
	property var arrayColumns:	({ "L4": 3, "L8": 7, "L9": 4, "L12": 11, "L16": 15, "L18": 8, "L25": 6, "L27": 13 })
	property var arrayLevels:	({ "L4": 2, "L8": 2, "L9": 3, "L12": 2, "L16": 2, "L18": 3, "L25": 5, "L27": 3 })

	Common.ShowAndExportDesign {}

	Group
	{
		// one column: the labels of the orthogonal arrays are too wide for a second column next to them
		columns: 1

		Group
		{
			DropDown
			{
				id:						taguchiArray
				name:					"taguchiArray"
				label:					qsTr("Orthogonal array")
				info:					qsTr("The orthogonal array to which the control factors are assigned (the inner array). The number gives the runs; the array must have at least as many columns as there are control factors. See the section on orthogonal arrays below.")
				indexDefaultValue:		1
				values: [
					{ label: qsTr("L4 (3 two-level columns)"),							value: "L4"},
					{ label: qsTr("L8 (7 two-level columns)"),							value: "L8"},
					{ label: qsTr("L9 (4 three-level columns)"),						value: "L9"},
					{ label: qsTr("L12 (11 two-level columns)"),						value: "L12"},
					{ label: qsTr("L16 (15 two-level columns)"),						value: "L16"},
					{ label: qsTr("L18 (1 two-level and 7 three-level columns)"),		value: "L18"},
					{ label: qsTr("L25 (6 five-level columns)"),						value: "L25"},
					{ label: qsTr("L27 (13 three-level columns)"),						value: "L27"}
				]
			}

			IntegerField
			{
				id:						numberOfFactors
				name:					"numberOfFactors"
				label:					qsTr("Number of control factors")
				info:					qsTr("The number of control factors. The array must have at least this many columns.")
				defaultValue:			3
				min:					2
				max:					form.arrayColumns[taguchiArray.currentValue] !== undefined ? form.arrayColumns[taguchiArray.currentValue] : 15
				property int intValue:	defaultValue
				onValueChanged:			{ intValue = value !== "" ? value : 0 }
			}
		}

		RadioButtonGroup
		{
			id:							outerArrayType
			name:						"outerArrayType"
			title:						qsTr("Measurements per run")
			info:						qsTr("How each run of the inner array is measured. Every measurement gets its own response column Y1, Y2, ...")

			RadioButton
			{
				value:					"replicates"
				label:					qsTr("Replicates")
				info:					qsTr("Measure each run several times under the noise that occurs naturally.")
				checked:				true

				IntegerField
				{
					name:				"numberOfNoiseReplicates"
					label:				qsTr("Number of replicates")
					info:				qsTr("The number of measurements of each run. Nominal-the-best signal-to-noise ratios need at least two.")
					defaultValue:		2
					min:				1
					max:				50
				}
			}

			RadioButton
			{
				id:						noiseArray
				value:					"noiseArray"
				label:					qsTr("Outer array of noise factors")
				info:					qsTr("Measure each run under every condition of an outer array of noise factors, i.e. factors that vary in production or use but are controlled in the experiment (a crossed inner and outer array).")

				IntegerField
				{
					id:					numberOfNoiseFactors
					name:				"numberOfNoiseFactors"
					label:				qsTr("Number of noise factors")
					info:				qsTr("The number of noise factors in the outer array.")
					defaultValue:		2
					min:				1
					max:				4
					property int intValue:	defaultValue
					onValueChanged:		{ intValue = value !== "" ? value : 0 }
				}

				IntegerField
				{
					id:					numberOfNoiseLevels
					name:				"numberOfNoiseLevels"
					label:				qsTr("Levels per noise factor")
					info:				qsTr("The number of levels of every noise factor.")
					defaultValue:		2
					min:				2
					max:				3
				}

				DropDown
				{
					name:				"noiseArrayDesign"
					label:				qsTr("Outer array")
					info:				qsTr("How the noise conditions are combined. The orthogonal array is the smallest orthogonal array of DoE.base that holds the noise factors, e.g. L4 for three two-level noise factors (a full factorial when there is no smaller array). The full factorial uses every combination of the noise levels.")
					values: [
						{ label: qsTr("Orthogonal array"),	value: "orthogonalArray"},
						{ label: qsTr("Full factorial"),	value: "fullFactorial"}
					]
				}
			}
		}
	}

	TableView
	{
		id:						factors
		infoLabel:				qsTr("Control factors")
		info:					qsTr("Set the name of each control factor, the column of the array it is assigned to, and the label of each level, e.g. the factor settings. By default the factors are assigned to columns 1, 2, 3, ... Level 1 is the first level of the column in the array, level 2 the second, etc. In L18 only column 1 has two levels; the third level of a factor in that column is not used.")

		implicitWidth:			form.implicitWidth
		implicitHeight:			140 * preferencesModel.uiScale // about 3 rows

		modelType:				JASP.Simple
		isFirstColEditable:		true

		initialRowCount:		numberOfFactors.intValue
		initialColumnCount:		2 + form.arrayLevels[taguchiArray.currentValue]
		rowCount:				numberOfFactors.intValue
		columnCount:			2 + form.arrayLevels[taguchiArray.currentValue]

		name:					"factors"
		cornerText:				qsTr("Factor")
		itemType:				JASP.String

		function getColHeaderText(headerText, colIndex)
		{
			if (colIndex === 0)
				return qsTr("Name");
			if (colIndex === 1)
				return qsTr("Column");
			return qsTr("Level %1").arg(colIndex - 1);
		}
		function getRowHeaderText(headerText, rowIndex)		{ return String(rowIndex + 1); }
		function getDefaultValue(columnIndex, rowIndex)
		{
			if (columnIndex === 0)
				return String.fromCharCode(65 + rowIndex);
			if (columnIndex === 1)
				return String(rowIndex + 1);
			// also a label for the third level of the two-level column 1 of L18: it is not used there, but an empty cell
			// would stay empty when another array or column is chosen for the factor
			return String(columnIndex - 1);
		}
	}

	TableView
	{
		id:						noiseFactors
		visible:				noiseArray.checked
		infoLabel:				qsTr("Noise factors")
		info:					qsTr("Set the names of the noise factors and the label of each level. Only used for an outer array of noise factors.")

		implicitWidth:			form.implicitWidth
		implicitHeight:			110 * preferencesModel.uiScale

		modelType:				JASP.Simple
		isFirstColEditable:		true

		initialRowCount:		numberOfNoiseFactors.intValue
		initialColumnCount:		1 + parseInt(numberOfNoiseLevels.value)
		rowCount:				numberOfNoiseFactors.intValue
		columnCount:			1 + parseInt(numberOfNoiseLevels.value)

		name:					"noiseFactors"
		cornerText:				qsTr("Noise factor")
		itemType:				JASP.String

		function getColHeaderText(headerText, colIndex)		{ return colIndex === 0 ? qsTr("Name") : qsTr("Level %1").arg(colIndex); }
		function getRowHeaderText(headerText, rowIndex)		{ return String(rowIndex + 1); }
		function getDefaultValue(columnIndex, rowIndex)		{ return columnIndex === 0 ? "N" + String(rowIndex + 1) : String(columnIndex); }
	}

	Group
	{
		SetSeed { info: qsTr("Set a seed to reproduce a certain random run order. Without it, a seed is drawn when the analysis is created and saved with it, so the run order stays the same when the file is reopened. The seed used is shown below the design table.") }
		// Seed drawn once when the form is created; stored in the options (and the .jasp file) so the run order survives reopening
		IntegerField { name: "randomSeed"; defaultValue: Math.floor(Math.random() * 999999) + 1; min: 1; max: 999999; visible: false }
	}
}
