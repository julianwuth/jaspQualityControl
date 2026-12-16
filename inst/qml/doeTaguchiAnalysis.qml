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
	info:		qsTr("Analyses a Taguchi (robust parameter) design: an orthogonal array of control factors in which every run is measured several times, as replicates or under the conditions of an outer array of noise factors. For every run the measurements are summarized in a signal-to-noise (S/N) ratio, which is large when the response is on target and insensitive to the noise. Response tables and main effects plots show the effect of each control factor on the S/N ratio and on the mean, and the optimal level of each factor is the level with the largest mean S/N ratio.")
	infoBottom:	"## " + qsTr("Signal-to-noise ratios") + "\n"
				+ qsTr("For the n measurements y<sub>1</sub>, ..., y<sub>n</sub> of a run, with mean ȳ and standard deviation s (in dB, base-10 logarithm):") + "\n\n"
				+ "- **" + qsTr("Smaller the better") + "**: S/N = −10 log<sub>10</sub>(Σy<sub>i</sub><sup>2</sup>/n). " + qsTr("For responses with an ideal value of zero, e.g. wear or defects.") + "\n"
				+ "- **" + qsTr("Larger the better") + "**: S/N = −10 log<sub>10</sub>(Σ(1/y<sub>i</sub><sup>2</sup>)/n). " + qsTr("For responses that should be as large as possible, e.g. strength. The responses cannot be zero.") + "\n"
				+ "- **" + qsTr("Nominal the best") + "**: S/N = 10 log<sub>10</sub>(ȳ<sup>2</sup>/s<sup>2</sup>). " + qsTr("For responses with a target value when the standard deviation grows with the mean. Use it in two steps: choose the levels that maximize the S/N ratio, then bring the mean on target with a factor that affects the mean but hardly the S/N ratio.") + "\n"
				+ "- **" + qsTr("Nominal the best (variance only)") + "**: S/N = −10 log<sub>10</sub>(s<sup>2</sup>). " + qsTr("For responses with a target value when the standard deviation does not depend on the mean (e.g. a target of zero with positive and negative values).") + "\n\n"
				+ qsTr("For every S/N ratio, larger is better. The nominal-the-best ratios need at least two measurements per run.") + "\n\n"
				+ "## " + qsTr("Response tables and optimal levels") + "\n"
				+ qsTr("A response table gives the mean S/N ratio (or the mean response) of the runs at each level of each factor. Delta is the largest minus the smallest level mean; the factor with the largest delta has rank 1 and the largest effect.") + "\n\n"
				+ qsTr("The optimal level of each factor is the level with the largest mean S/N ratio. The S/N ratio and the mean at the combination of optimal levels are predicted with the additive (main effects) model: prediction = overall average + Σ (mean at the optimal level − overall average), summed over the factors. The additive model ignores interactions, so confirm the prediction with confirmation runs at the optimal levels.") + "\n\n"
				+ "---\n"
				+ "## " + qsTr("References") + "\n"
				+ "- Montgomery, D. C. (2020). *Design and analysis of experiments* (10th ed.). Wiley." + "\n"
				+ "- Myers, R. H., Montgomery, D. C., & Anderson-Cook, C. M. (2016). *Response surface methodology: Process and product optimization using designed experiments* (4th ed.). Wiley." + "\n"
				+ "- Phadke, M. S. (1989). *Quality engineering using robust design*. Prentice Hall." + "\n"
				+ "- Taguchi, G. (1987). *System of experimental design: Engineering methods to optimize quality and minimize cost*. Unipub Kraus International Publications." + "\n"
				+ "\n---\n"
				+ "## " + qsTr("R Packages") + "\n"
				+ "- ggplot2\n"
				+ "- jaspGraphs\n"
				+ "- stats\n"

	VariablesForm
	{
		AvailableVariablesList
		{
			name:				"allVariables"
			label:				qsTr("Available variables")
		}

		AssignedVariablesList
		{
			name:				"responses"
			label:				qsTr("Responses")
			info:				qsTr("The response columns: the measurements of each run, one column per replicate or noise condition (e.g. Y1, Y2, ... of the Taguchi worksheet). Each row is one run of the inner array.")
			allowedColumns:		["scale"]
		}

		AssignedVariablesList
		{
			name:				"factors"
			label:				qsTr("Control factors")
			info:				qsTr("The columns with the levels of the control factors (the inner array). Their values are used as levels, e.g. 1, 2, 3 or low, high.")
			allowedColumns:		["nominal"]
		}
	}

	RadioButtonGroup
	{
		name:					"signalToNoiseType"
		title:					qsTr("Signal-to-noise ratio")
		info:					qsTr("The goal for the response, which determines the S/N ratio. See the section on signal-to-noise ratios below.")

		RadioButton
		{
			value:				"smallerTheBetter"
			label:				qsTr("Smaller the better")
			info:				qsTr("−10 log10(Σy²/n): for responses with an ideal value of zero.")
			checked:			true
		}

		RadioButton
		{
			value:				"largerTheBetter"
			label:				qsTr("Larger the better")
			info:				qsTr("−10 log10(Σ(1/y²)/n): for responses that should be as large as possible.")
		}

		RadioButton
		{
			value:				"nominalTheBest"
			label:				qsTr("Nominal the best")
			info:				qsTr("10 log10(ȳ²/s²): for responses with a target value when the standard deviation grows with the mean.")
		}

		RadioButton
		{
			value:				"nominalTheBestVarianceOnly"
			label:				qsTr("Nominal the best (variance only)")
			info:				qsTr("−10 log10(s²): for responses with a target value when the standard deviation does not depend on the mean.")
		}
	}

	Group
	{
		title:					qsTr("Tables")

		CheckBox
		{
			name:				"runTable"
			label:				qsTr("S/N ratios per run")
			info:				qsTr("For every run: the levels of the control factors, the S/N ratio, and the mean and standard deviation of its measurements.")
			checked:			true
		}

		CheckBox
		{
			name:				"responseTableSignalToNoise"
			label:				qsTr("Response table for S/N ratios")
			info:				qsTr("The mean S/N ratio at each level of each factor, with delta (largest minus smallest level mean) and the rank of the factors by delta.")
			checked:			true
		}

		CheckBox
		{
			name:				"responseTableMeans"
			label:				qsTr("Response table for means")
			info:				qsTr("The mean response at each level of each factor, with delta and rank.")
			checked:			true
		}

		CheckBox
		{
			name:				"optimalLevelsTable"
			label:				qsTr("Optimal levels and prediction")
			info:				qsTr("The level with the largest mean S/N ratio for each factor, and the S/N ratio and mean predicted at this combination of levels with the additive model.")
			checked:			true
		}

		CheckBox
		{
			name:				"anovaTable"
			label:				qsTr("ANOVA of S/N ratios")
			info:				qsTr("Analysis of variance of the S/N ratios with the main effects of the control factors, with the percentage contribution of each factor to the total sum of squares. When the factors use all degrees of freedom of the array (a saturated design), no error term is left and only the sums of squares and contributions are shown.")
		}
	}

	Group
	{
		title:					qsTr("Plots")

		CheckBox
		{
			name:				"mainEffectsPlotSignalToNoise"
			label:				qsTr("Main effects plot for S/N ratios")
			info:				qsTr("The mean S/N ratio at each level, one panel per factor. The dashed line is the overall average. The steeper the line, the larger the effect of the factor.")
			checked:			true
		}

		CheckBox
		{
			name:				"mainEffectsPlotMeans"
			label:				qsTr("Main effects plot for means")
			info:				qsTr("The mean response at each level, one panel per factor. The dashed line is the overall average.")
			checked:			true
		}
	}
}
