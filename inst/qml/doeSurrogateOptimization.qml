import QtQuick
import QtQuick.Layouts
import JASP.Controls
import JASP


Form
{
	info: qsTr("Kriging and Bayesian optimization finds good settings of a simulator (computer experiment) or of an expensive process with few runs. A Kriging model (Gaussian process) is fitted to the runs in the data. It predicts the response at untried settings together with the uncertainty of that prediction. An acquisition function weighs a high predicted response against a high uncertainty and suggests the next run(s). Run the suggested settings, add the results as new rows to the data, and the analysis updates: the model is refitted and new runs are suggested. Start with a space-filling design, e.g. a Latin hypercube, of about 10 runs per input.") + "\n\n"
		+ qsTr("The inputs are scaled to [0, 1] over the search region before the model is fitted by maximum likelihood. The model can be checked by leave-one-out cross-validation: each run is predicted from the other runs. A common rule is to stop when the expected improvement of the suggested run is small compared with the range of the response, e.g. below 1%.")
	infoBottom: "## " + qsTr("References") + "\n"
				+ "- Ginsbourger, D., Le Riche, R., & Carraro, L. (2010). Kriging is well-suited to parallelize optimization. In Y. Tenne & C.-K. Goh (Eds.), *Computational intelligence in expensive optimization problems* (pp. 131-162). Springer." + "\n"
				+ "- Jones, D. R., Schonlau, M., & Welch, W. J. (1998). Efficient global optimization of expensive black-box functions. *Journal of Global Optimization, 13*(4), 455-492." + "\n"
				+ "- Roustant, O., Ginsbourger, D., & Deville, Y. (2012). DiceKriging, DiceOptim: Two R packages for the analysis of computer experiments by kriging-based metamodeling and optimization. *Journal of Statistical Software, 51*(1), 1-55." + "\n"
				+ "- Sacks, J., Welch, W. J., Mitchell, T. J., & Wynn, H. P. (1989). Design and analysis of computer experiments. *Statistical Science, 4*(4), 409-423." + "\n"
				+ "- Santner, T. J., Williams, B. J., & Notz, W. I. (2018). *The design and analysis of computer experiments* (2nd ed.). Springer." + "\n"
				+ "- Srinivas, N., Krause, A., Kakade, S., & Seeger, M. (2010). Gaussian process optimization in the bandit setting: No regret and experimental design. *Proceedings of the 27th International Conference on Machine Learning*, 1015-1022." + "\n"
				+ "\n---\n"
				+ "## " + qsTr("R Packages") + "\n"
				+ "- DiceKriging\n"
				+ "- ggplot2\n"
				+ "- jaspGraphs\n"
				+ "- stats\n"

	VariablesForm
	{
		preferredHeight:					jaspTheme.smallDefaultVariablesFormHeight

		AvailableVariablesList
		{
			name:							"allVariables"
		}

		AssignedVariablesList
		{
			name:							"response"
			label:							qsTr("Response")
			info:							qsTr("The measured or simulated outcome to optimize.")
			allowedColumns:					["scale"]
			singleVariable:					true
		}

		AssignedVariablesList
		{
			id:								inputs
			name:							"inputs"
			label:							qsTr("Inputs")
			info:							qsTr("The continuous input variables (factors) of the simulator or process. Rows with a missing value of the response or an input are left out.")
			allowedColumns:					["scale"]
		}
	}

	Group
	{
		title:								qsTr("Kriging Model")

		DropDown
		{
			name:							"covarianceType"
			label:							qsTr("Covariance function")
			info:							qsTr("How the correlation between two runs decreases with their distance. It determines how smooth the predicted surface is.") + "\n"
											+ "- **" + qsTr("Matérn 5/2") + "**: " + qsTr("Twice differentiable surface; a good default for physical simulators.") + "\n"
											+ "- **" + qsTr("Matérn 3/2") + "**: " + qsTr("Once differentiable, rougher surface.") + "\n"
											+ "- **" + qsTr("Gaussian") + "**: " + qsTr("Squared exponential; infinitely smooth surface. Can be numerically unstable with many runs.") + "\n"
											+ "- **" + qsTr("Exponential") + "**: " + qsTr("Continuous but not differentiable, very rough surface.")
			indexDefaultValue:				0
			values: [
				{ label: qsTr("Matérn 5/2"),	value: "matern5_2" },
				{ label: qsTr("Matérn 3/2"),	value: "matern3_2" },
				{ label: qsTr("Gaussian"),		value: "gauss" },
				{ label: qsTr("Exponential"),	value: "exp" }
			]
		}

		DropDown
		{
			name:							"trendType"
			label:							qsTr("Trend")
			info:							qsTr("The mean function of the model. With a constant trend (ordinary kriging), the model reverts to the overall mean far from the runs. With a linear trend in the inputs (universal kriging), it follows a plane; this needs one more run per input.")
			indexDefaultValue:				0
			values: [
				{ label: qsTr("Constant"),	value: "constant" },
				{ label: qsTr("Linear"),	value: "linear" }
			]
		}

		CheckBox
		{
			name:							"nuggetEstimate"
			label:							qsTr("Estimate nugget (noisy response)")
			info:							qsTr("Estimate a nugget, the variance of random noise in the response, for noisy simulations or physical experiments; repeated runs are then possible. Without a nugget, the model passes exactly through the observed responses, as is appropriate for a deterministic simulator. With a nugget, the expected improvement is computed relative to the best predicted mean at the runs instead of the best observed response. A nugget also helps when the model cannot be fitted because runs lie very close to each other.")
			checked:						false
		}
	}

	Group
	{
		title:								qsTr("Optimization")

		DropDown
		{
			name:							"goal"
			label:							qsTr("Goal")
			info:							qsTr("Whether the response should be maximized or minimized.")
			indexDefaultValue:				0
			values: [
				{ label: qsTr("Maximize"),	value: "maximize" },
				{ label: qsTr("Minimize"),	value: "minimize" }
			]
		}

		RadioButtonGroup
		{
			name:							"acquisitionFunction"
			title:							qsTr("Acquisition function")
			info:							qsTr("The criterion that selects the next run among all settings in the search region.")

			RadioButton
			{
				value:						"expectedImprovement"
				label:						qsTr("Expected improvement")
				info:						qsTr("The expected amount by which a run at that setting improves on the best value so far (Jones, Schonlau & Welch, 1998). The best value so far is taken over the runs inside the search region that satisfy the linear constraints; if there is no such run, the best predicted mean in the feasible part of the search region is used. The expected improvement is large where the predicted response is good or where the prediction is uncertain, and zero at the runs of a model without nugget.")
				checked:					true
				childrenOnSameRow:			true

				DoubleField
				{
					name:					"eiExploration"
					label:					qsTr("Exploration ξ")
					info:					qsTr("Minimum improvement ξ, in units of the response, that counts as improvement. Choose it small compared with the range of the response, e.g. about 1% of it; 0 gives the plain expected improvement. Larger values favour exploration of uncertain regions over refinement near the best run.")
					defaultValue:			0.01
					min:					0
					decimals:				4
				}
			}

			RadioButton
			{
				value:						"upperConfidenceBound"
				label:						qsTr("Upper confidence bound")
				info:						qsTr("Predicted mean plus β times the prediction standard deviation (for minimization: the lower bound, mean minus β times the standard deviation, is minimized). Larger β favours exploration. β multiplies the standard deviation itself; some texts multiply it by the square root of β instead.")
				childrenOnSameRow:			true

				DoubleField
				{
					name:					"ucbBeta"
					label:					qsTr("Exploration weight β")
					info:					qsTr("Weight β of the prediction standard deviation in the confidence bound: mean ± β × SD.")
					defaultValue:			2
					min:					0
					decimals:				3
				}
			}
		}

		IntegerField
		{
			name:							"numberOfSuggestions"
			label:							qsTr("Number of suggested runs")
			info:							qsTr("Number of runs to suggest at once, e.g. to run them in parallel. The first run maximizes the acquisition function. Each further run is found after adding the previous suggestion to the data with its predicted mean as response (kriging believer strategy). This lowers the uncertainty near the previous suggestion, which moves the expected improvement elsewhere; the confidence bound changes less, so its suggestions can lie close together. Suggestions keep a distance of at least 0.02 from the runs and from each other, in inputs scaled to [0, 1] over the search region, and fewer runs are suggested when no such setting is left.")
			defaultValue:					1
			min:							1
			max:							10
		}

		IntegerField
		{
			name:							"candidatePoints"
			label:							qsTr("Candidate points")
			info:							qsTr("Number of points of a random Latin hypercube in the search region at which the acquisition function is evaluated; points that violate the linear constraints are left out. When fewer than 100 points satisfy the constraints, further random points are drawn. The best candidates are then refined by a local optimizer. More points search more thoroughly but take longer.")
			defaultValue:					1000
			min:							50
			max:							100000
		}

		IntegerField
		{
			name:							"numberOfInitialRuns"
			label:							qsTr("Number of initial runs")
			info:							qsTr("Number of rows at the top of the data that form the initial design, e.g. a Latin hypercube; the later rows are runs added by the optimization. Used to distinguish them in the infill path and convergence plots. With 0, all runs are shown alike.")
			defaultValue:					0
			min:							0
		}
	}

	Section
	{
		title:								qsTr("Search Region")

		VariablesList
		{
			name:							"searchBounds"
			label:							qsTr("Input")
			info:							qsTr("The search region in which runs are suggested: a lower and upper bound per input. Leave a field empty to use the smallest or largest observed value. The inputs are scaled to [0, 1] over this region.")
			source:							["inputs"]
			listViewType:					JASP.AssignedVariables
			draggable:						false
			preferredHeight:				jaspTheme.smallDefaultVariablesFormHeight

			RowLayout
			{
				anchors.right:				parent.right
				spacing:					2

				Text { text: qsTr("Lower");	horizontalAlignment: Text.AlignHCenter;	Layout.preferredWidth: 80; wrapMode: Text.WordWrap; elide: Text.ElideNone; }
				Text { text: qsTr("Upper");	horizontalAlignment: Text.AlignHCenter;	Layout.preferredWidth: 80; wrapMode: Text.WordWrap; elide: Text.ElideNone; }
			}

			rowComponent: RowLayout
			{
				spacing:					2

				TextField
				{
					name:					"lowerSearchBound"
					infoLabel:				qsTr("Lower")
					info:					qsTr("Lower bound of the input in the search region. Empty: the smallest observed value.")
					placeholderText:		qsTr("observed")
					fieldWidth:				80
				}
				TextField
				{
					name:					"upperSearchBound"
					infoLabel:				qsTr("Upper")
					info:					qsTr("Upper bound of the input in the search region. Empty: the largest observed value.")
					placeholderText:		qsTr("observed")
					fieldWidth:				80
				}
			}
		}

		TextField
		{
			name:							"linearConstraints"
			label:							qsTr("Linear constraints")
			info:							qsTr("Linear inequality constraints on the inputs that suggested runs must satisfy, e.g. settings that are not allowed together. Write each constraint with the input names, numbers, +, -, * and / and one comparison (<= or >=), and separate several constraints by semicolons, e.g. %1. Names with spaces or symbols, and names that are numbers, can be written between backticks, e.g. %2. Use a point as decimal separator. Empty: no constraints.").arg("x1 + x2 <= 5; 2*x1 - x2 >= -1").arg("`Feed rate` <= 200")
			placeholderText:				qsTr("e.g. x1 + x2 <= 5")
			fieldWidth:						300
		}
	}

	Section
	{
		title:								qsTr("Tables")

		CheckBox
		{
			name:							"hyperparameterTable"
			label:							qsTr("Covariance parameters")
			info:							qsTr("The estimated range (length-scale) θ of each input, in original units and relative to the search region. A large range means that the response changes slowly along that input; a small range means the input has a strong or wiggly effect.")
			checked:						true
		}

		CheckBox
		{
			name:							"leaveOneOutTable"
			label:							qsTr("Leave-one-out cross-validation")
			info:							qsTr("How well the model predicts each run from the other runs: root mean squared error (RMSE), Q² (like R², 1 is perfect) and a summary of the standardized residuals, which should look like a standard normal sample if the prediction uncertainty is realistic.")
			checked:						false
		}
	}

	Section
	{
		title:								qsTr("Plots")

		Group
		{
			title:							qsTr("Plotted Inputs")

			DropDown
			{
				name:						"plotHorizontalInput"
				label:						qsTr("Horizontal axis")
				info:						qsTr("Input on the horizontal axis of the surface, acquisition, infill path and constraint plots.")
				source:						["inputs"]
			}

			DropDown
			{
				name:						"plotVerticalInput"
				label:						qsTr("Vertical axis")
				info:						qsTr("Input on the vertical axis of the surface, acquisition, infill path and constraint plots. If it is the same as the input on the horizontal axis, the first other input is used. Not used with a single input, where the plots show curves.")
				source:						["inputs"]
				indexDefaultValue:			1
				enabled:					inputs.count > 1
			}

			DropDown
			{
				name:						"plotOtherInputsAt"
				label:						qsTr("Other inputs held at")
				info:						qsTr("With more inputs than plot axes, the predicted mean and standard deviation plots show a slice of the model in which the other inputs are held at the settings of the best observed run (inside the search region and satisfying the constraints) or at the centre of the search region. The acquisition and constrained search space plots show the slice through the first suggested run. A note above the plots gives the values.")
				indexDefaultValue:			0
				values: [
					{ label: qsTr("Best observed run"),			value: "bestObserved" },
					{ label: qsTr("Centre of search region"),	value: "center" }
				]
			}

			IntegerField
			{
				name:						"plotGridPoints"
				label:						qsTr("Grid points per axis")
				info:						qsTr("Number of points per axis at which the model is evaluated for the surface plots.")
				defaultValue:				50
				min:						10
				max:						200
			}
		}

		Group
		{
			CheckBox
			{
				name:						"predictedMeanPlot"
				label:						qsTr("Predicted mean")
				info:						qsTr("The predicted response over the two plotted inputs, with the runs as white points. With one input: the predicted curve with a 95% band and the runs.")
				checked:					true
			}

			CheckBox
			{
				name:						"predictionSdPlot"
				label:						qsTr("Prediction standard deviation")
				info:						qsTr("The standard deviation of the predicted mean response, i.e. the uncertainty of the model. It is small near the runs and large in unexplored regions.")
				checked:					false
			}

			CheckBox
			{
				name:						"acquisitionPlot"
				label:						qsTr("Acquisition function")
				info:						qsTr("The acquisition function over the plotted inputs, with the suggested run(s) as red diamonds. With more than two inputs, the plot shows the slice through the first suggestion. Settings that violate the constraints are greyed out. Further suggestions are chosen after updating the model, so they need not be at maxima of this surface.")
				checked:					true
			}

			CheckBox
			{
				name:						"infillPathPlot"
				label:						qsTr("Infill path")
				info:						qsTr("The runs in the plotted inputs, coloured as initial design or later runs (see Number of initial runs). Arrows connect the later runs in row order and end in the suggested next run(s). With one input, the vertical axis is the row number.")
				checked:					false
			}

			CheckBox
			{
				name:						"convergencePlot"
				label:						qsTr("Convergence")
				info:						qsTr("The observed response per row and the best response so far, among the runs inside the search region that satisfy the linear constraints; other runs are shown as open points (excluded runs). A curve that has stopped improving for several runs suggests that the optimization has converged.")
				checked:					true
			}

			CheckBox
			{
				name:						"observedVsPredictedPlot"
				label:						qsTr("Leave-one-out observed vs. predicted")
				info:						qsTr("Each run's observed response against its prediction from the other runs, with 95% intervals. Points close to the diagonal indicate a good model.")
				checked:					false
			}

			CheckBox
			{
				name:						"constrainedSpacePlot"
				label:						qsTr("Constrained search space")
				info:						qsTr("The search region of the plotted inputs with the region that violates the linear constraints shaded and the constraint boundaries dashed. With more than two inputs, the plot shows the slice through the first suggestion, and the runs are projected onto it. Runs are coloured by whether they satisfy the constraints themselves. Needs linear constraints and two inputs.")
				checked:					false
			}

			CheckBox
			{
				name:						"dashboardPlot"
				label:						qsTr("Dashboard")
				info:						qsTr("One figure with the predicted mean, the acquisition function, the infill path and the convergence plot.")
				checked:					false
			}
		}
	}

	Section
	{
		title:								qsTr("Advanced Options")

		SetSeed{ info: qsTr("Set a seed to reproduce the random starting values of the model fit and the random candidate points. Without it, a seed is drawn when the analysis is created and saved with it, so the results stay the same when the file is reopened. The seed used is shown below the suggestions table. The model is fitted from several random starting values; as the likelihood can be flat, its estimates, and so the suggestions, can still vary slightly with the seed.") }
		// Seed drawn once when the form is created; stored in the options (and the .jasp file) so the results survive reopening
		IntegerField { name: "randomSeed"; defaultValue: Math.floor(Math.random() * 999999) + 1; min: 1; max: 999999; visible: false }
	}
}
