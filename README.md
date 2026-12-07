# SUAR/SUARD college substance-use model

This project models alcohol, nicotine vaping, marijuana, and unprescribed opioids in a college of 1,000 students. The population model tracks susceptible, casual-use, addicted, and recovered compartments. The individual model includes departure and uses the same time-varying peer influence as the population. Three assigned risk groups let initiation, exposure, and addiction progression differ across students.

The open scenario models continuously replaced college positions. The fixed-cohort scenario follows the initial students through the observation just before four-year graduation. Results are illustrative expected counts and probabilities under the specified rates.

## Run the analysis

Clone this branch and install dependencies with Python 3.10 or newer. The commands work in a standard Windows or Linux terminal, including MobaXterm when using the Python executable on the target machine. Use the launcher for your installation (for example, py on Windows if python is unavailable).

~~~sh
git clone --branch complete-suar-suard-model https://github.com/dg-gitnew/Modeling-Proj.git
cd Modeling-Proj
python -m pip install -r requirements.txt
python run_full_analysis.py
~~~

The master script validates the model, then generates the extension CSVs and 300-DPI figures. By default it writes to its own repository directory. Use --output results to write a fresh set elsewhere. Use python validate_analysis.py to rerun the numerical checks alone. The verification environment used Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, pandas 2.2.3, and Matplotlib 3.10.8.

The [supplementary notebook](suard_analysis.ipynb) opens the key generated results and describes how to run from Colab. To reproduce the original homogeneous outputs independently, run python SUAR_Model.py, which regenerates the historical Sens Tables and Sens Graphs directories. The [original top-level notebook](suar_substance_model_colab.ipynb) presents the homogeneous analysis.

## Results and documentation

| Deliverable | Location |
|---|---|
| Step-by-step algebra, derivations, and worked examples | [Derivations](DERIVATIONS.md) |
| Model, results, interpretations, limitations | [Mathematical write-up](MODEL_WRITEUP.md) |
| Four-year predictions and risk breakdown | [Year 4 table](Heterogeneity%20Tables/Year4.csv), [comparison graph](Heterogeneity%20Graphs/Year4Comparison.png) |
| Consolidated rates and assumptions | [Parameter table](Heterogeneity%20Tables/Parameters.csv) |
| Individual probabilities by initial state and year | [SUARD table](Heterogeneity%20Tables/IndividualProbabilities.csv) |
| Bifurcation and equilibrium sensitivity | [Thresholds](Bifurcation%20Tables/Thresholds.csv), [branch diagram](Bifurcation%20Graphs/PeerThresholds.png) |
| First passage and expected time in A | [Yearly outcomes](Absorption%20Tables/FirstPassage.csv), [lifetime outcomes](Absorption%20Tables/EquilibriumFundamentals.csv) |
| Sensitivity and interventions | [Rankings](Heterogeneity%20Tables/SensitivityRankings.csv), [interventions](Intervention%20Tables/Outcomes.csv), [interventions by risk](Intervention%20Tables/OutcomesByRisk.csv) |
| Ten-minute presentation | [Slide outline](PRESENTATION.md) |
| Assignment audit and checks | [Completion report](PROJECT_COMPLETION_REPORT.md), [validation results](VALIDATION_RESULTS.txt) |

The original research and NotebookLM artifacts remain in [NotebookLM](NotebookLM). The original figures and tables remain in [Sens Graphs](Sens%20Graphs) and [Sens Tables](Sens%20Tables).
