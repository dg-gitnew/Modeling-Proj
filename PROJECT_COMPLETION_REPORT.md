# Project completion report

## Baseline and revisions

The starting revision was 10af8e5. It contained a homogeneous population ODE, substance-specific assumptions and initial conditions, relapse-adjusted $`R_0`$ in the Python script, four-year simulations, an exploratory year-30 peer sweep, an alcohol and opioid intervention comparison, one-at-a-time sensitivity tables and figures, and two copies of the original notebook. The NotebookLM export also included research, notes, and class materials on numerical dynamics and Markov chains. There was no runnable SUARD implementation, coupled risk-group model, analytical equilibrium analysis, or completed test suite. The tracked test.py was empty.

The extension adds coupled SUAR groups and time-dependent individual SUARD matrices, open and fixed-cohort forecasts, equilibrium branches and Jacobian eigenvalues, continuous and annually sampled absorbing chains, expanded sensitivity and intervention studies, and a single reproducing script. Existing baseline rates and initial counts were retained. The open-population allocation assumes incoming students arrive in S and maintains the illustrative 30/50/20 risk split. Fixed-cohort outputs are taken immediately before common graduation at four years. Group multipliers have weighted mean one at baseline.

The top-level notebook had a malformed summary print statement, called open-population trajectories a cohort, described assumed rates as calibrated, omitted relapse from its $`R_0`$ routine, and called the finite-horizon peer sweep a bifurcation analysis. Those issues are corrected in the top-level notebook. The NotebookLM notebook retains its historical contents with a math-formatting correction in one heading. The corrected notebook and original Python baseline agree at the published precision for four-year active counts. Rerunning the legacy script reproduced 12 of 13 historical tables and write-ups byte-for-byte. The year-30 sweep CSV differed in one last-decimal susceptible count by $`1\times10^{-8}`$. Legacy output generation is now guarded by a main entry point so importing baseline rates does not rerun it.

## Assignment audit

| Requirement | Where addressed |
|---|---|
| State the question and motivation | [Write-up opening](MODEL_WRITEUP.md#research-question) |
| Model the likelihood for an individual and include social influence and characteristics | [Coupled equations and risk assumptions](MODEL_WRITEUP.md#population-model), [SUARD probabilities](Heterogeneity%20Tables/IndividualProbabilities.csv) |
| Equations, assumptions, justifications and meanings of terms | [Step-by-step derivations](DERIVATIONS.md), [write-up](MODEL_WRITEUP.md), [parameter provenance](Heterogeneity%20Tables/Parameters.csv) |
| Explain mathematical and numerical techniques | [Methods](MODEL_WRITEUP.md#numerical-methods-and-model-assessment), [validation code](validate_analysis.py) |
| Explore equilibria and bifurcations under different parameters | [Equilibrium derivation](MODEL_WRITEUP.md#homogeneous-equilibria), [branch plot](Bifurcation%20Graphs/PeerThresholds.png), [equilibria and spectra](Bifurcation%20Tables/Branches.csv) |
| Predict counts for four substances among 1,000 students with varied characteristics | [Open/fixed and homogeneous/heterogeneous comparisons](Heterogeneity%20Tables/Year4.csv), [trajectories](Heterogeneity%20Tables/Trajectories.csv) |
| Assess individual first use and addiction | [Yearly first passages](Absorption%20Tables/FirstPassage.csv), [lifetime and occupancy estimates](Absorption%20Tables/EquilibriumFundamentals.csv) |
| Explore possible interventions and interpret their effects | [Intervention comparison](Intervention%20Tables/Outcomes.csv), [risk-group effects](Intervention%20Tables/OutcomesByRisk.csv), [ranked elasticities](Heterogeneity%20Tables/SensitivityRankings.csv) |
| Discuss model results and assess its limitations | [Numerical methods and assessment](MODEL_WRITEUP.md#numerical-methods-and-model-assessment) |
| Prepare a ten-minute presentation | [Nine-slide outline](PRESENTATION.md) |
| Make results reproducible | [README](README.md), [master script](run_full_analysis.py), [supplementary notebook](suard_analysis.ipynb), [dependencies](requirements.txt) |

## Findings and validation

- All four substances show a local peer-only threshold at zero independent initiation. Positive initiation gives a smooth, unique physical equilibrium through the former crossing. The baseline rates fall below the hypothetical peer-only thresholds.
- Heterogeneity increases the critical peer multiplier slightly for all four substances under these specific risk assumptions. The rank-one next-generation expression accounts for the association of progression with initiation susceptibility.
- Low-to-high risk gaps are much larger for individual first-addiction probabilities than the difference between homogeneous and heterogeneous total active counts. The enrollment scenario has a pronounced effect on year-four counts.
- Initiation prevention and progression prevention address different outcomes. Changing only the rate out of A lowers occupancy in A but cannot prevent an individual's first entry into it. Comparisons use assigned rate changes and coverage, with no cost model.

[Validation results](VALIDATION_RESULTS.txt) record executed checks across all four substances. They cover group conservation, nonnegativity, initial conditions, generator entries, stochasticity, departure, Chapman–Kolmogorov, analytical and numerical equilibria, reduced Jacobians and eigenvalues, stability exchange, first passage, tighter integration tolerances, and individual/population consistency. All 18 generated files were reproduced byte-for-byte in the verification environment. The code cells of both top-level notebooks executed successfully in Python with a headless Matplotlib backend. The underlying assumptions remain illustrative, including the scope of the shared peer pool, fixed traits, the turnover process, and the absence of joint use. Read the [write-up](MODEL_WRITEUP.md#numerical-methods-and-model-assessment) for implications and [README](README.md#run-the-analysis) for commands.
