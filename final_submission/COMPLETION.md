# Final completion report

## What changed

The open-campus SUAR ODE generates monthly peer exposure for a separate four-state, fixed-cohort Markov chain. The final chain uses direct first-order monthly probabilities and chronological products. It replaces the previous frozen peer matrix as the primary model. Two centered peer factors and two centered recovery factors create four groups of 250 students. Earlier population, homogeneous Markov, and continuous-time SUARD analyses remain recoverable.

## Empirical refinement and remaining assumptions

Constrained least squares estimated a single shared initiation scale each for marijuana (0.782) and the nonmedical prescription analgesic proxy for opioids (2.371). Target years were 2 and 3 in Arria et al., Table 1, with Year 4 withheld. The current fit reduces weighted fitting error versus the original parameters for both substances. The Year 4 marijuana prediction moved from 14.43% to 10.97%, versus 7.8% observed. The opioid proxy moved from 1.83% to 5.15%, versus 4.8% observed. Component rates within each initiation triple are only indirectly calibrated. The available observations do not identify their decomposition. Alcohol and vaping rates, progression, cessation, recovery, relapse, initial mixes, student factors, turnover, and intervention magnitudes remain assumptions. The research sources motivate the mechanisms and explain why different survey definitions cannot supply interchangeable rates. [Calibrated comparisons](data/calibration.csv) · [Provenance](Parameter_Provenance.csv)

## Main findings

- **Campus.** The peer-only transcritical threshold persists. Revised peer-only reproduction numbers are 0.863 for alcohol, 0.823 for vaping, 0.425 for marijuana and 0.524 for the opioid proxy. With independent initiation restored, the model predicts about 389, 293, 217 and 119 active users respectively at year four. [Equilibria](data/equilibria.csv) · [Baseline refinement](data/refinement.csv)
- **Cohort.** Expected ever-use by graduation per 1,000 students is 891 alcohol, 585 vaping, 669 marijuana and 220 opioids. Expected new initiations are 241, 335, 219 and 170. Repeated Monte Carlo ever-use means are 894, 584, 668 and 219. These are substance-specific counts under the model. [Full cohort measures](data/cohort_summary.csv)
- **Addiction likelihood, speed, and persistence.** In the low-peer, low-access group, initially casual opioid users have a modeled 80.0% first-hit probability, a 16.7-month conditional wait and 23.9 addicted months across all initial casual users. For initially susceptible opioid students, modeled first addiction is 8.8%. Vaping ranks above opioids from S, but below them from U. [All initial states and groups](data/individual.csv)
- **Intervention.** In the fixed-environment 40% experiments, prevention is the direct lever for new use. Progression reduction cuts new addiction most when averaging equally across the four substance simulations and four groups. Recovery support reduces persistence and affects first hits much less. These are mathematical scenarios with no inferred causal effectiveness. [Intervention table](data/interventions.csv)
- **Robustness.** Changing from monthly to weekly steps changes the probability of new addiction by at most about 0.06 percentage points across the evaluated groups and substances while also changing how occupation is observed. Alternative starting states and inputs can change outcomes much more. [Robustness scenarios](data/robustness.csv)

## Verification and limits

Seven unit tests passed. The numerical workflow also validates conservation, stochasticity, first hits, waiting time, occupation, transition counts, eigenvalue stability exchange and Monte Carlo agreement. Fresh-run numerical tables, matrices and model figures matched byte-for-byte. Twelve notebook code cells executed and saved outputs. The report and notes PDFs compiled without overfull boxes or LaTeX warnings. The presentation contains ten slides with the six assignment sections in order. All ten notes are embedded, with 9:30 allocated to speaking and 0:30 to transitions.

The incidence fit uses a historical single-campus study and an imperfect opioid proxy. The first-order monthly chain excludes multiple jumps in an interval. Model parameters and the four group sizes are illustrative, and there is no explicit network, diagnostic calibration or joint-use model. The held-out comparisons and numerical checks have different purposes and neither supplies external predictive validation.

[Submission files and reproduction instructions](README.md) · [Tests](data/test_results.txt) · [Numerical validation](data/validation.txt)
