# Speaker notes

The speaking allocations total 9:30, with 0:30 for transitions. Suggested handoffs are after slides 2, 4 and 7 so all four group members can contribute.

## 1. Statement of the problem — 0:30

How do social influence, student characteristics and differences between substances shape college substance use, and where could interventions help? We study alcohol, nicotine vaping, marijuana and unprescribed opioids in a campus of one thousand. The population model describes the overall social environment. The individual model follows students for four years, so we can distinguish trying a substance, developing addiction and remaining addicted.

## 2. Population mathematical model — 1:00

The states are never used, casual use, addiction and recovery or cessation. Every internal flow is a per-person rate times the size of the group it leaves. The initiation rate combines alpha, independent initiation, with two peer terms. The beta coefficients measure influence from casual and addicted users. Gamma is progression. Delta one is cessation from casual use, delta two is addiction recovery, and rho is relapse. Mu governs turnover, with a mean campus residence of four years. We assume homogeneous campus mixing and substance-specific rates. Susceptible arrivals replace departing students, so adding the equations leaves one thousand campus places. The resulting prevalence provides a changing peer environment for the student model.

## 3. Individual mathematical model — 1:15

Each step is one month. We read across the symbolic matrix from the current state to next month's state. In the susceptible row, annual initiation times one twelfth gives the monthly jump probability. That is a first-order approximation, with at most one jump in a month. The campus casual and addicted fractions change over time, so the susceptible row can change each month. Phi is the row vector of state probabilities. We apply the matrices in chronological order, for 48 transitions in a fixed cohort. Four equally sized groups cross peer susceptibility and recovery access. The first multiplier scales the peer terms, and the second scales the exit from addiction to recovery. Financial resources can motivate a recovery-access comparison, but these multipliers are hypothetical. We have not estimated a wealth effect.

## 4. Mathematical techniques and tools — 1:00

We divide the campus counts by one thousand to get fractions. At equilibrium, the addicted and recovered fractions are multiples of casual use. Substituting those relationships leaves one quadratic and gives the peer reproduction threshold shown here. Finding a branch gives an equilibrium. The Jacobian eigenvalues tell us whether it is locally stable. For students we multiply monthly matrices. Making addiction absorbing records the first hit, and the changes in its cumulative probability give the conditional waiting time used later. Summing ordinary occupancy probabilities gives expected months addicted. We fit one shared initiation scale per substance where data allow: marijuana and the opioid proxy. The objective sums squared model-minus-observed incidence residuals divided by squared standard errors for years two and three; year four was withheld.

## 5. Population results — 1:00

The colored branches turn off independent initiation. The solid pieces are locally stable, while the dashed pieces are unstable. Where the two branches meet, the zero equilibrium loses stability and a positive equilibrium becomes stable. The critical peer multipliers, relative to each substance's own baseline, are about 1.16 for alcohol, 1.22 for vaping, 2.35 for marijuana and 1.91 for the opioid proxy. At baseline the peer-only reproduction numbers are below one for all four. The gray lines restore independent initiation, so positive use can persist even when peers alone cannot sustain it. For example, the open campus projects about 119 active opioid users at year four. That is a year-four count, which may differ from the long-run equilibrium.

## 6. Cohort simulation results — 1:00

These counts are for a fixed cohort of four groups of 250. The first column counts students who had already used before entry. The next counts students who start during college. Together they give ever-use by graduation. Alcohol is highest on that measure, while vaping has more new initiations, in part because more students enter susceptible. The Monte Carlo mean from repeated cohorts agrees closely with the analytical expectation. The final column counts students who newly reach addiction, excluding those who enter addicted. For example, about 220 students are predicted ever to use opioids, and about 120 newly experience addiction. The substances run separately, so the same person could count under several substances in reality.

## 7. Intervention results — 1:00

Here we hold the external peer environment fixed. Prevention reduces initiation by 40 percent. Early intervention reduces progression by 40 percent. Recovery support raises recovery by 40 percent and reduces relapse by 20 percent. The left plot counts how much new addiction falls, and the right plot measures how much time addicted falls. The mechanisms differ because prevention changes how many enter use, progression reduction changes transitions into addiction, and faster recovery shortens the time after addiction occurs. The recovery package also changes relapse, which can matter before someone's first addiction if they previously ceased casual use. These are perturbations of assumed rates, so the bars show model consequences.

## 8. Interpretation and individual heterogeneity — 1:15

In the low-peer, low-access group, initially susceptible students have a higher first-addiction probability for vaping than for opioids: 19 percent versus 8.8 percent. Starting in casual use reverses the comparison: about 70 percent versus 80 percent. That starting point bypasses initiation; opioids have higher modeled progression. The next column measures time to first hit among those who hit. The last averages addicted months across everyone in the row, including students with zero. Now change one student characteristic at a time. Higher peer susceptibility raises vaping ever-use from 55.7 to 61.4 percent. Higher recovery access lowers marijuana addiction at graduation from 12.2 to 10.2 percent at low peer susceptibility. Changing recovery alone leaves first addiction unchanged because the recovery edge starts in A. It changes persistence after that first entry.

## 9. Model assessment — 0:50

The held-out marijuana prediction improved from 14.43 to 10.97 percent, but the observed 7.8 percent is still lower. The opioid proxy improved from 1.83 to 5.15 percent, compared with 4.8 observed. The proxy is nonmedical prescription analgesic use, which only partly matches our opioid category. We fit two combined initiation scales and cannot separate independent from peer effects. Group multipliers remain hypothetical. The small Monte Carlo gap and weekly-step changes check the computation under these inputs. They do not establish that the model predicts real campuses accurately.

## 10. Conclusions — 0:40

Peers can sustain campus use above a threshold, and independent initiation can maintain use below that threshold. For students, prior use changes first-addiction risk. Peer susceptibility acts on who starts, while recovery access acts on how long addiction persists and whether someone remains addicted at graduation. Prevention and treatment therefore answer different intervention questions. Better longitudinal data would help us identify progression, recovery and socioeconomic effects and test whether these patterns hold beyond the modeled campus.
