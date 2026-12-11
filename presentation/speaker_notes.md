# Speaker notes

## 1. Modeling substance use among college students — 0:40

Our question is how substance use changes on a college campus and what those changes mean for a particular student. We use a campus of one thousand and run separate models for alcohol, nicotine vaping, marijuana and unprescribed opioids. For each, we ask how much use peer influence can sustain, how the answer depends on the student's starting state, and whether a recovery-support scenario can reduce time addicted. The campus model follows counts. The student model follows individual paths by month. The rates are illustrative inputs.

## 2. Four states, open campus — 1:15

Start at susceptible, meaning a student has never used the substance in this model. Initiation moves them to casual use. From there they can progress to addiction or cease use. Recovery also gives a route out of addiction, and relapse returns a recovered student to casual use. These arrows are per-person rates. To get a flow in people per year we multiply each rate by the number in the source state. The initiation rate is independent initiation plus two peer terms, one from casual use and one from addiction. Adding the four equations cancels the internal flows. Departure removes people at the same rate from every state, and susceptible arrivals replace them. The total therefore stays one thousand. That describes an open college, with some students leaving and new ones entering throughout the four years.

## 3. When can peers sustain use? — 1:05

An equilibrium is where all four counts stop changing. Setting the addiction and recovery equations to zero expresses those counts as multiples of the casual-use count, leaving one quadratic. To isolate the effect of peer influence, we turn off independent initiation and multiply both peer rates together. The zero-use branch stays at zero throughout this experiment. Below the threshold it attracts nearby populations. Above it, a positive branch is feasible and locally stable near the crossing. The switch is transcritical. The threshold shown for alcohol is above the baseline peer rate. The gray line brings independent initiation back in, so some students start using even if peer transmission is weak. That positive response curve is a different experiment from the peer-only bifurcation.

## 4. Population forecasts — 1:05

These are open-campus predictions at year four under the baseline rates. Each row uses exactly one thousand campus places. Active means casual plus addicted, and the addicted column is already included in the active column. The equilibrium column describes the long-run open-campus solution. It can differ from the year-four value because the campus has not finished moving from its initial state. Compare alcohol and vaping. Alcohol has more modeled current use, but vaping has a larger addicted count at year four. The progression and recovery assumptions help explain why those rankings differ. The opioid count is much smaller, reflecting low assumed initiation, and that says little about risk conditional on already using. Also, the same student can use more than one substance in reality. We run the substances separately.

## 5. Why follow one student? — 0:50

An overall prevalence question is: if I pick a student today, what is the chance they are addicted? A conditional question is: if someone began college having never used, what is the chance they are addicted at graduation? The second question needs information about the path from a specified starting state. A third question is whether they ever entered addiction by graduation. They could have become addicted and recovered before graduation, so an endpoint alone misses that experience. The campus ODE is useful for prevalence and peer pressure. The student model adds the conditional and cumulative questions.

## 6. A monthly Markov chain — 1:15

The matrix shows one of the monthly transition rules. Read across a row from the current state to next month's possible states. Every row sums to one before rounding. The governing rates come from the corresponding substance model. We average four years of campus peer pressure and convert the rates to monthly probabilities using a matrix exponential. That conversion can give a tiny positive probability of moving through several intermediate states within a month. We then hold each matrix fixed. Multiplying a starting row by the matrix gives one month of probabilities. Repeated multiplication gives the distribution at month 48. We make the state of addiction absorbing for the separate question of ever observing addiction. That keeps the record of a hit even if the person would later recover. Everyone in this model remains through graduation.

## 7. Income scenarios and simulation — 1:05

We use equal group sizes as a controlled comparison, with the same initial substance-use mix in both groups. We vary only the recovery rate out of addiction at baseline. It is lower in the lower-income scenario to represent a hypothetical barrier to care. We have no data here estimating its magnitude, and this design does not assume different initiation propensities. For each student and month we draw a uniform random number and select the destination from the cumulative values in their current row. This gives a full state path. One thousand paths make an example cohort and we repeat the cohort to measure simulated variability. We check that the stochastic results agree with the matrix-power calculations within sampling error.

## 8. Starting state changes the answer — 1:05

The left plot measures whether the student was observed addicted at least once. The right totals expected months addicted, including zero for anyone who stays out of that state. Compare a person starting susceptible with someone already in casual use. In particular, an opioid user in the casual state has already passed the low-initiation hurdle, and the progression rate then matters much more. A graduation snapshot would give a third quantity, because a person who recovered is no longer addicted at that observation. Changing the time between observations can also change our count of short episodes. Income is a recovery-access scenario here, so its direct contribution shows up more naturally in time spent addicted and status at graduation.

## 9. What changes with a help center? — 1:05

For this example we raise the addiction recovery rate by half and reduce the relapse rate by one fifth for covered students. Universal coverage applies these changes to both groups. Targeted coverage applies them to the lower-income group. The bars show the reduction in expected months addicted relative to baseline, and the targeted high-income students stay at baseline under the fixed individual peer environment. Faster recovery acts on how long someone stays addicted after they reach that state. Preventing initial or first addiction is a different goal, with a more direct mechanism in reducing initiation or progression. The peer scenario matters too. For an initially susceptible lower-income student in the alcohol model, expected addicted time is higher with initial peer prevalence than with equilibrium peer prevalence. The intervention rates are hypothetical, so the chart compares modeled scenarios rather than measured program effects.

## 10. What the models tell us — 0:35

The campus model identifies a genuine peer-only threshold and provides a separate baseline forecast with independent initiation. The student model shows why starting in casual use can change addiction risk substantially, even for a substance with low campus prevalence. Recovery support can reduce time spent addicted under the modeled assumptions. The strongest limitations are the assumed rates, fixed monthly environments, a simple income mechanism and no explicit networks or joint use. Those assumptions define what we can infer from the results.
