# Speaker notes

The speaking script totals 9:30. The remaining 0:30 covers transitions. Suggested handoffs are after slides 2, 4 and 7, so all four group members can contribute.

## 1. Statement of the problem — 0:30

How do peer influence and a student's starting circumstances shape substance use across four years of college? We study alcohol, nicotine vaping, marijuana and unprescribed opioids in a campus of one thousand students. We need two perspectives. The campus model describes overall use and the social environment. The individual model follows students who start college in different states. Together they let us ask where prevention, early intervention and recovery support have the greatest modeled effect.

## 2. Population mathematical model — 1:00

The arrows show initiation, progression to addiction, cessation, recovery and relapse. Each arrow contributes the rate times the size of the compartment it leaves. The first equation also includes susceptible arrivals. Departures remove people from every state, and susceptible entrants replace them. The internal flows cancel when the four equations are added, so the campus stays at one thousand places. The initiation rate has an independent part plus terms proportional to the fractions of students in casual use and addiction. As the campus trajectory changes, these fractions change over time. We pass that social environment to the student model.

## 3. Individual mathematical model — 1:15

In the student model we observe the same four states once a month. A row of the matrix starts in the current state and gives the possible destinations one month later. In the susceptible row, the initiation probability is the annual rate times one twelfth. That is a first-order approximation, with at most one transition per month. The rate changes by month because the campus peer environment changes, so we multiply the matrices in chronological order. Peer susceptibility scales the peer terms and recovery access scales the chance of leaving addiction. We use four equally sized groups to compare those assumptions. These students remain through the four-year observation, and their draws do not change the campus trajectory.

## 4. Mathematical techniques and tools — 1:00

At equilibrium we write the addicted and recovered fractions in terms of the casual-use fraction, reducing four balances to one quadratic. The reduced Jacobian tells us which equilibria are locally stable and where the peer threshold lies. For students, we use ordered matrix products for monthly probabilities. We make addiction absorbing to retain a record of the first visit, and sum monthly occupancy probabilities for expected time spent addicted. Independent random draws give example paths and let us check those calculations. To refine the inputs, we fit one common scale for independent and peer initiation against historical annual incidence for marijuana and an opioid proxy.

## 5. Population results and bifurcations — 1:00

The colored branches show a mathematical experiment with independent initiation turned off. Below the critical peer strength, small amounts of use die out locally. Above it, a stable positive branch emerges and the zero branch loses stability. We checked the branch exchange using the reduced Jacobian. The gray curve restores independent initiation, so people can still begin using at weak peer strength. The fitted opioid proxy has a larger peer reproduction number than the original scenario, but it remains below one at baseline. These thresholds tell us what peer transmission can sustain on its own, while the baseline campus predictions include independent initiation.

## 6. Simulation results for 1,000 students — 1:00

The first numerical column shows people who already used before college. The second counts new initiations during college. The third combines them to answer how many have ever used by graduation. For instance, alcohol has the largest expected total. Vaping has more new initiations because its entering susceptible pool is larger and still faces substantial initiation pressure. The Monte Carlo mean is close to the analytical expectation, while an individual simulated cohort can differ by chance. The final column counts students who first became addicted during college. Each substance is modeled separately, so we cannot add totals to count unique students.

## 7. Intervention results — 1:00

We compare three rate changes under the same peer environment. Prevention reduces all three initiation components. Early intervention reduces progression out of casual use into addiction. Recovery support increases exits from addiction and reduces relapse. In the plotted comparison we use the stronger tested changes, and we also ran smaller changes and variants with campus feedback. Prevention reduces who starts, while progression reduction acts directly on the first transition into addiction. Recovery support addresses how long people stay addicted. A recovery-only change would leave the first hit unchanged at fixed peer exposure; the combined recovery and relapse package can affect the route back from cessation before a first hit.

## 8. Interpretation: likelihood, speed and persistence — 1:15

The table puts three questions beside each other: whether someone reaches addiction by graduation, when that happens among students who reach it, and how many months students spend addicted on average. Focus on opioids and vaping. From susceptible, vaping has greater first-hit risk than opioids in this group. Among students who already start in casual use, opioids have the higher risk. Those opioid cases also reach addiction sooner, conditional on a hit, and spend more months addicted on average. Initiation restricts who enters the pathway, progression controls movement into addiction, and recovery and relapse shape time spent there. Our duration column includes students with zero months addicted, so it measures burden across everyone with that starting state.

## 9. Assessment: calibration, validation and robustness — 0:50

We used two observed years for fitting and held the fourth year out. The opioid proxy improved against the held-out value, while marijuana remained overpredicted. This historical data identifies a combined initiation scale under fixed ratios. It cannot separately estimate independent and peer effects. The Monte Carlo agreement verifies the calculations rather than the empirical rates. We also compared weekly steps and frozen peers with our primary monthly model. That gives a sense of numerical and structural sensitivity. The plots show the study uncertainty and the mismatch that remains.

## 10. Final assessment and conclusion — 0:40

Peer influence can sustain use above a threshold in the campus model, and independent initiation keeps use positive below that peer-only threshold. Individual risk depends strongly on starting state and on the outcome we measure. Prevention, progression reduction and recovery support therefore solve different parts of the problem. Our biggest empirical limit is that initiation data support only two partial calibrations, with an imperfect opioid proxy. Better longitudinal data on transitions would help determine how much of the modeled pattern carries over to real students.
