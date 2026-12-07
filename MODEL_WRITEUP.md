# Modeling substance use among 1,000 college students

Step-by-step algebra and worked examples are in the [derivations](DERIVATIONS.md).

## Research question

How do peer exposure, personal risk, and substance-specific transition rates shape individual first use and addiction, prevalence in a college of 1,000 students, and the effects of prevention and treatment? The model gives expected counts and conditional probabilities for four separate substances. The same student could use more than one, and these calculations provide no joint probabilities.

## Population model

For each substance, S denotes never used, U casual use, A addiction, and R cessation or recovery. Active use means $`U+A`$ at a given time. Time is in years. The homogeneous SUAR model has initiation intensity $`\lambda=\alpha+\beta_U U/N+\beta_A A/N`$. Its equations are the following group equations with one group of size N.

For heterogeneous risk, let N = 1,000 and let group sizes $`n_g`$ be 300, 500, and 200. Rates use a subscript g when they differ by group. Define $`\lambda_g=\alpha_g+\beta_{U,g}U_{\mathrm{total}}/N+\beta_{A,g}A_{\mathrm{total}}/N`$. Use $`\mu=0.25`$ in the open scenario.

$$
\begin{aligned}
S_g'&=\mu n_g-(\mu+\lambda_g)S_g,\\
U_g'&=\lambda_g S_g+\rho R_g-(\mu+\gamma_g+\delta_1)U_g,\\
A_g'&=\gamma_g U_g-(\mu+\delta_2)A_g,\\
R_g'&=\delta_1U_g+\delta_2A_g-(\mu+\rho)R_g.
\end{aligned}
$$

The entry term assigns the same group proportions to incoming students as to occupied positions, and entrants start in S. The group total $`M_g`$ satisfies $`M_g'=\mu(n_g-M_g)`$, so $`M_g(0)=n_g`$ implies $`M_g(t)=n_g`$. Nonnegative rates ensure the derivative on any zero-count boundary points inwards. Allocating each original compartment proportionally across groups preserves the aggregate start. Fractional group allocations are expected counts. With all risk multipliers set to one, the group trajectories remain proportional and sum to the homogeneous solution.

The fixed cohort sets $`\mu=0`$ before graduation. Results at year four are immediately before everyone departs. The cohort has no post-graduation college equilibrium. The open model replaces departures continuously. Over four years $`1-e^{-1}\approx63.2\%`$ of the original students have departed under its exponential clock, even though the college still has 1,000 positions.

## Rates and trait assumptions

[Consolidated parameter table](Heterogeneity%20Tables/Parameters.csv) lists each symbol, its units, the four historical baselines, each adjustment, and its status. $`\alpha`$ is independent initiation, the $`\beta`$ rates scale peer exposure from U and A, $`\gamma`$ is progression, $`\delta_1`$ is cessation from casual use, $`\delta_2`$ is recovery from addiction, and $`\rho`$ is relapse. Larger progression and smaller recovery rates keep students in A longer, other rates held fixed. All rates are per year and were retained from the supplied Python baseline.

The groups approximate persistent differences in susceptibility, social exposure, and predisposition to addiction. Low/medium/high initiation and peer multipliers are 0.50/1.00/1.75. Progression multipliers are 0.65/1.00/1.525 to moderate heterogeneity after initiation. Each set has weighted mean one. A shared ordering represents positively associated risk characteristics, such as family history and exposure through social circles, without assigning individual effects to specific traits. The group shares and multipliers are illustrative. The sources inform plausibility and relative patterns. They supply no fitted transition rates for this particular cohort. Past-month prevalence is a fraction and cannot directly serve as a yearly hazard. The NotebookLM parameter summary contains illustrative values that differ from the script, including alcohol progression of 0.20 versus 0.12 and marijuana relapse of 0.20 versus 0.25. We retained the script values for a controlled comparison.

## Individual transition model

~~~mermaid
flowchart LR
    S -->|λ_g(t)| U
    U -->|γ_g| A
    U -->|δ₁| R
    A -->|δ₂| R
    R -->|ρ| U
    S -->|μ| D
    U -->|μ| D
    A -->|μ| D
    R -->|μ| D
~~~

For a small interval $`h`$, a transition with intensity $`q`$ has probability $`qh+o(h)`$. The chance of remaining in the state is one minus the sum of outgoing probabilities to first order. This gives the following row generator.

$$
Q_g(t)=
\begin{pmatrix}
-(\lambda_g+\mu)&\lambda_g&0&0&\mu\\
0&-(\gamma_g+\delta_1+\mu)&\gamma_g&\delta_1&\mu\\
0&0&-(\delta_2+\mu)&\delta_2&\mu\\
0&\rho&0&-(\rho+\mu)&\mu\\
0&0&0&0&0
\end{pmatrix}.
$$

Partitioning at time t gives $`P(0,t+h)=P(0,t)[I+hQ_g(t)+o(h)]`$. Taking the difference quotient gives $`P'=PQ_g(t)`$, with $`P(0,0)=I`$. The numerical implementation solves all five rows with $`\lambda_g(t)`$ from the coupled population ODE. The row for a specified initial state distinguishes what happens to a particular student from aggregate counts across incoming and outgoing classes. For current state j among S, U, A, R, conditioning on enrollment divides $`P_{ij}(t)`$ by $`e^{-\mu t}`$ for an initially enrolled student. D has probability $`1-e^{-\mu t}`$. For the fixed cohort, D has zero probability through the pre-graduation observation.

For open positions, replace each departing occupant instantaneously with an S occupant. The four-state generator redirects departures to S and an S-to-S replacement leaves the state unchanged. This position-tracking chain reproduces the population counts when weighted by the initial state counts and gives a four-state stationary distribution at population equilibrium. An original-student SUARD chain ultimately resides in D. For the fixed cohort, expected active counts are the sum over groups and initial states of $`n_{g,i}[P_{g,iU}(t)+P_{g,iA}(t)]`$. This identity is checked numerically for each substance.

## Homogeneous equilibria

Write $`a=\mu+\gamma+\delta_1`$, $`b=\mu+\delta_2`$, $`c=\mu+\rho`$, $`k=\gamma/b`$, $`\ell=(\delta_1+\delta_2 k)/c`$, $`H=1+k+\ell`$, $`d=a-\rho\ell`$, and $`B=\beta_U+k\beta_A`$. At equilibrium $`A^*=kU^*`$, $`R^*=\ell U^*`$, and $`S^*=N-HU^*`$. Summing the flows among states shows $`d=\mu H>0`$. With $`u=U^*/N`$ the U equation becomes

$$
\begin{aligned}
(\alpha+Bu)(1-Hu)&=du,\\
HBu^2+(d+H\alpha-B)u-\alpha&=0.
\end{aligned}
$$

For $`\alpha>0`$ and $`B>0`$ the two algebraic roots have opposite signs. Specifically, with $`C=d+H\alpha-B`$, $`u=\frac{-C\pm\sqrt{C^2+4HB\alpha}}{2HB}`$. Only the plus root lies in the physical interval $`(0,1/H)`$, as the quadratic is negative at zero and positive at $`1/H`$. At $`B=0`$, $`u=\alpha/(d+H\alpha)`$. At $`\alpha=0`$, $`u=0`$ always and $`u=(B-d)/(HB)`$ when $`B>0`$. The second root lies in the physical region only when $`B\ge d`$ and coincides with zero at equality. When $`\alpha=B=0`$ only zero remains. The negative branch near the crossing is a signed mathematical continuation.

At the all-S equilibrium, one new U student leaves U at total rate a. The expected time per visit is $`1/a`$. The probability of returning via R after an excursion is $`(\delta_1+\gamma\delta_2/b)\rho/(ac)=\rho\ell/a`$. Summing the expected visits gives expected U time $`1/(a-\rho\ell)`$ and A time $`k/(a-\rho\ell)`$. Multiplying by peer contact rates gives $`R_0=B/d`$. $`R_0`$ compares new peer-initiated users generated by one new user with one replacement user in an otherwise susceptible population, with $`\alpha=0`$. With continuing independent initiation, $`\lambda`$ is positive even at zero use, so the all-S equilibrium disappears and $`R_0`$ below one still allows nonzero prevalence.

## Reduced Jacobian and bifurcation

Use the coordinates $`(U,A,R)`$ in each group, substituting $`S_g=n_g-U_g-A_g-R_g`$. The local diagonal block with $`\lambda_g`$ held fixed is

$$
\begin{pmatrix}
-a_g-\lambda_g&-\lambda_g&\rho-\lambda_g\\
\gamma_g&-b&0\\
\delta_1&\delta_2&-c
\end{pmatrix}.
$$

The first row of block $`(g,j)`$ also receives $`S_g(\beta_{U,g},\beta_{A,g},0)/N`$ for every source group j. This differentiates the force of initiation and incorporates coupling. The reduced calculation restricts perturbations to constant group sizes. In the original four coordinates, summing the compartment equations gives the total-size dynamics. The associated modes describe deviations from the fixed group sizes.

Let peer rates be m times their original values, so $`B=mB_0`$. At $`\alpha=0`$ the threshold is $`m^*=d/B_0`$. At zero use the homogeneous Jacobian is irreducible with nonnegative off-diagonal entries near $`m^*`$. Its dominant eigenvalue is simple and has positive left and right eigenvectors. At the threshold $`(1,k,\ell)`$ is its positive zero eigenvector, hence all other eigenvalues have negative real part. If w and v are left and right eigenvectors there, the derivative of the dominant eigenvalue is $`w^{\mathsf T}J'v/(w^{\mathsf T}v)>0`$, since higher m increases the initiation terms. The center direction is tangent to the nonzero branch and its u slope at $`m^*`$ is $`1/(Hm^*)>0`$. In a center coordinate with first-order scale u, the equation begins with $`z[c_1(m-m^*)+c_2z]`$, since the zero branch persists. The nonzero branch slope gives $`c_2=-c_1Hm^*<0`$. Both coefficients are nonzero, giving a transcritical exchange of stability. The positive branch is stable just above the crossing and the signed continuation is unstable just below it. The branch CSV gives the numerical eigenvalues away from the local proof. Across the sampled physical branch the dominant real part is negative except at the crossing.

With $`\alpha>0`$, the constant term in the equilibrium equation is nonzero, including at $`m^*`$. The physical root is unique, simple, positive and varies smoothly through the former crossing. The plots show the baseline $`\alpha`$ and one-quarter baseline alongside $`\alpha=0`$. These runs distinguish equilibrium sensitivity from a change in the number and stability of branches.

### Coupled heterogeneous threshold

The model keeps a common ratio $`r=\beta_{A,g}/\beta_{U,g}`$ across receiving groups, with both peer rates changed together. Let $`x=(U_{\mathrm{total}}+r A_{\mathrm{total}})/N`$, $`H_g=1+k_g+\ell_g`$, and $`d_g=\mu H_g`$ for each group. At equilibrium $`U_g/n_g=\frac{\alpha_g+\beta_{U,g}x}{d_g+H_g(\alpha_g+\beta_{U,g}x)}`$. Substitute into $`x=\sum_g(n_g/N)(1+r k_g)U_g/n_g`$ to obtain a scalar root problem. With all $`\alpha_g`$ positive the right side is bounded and concave in x, with positive intercept, so it crosses the diagonal once. With $`\alpha=0`$ and $`x>0`$, dividing by x leaves a decreasing function with value $`R_0`$ at zero. The positive branch exists exactly when $`R_0>1`$.

The next-generation matrix among group-labelled new users has entries $`K_{gj}=(n_g/N)\beta_{U,g}(1+r k_j)/d_j`$. The $`n_g`$ factor counts recipients and the j terms reflect time spent in U and A by the source. This outer product has only one possible nonzero eigenvalue, $`\sum_g(n_g/N)(\beta_{U,g}+k_g\beta_{A,g})/d_g`$. This sum depends on how initiation susceptibility and progression occur together. Using mean rates does not in general preserve it. The coupled reduced Jacobian has a simple zero eigenvalue at the threshold and undergoes the same sign change on the substance-free branch in the numerical checks. The tables include the positive branch and its sampled stability. Threshold multipliers for homogeneous → heterogeneous are 1.158 → 1.170 for alcohol, 1.215 → 1.222 for vaping, 1.841 → 1.856 for marijuana, and 4.528 → 4.558 for opioids. All original baseline peer strengths are below their $`\alpha=0`$ thresholds.

[Branch diagram](Bifurcation%20Graphs/PeerThresholds.png) · [Equilibria, eigenvalues, and residuals](Bifurcation%20Tables/Branches.csv) · [Critical rates](Bifurcation%20Tables/Thresholds.csv)

## Four-year expected counts

| Substance | Initial active | Open homogeneous active | Open heterogeneous S / U / A / R | Open heterogeneous active | Fixed heterogeneous active | Open heterogeneous equilibrium active |
|---|---:|---:|---:|---:|---:|---:|
| Alcohol | 610 | 389.4 | 473.3 / 275.5 / 102.1 / 149.0 | 377.6 | 590.9 | 34.74% |
| Vaping | 220 | 293.1 | 661.4 / 138.9 / 145.6 / 54.1 | 284.5 | 499.3 | 30.82% |
| Marijuana | 420 | 250.6 | 605.3 / 188.3 / 55.9 / 150.5 | 244.2 | 407.4 | 22.06% |
| Unprescribed opioids | 45 | 55.8 | 938.2 / 22.6 / 33.0 / 6.2 | 55.6 | 108.7 | 6.24% |

The fixed cohort accumulates more addiction in these runs because the model retains every student through the observation. The open population loses established users and adds susceptible students. Retaining mean risk multipliers leaves approximately similar aggregate open totals, while the student-level results reveal substantial within-substance variation.

[Counts by scenario and risk group](Heterogeneity%20Tables/Year4.csv) · [Trajectories](Heterogeneity%20Tables/Trajectories.csv) · [Individual probabilities, years 1–4](Heterogeneity%20Tables/IndividualProbabilities.csv) · [Four-year comparison graph](Heterogeneity%20Graphs/Year4Comparison.png)

## First passage and occupancy

To find ever use from S, make U absorbing alongside D and integrate the forward equations. To find ever addiction before departure, make A absorbing alongside D. The mass at a protected target counts hits even if the student would have recovered or departed between observations. In the original, unmodified chain, integrating P_SA(t) over time gives expected time in A. The open-population probability of first addiction by year four from S rises from 3.1% to 15.6% across low to high risk for alcohol, 4.8% to 23.4% for vaping, 1.5% to 8.7% for marijuana, and 0.8% to 4.5% for opioids.

For eventual outcomes under changing $`\lambda`$, integrate to 100 years under the open-population model. The residual probability of a future first hit is at most $`e^{-100\mu}`$, and the residual expected A time is at most $`e^{-100\mu}/\mu`$, separate from numerical integration error. For the fixed scenario the finite interval ends at graduation.

At population equilibrium, Q is constant. Partition into transient generator H and exit intensities K. The integrated transient matrix $`F=(-H)^{-1}`$ gives expected time spent in transient states. $`F\mathbf1`$ gives expected time to absorption and $`FK`$ gives absorption probabilities. With D alone absorbing, expected lifetime in college is $`1/\mu`$ and $`F_{SA}`$ gives expected years addicted from S under the equilibrium force. The separate equilibrium-force results approximate the original-student process when the population starts away from equilibrium. From U, however, the states visited before first hitting A or D cannot reach S, so initiation does not enter this first-hit problem even if $`\lambda`$ is time-dependent. The probability is $`\gamma_g/[\mu+\gamma_g+\delta_1-\rho\delta_1/(\mu+\rho)]`$.

For a yearly sampled version, exponentiate the **already modified** absorbing generator, partition the resulting transition matrix into transient T and transient-to-absorbing $`R_d`$, then compute $`N_d=(I-T)^{-1}`$, $`N_d\mathbf1`$ in observation steps and $`N_dR_d`$ for absorption probabilities. The latter agrees with $`FK`$. Sampling the unmodified chain first would miss some addiction events.

[Yearly first passages](Absorption%20Tables/FirstPassage.csv) · [Lifetime and equilibrium calculations](Absorption%20Tables/EquilibriumFundamentals.csv) · [First-addiction graph](Absorption%20Graphs/FirstAddictionFromSusceptible.png)

## Sensitivity and interventions

For an input p, centered elasticity is $`\frac{Y(p(1+h))-Y(p(1-h))}{2hY(p)}`$. The ±20% and ±2% tables compare the original rates and the three high-risk multipliers. Perturbing a high-risk multiplier holds the other groups fixed and can change its population mean. Across the six outputs the greatest absolute difference between estimates was 0.053, so the broad sensitivity patterns persist locally. A normalized elasticity is a relative response to a relative input change. The table's raw difference is in students for counts, percentage points for outcomes expressed as percentages, and probability units for first passage (multiply by 100 for percentage points). For the risk gap, the raw outcome itself is high minus low year-four active prevalence in percentage points.

Turnover strongly shapes year-four addiction across substances. It represents a structural assumption, so it is excluded from the prevention scenarios. Initiation has especially large influence on opioid active use, while progression is the highest-ranked parameter for eventual first addiction starting in U for each substance. These sensitivities motivate separate interventions on initiation and progression as well as peer norming, early cessation, addiction treatment and relapse prevention. We also retain the earlier treatment expansion and combined packages. The same percentage change applies to the groups reached. Changes in universal and high-only coverage therefore involve different numbers of students and can affect untreated groups via peer feedback. Costs and delivery resources are unspecified.

Among individual levers at the tested universal intensities, halving $`\alpha`$ produced the largest year-four active-use reductions in all four substances, from roughly 17.5 fewer opioid users to 61.9 fewer vaping users per 1,000. Reducing $`\gamma`$ by 30% gave the largest year-four addiction reduction for alcohol and marijuana. Halving $`\alpha`$ narrowly led for vaping and led for opioids. Progression prevention led across all four for the two first-passage addiction measures among the individual levers. Treatment accelerates exits from A, so it can substantially reduce current addiction while leaving first addiction from an already casual user unchanged if only $`\delta_2`$ changes. The combined strategy achieved the largest year-four addiction reductions in the full scenario set, with several rates changing together.

[Elasticity comparisons](Heterogeneity%20Tables/SensitivityRankings.csv) · [Heatmaps](Heterogeneity%20Graphs/SensitivityHeatmaps.png) · [Intervention outcomes](Intervention%20Tables/Outcomes.csv) · [Interventions by group](Intervention%20Tables/OutcomesByRisk.csv) · [Addiction reductions](Intervention%20Graphs/AddictionReductions.png)

## Numerical methods and model assessment

SciPy integrates the population and individual systems with adaptive Runge–Kutta, evaluates the scalar equilibrium with a bracketed root solver, and cross-checks equilibria against an independent multivariate root calculation and long integrations. NumPy computes eigenvalues, with an independent finite-difference Jacobian check. The validation also checks stochasticity, Chapman–Kolmogorov composition, first passage, turnover, tighter integration tolerances, and agreement with the homogeneous model and its historical outputs. pandas and Matplotlib write the tables and figures.

The common peer pool assumes homogeneous mixing and omits explicit networks, assortative friendships, and time-varying contacts. Three discrete, persistent risk groups omit within-group variation, changing individual traits, and correlation structures beyond the chosen ordering. Exponential departure is memoryless and unrealistically allows very early or very late departure, while simultaneous graduation is an idealization with no attrition before four years. Four separate models omit co-use, substitution, and shared exposures. S means never used, so recovered students never return to S. Relapse can return them to U. Rates, risk proportions, and starting counts are illustrative and uncertainty in all three matters. Point estimates and elasticity rankings are projections conditional on these inputs. Empirical forecasting would require longitudinal calibration and validation, including agreement on how the study population defines active use, addiction, and recovery.

The strongest mathematical distinction is between a true threshold for peer-only transmission and the smooth positive equilibrium sustained by independent initiation. For the applied question, group variation and enrollment assumptions matter at least as much as a single aggregate prediction. Interventions should be judged on the outcome they target, particularly current addiction versus first addiction.
