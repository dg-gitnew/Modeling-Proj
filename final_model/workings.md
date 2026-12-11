---
title: "Modeling Substance Use Among College Students"
subtitle: "Final mathematical workings · Boston College MATH 4470"
author: "Group project for Professor Slyman"
date: "December 14, 2026"
geometry: margin=0.86in
fontsize: 11pt
colorlinks: true
toc: true
toc-depth: 2
---

# Statement of the problem

How do peer influence, student characteristics and substance-specific rates shape initiation and addiction over four years? Can prevention, early intervention or recovery support change these outcomes? We study alcohol, nicotine vaping, marijuana and unprescribed opioids separately. Two models answer complementary questions. An open-campus SUAR population ODE generates prevalence and peer exposure. A monthly time-inhomogeneous SUAR Markov chain follows a fixed entering cohort through graduation. We model 1,000 campus places and separately follow cohorts of 1,000 students; their denominators match by design, but the individuals and outcomes differ.

# Literature and parameter estimation

Arria et al. followed 1,253 entering students at one mid-Atlantic university. Table 1 reports weighted annual incidence among prior never-users and standard errors. Years 2–4 are aligned with months 12–23, 24–35 and 36–47 after entry. The percentages for marijuana are 12.8%, 10.5%, 7.8%, and for nonmedical prescription analgesics 6.4%, 4.0%, 4.8%. The latter measure is a proxy for our unprescribed opioid category, with imperfect overlap in product and usage definitions. We do not treat it as evidence of modern illicit opioid initiation. The cohort is historical and university-specific. There are no comparable year-of-college initiation targets for alcohol or vaping in this source [@arria2017].

National survey programs such as Monitoring the Future and NSDUH distinguish products, age categories, survey windows and measures of ever or recent use. Their headline prevalence and cross-sectional totals cannot stand in for annual risk among never-users in this entering cohort. We therefore retain alcohol and vaping rates as historical illustrative assumptions. A cigarette-era estimate of nicotine dependence does not supply a vaping-specific progression rate. The NESARC progression paper uses retrospective event histories since first use and DSM-IV dependence, rather than college-month transitions conditional on our current $U$ state. It reports cumulative dependence probabilities of 67.5% for nicotine, 22.7% for alcohol and 8.9% for cannabis in the lifetime-user subgroups. Half the observed dependence cases occurred by roughly 27, 13 and 5 years after onset, respectively. These contrasts motivate separate rates, but neither the risk set nor the timescale matches our monthly college model. The remission paper reports lifetime cumulative remission of 83.7% for nicotine, 90.6% for alcohol and 97.2% for cannabis, and approximately 26, 14 and 6 years until half the cases remitted, respectively. This uses dependence histories in U.S. adults and a much longer observation period. Our $R$ state includes cessation from casual use and permits relapse next month, so direct conversion from diagnostic remission would require a different risk-set definition. Neither paper estimates our $\gamma$ or $\delta_2$ [@mtf; @nsduh; @progression; @remission].

Pinchevsky et al. distinguish marijuana exposure opportunity from initiation and examine parent and peer predictors among college students. The study motivates a peer term without giving the model's causal $\beta_U$ or $\beta_A$ separately. Welsh et al. describe campus treatment barriers including cost and confidentiality. We represent access as a scenario multiplier on recovery and use the PTTC screening and referral context to motivate interventions [@pinchevsky; @welsh2019; @pttc].

## Fit targets and restrictions

For a first event with constant hazard $r$ and no competing events, $\dot s=-rs$ gives $p=1-e^{-rT}$ and $r=-\log(1-p)/T$. At one year, 12.8% implies $r\approx0.137$ per year. The equivalent constant monthly probability is $1-(1-p)^{1/12}$. This is a total rate. Using it as independent initiation and adding a peer term would overstate total exposure.

For each of marijuana and the opioid proxy we fit one scalar $c$ multiplying the historical triple $(\alpha,\beta_U,\beta_A)$, keeping all internal ratios fixed. Each trial $c$ recomputes the population path and monthly probabilities. Let $w_g$ denote the share of the initially susceptible cohort in group $g$, and $z_{g,m}=\prod_{n=0}^{m-1}(1-h\lambda_{g,n})$ the probability of still being susceptible. The model incidence conditional on being susceptible at month $m$ is
$$
\begin{aligned}
\widehat y_m(c)
&=\sum_g \frac{w_g z_{g,m}}{\sum_j w_jz_{j,m}}
 \left[1-\prod_{n=m}^{m+11}(1-h\lambda_{g,n})\right]\\
&=1-\frac{\sum_g w_g z_{g,m+12}}{\sum_g w_g z_{g,m}}.
\end{aligned}
$$
The second line follows by writing $z_{g,m+12}=z_{g,m}\prod_{n=m}^{m+11}(1-h\lambda_{g,n})$. Fixed initial weights would be inappropriate after selection by earlier initiation. Equal $w_g$ at entry follows from our equal group sizes and initial mixtures.

With the reported annual standard errors $\sigma_m$ as weights, minimize
$$
L(c)=\sum_{m=12,24}\frac{(\widehat y_m(c)-y_m)^2}{\sigma_m^2}.
$$
The diagonal weights do not model correlations between consecutive study years. SciPy bounded least squares uses four starts and requires all fitted monthly matrices to be valid. The search bounds are 0.01 to 5 (or tighter if stochasticity requires it). Independently withheld Year 4 is an out-of-fit check within the same cohort, not external validation. We fit no separate peer coefficient or progression, cessation, recovery, relapse, turnover or initial mix. The one-dimensional fit is conditional on the fixed ratios and these assumptions; near-identical multi-start optima do not identify the individual components.

# Population SUAR model

$S$ denotes never-use, $U$ casual use, $A$ model addiction, and $R$ cessation or recovery. The rate $\lambda(t)=\alpha+\beta_U U(t)/N+\beta_A A(t)/N$ drives initiation. An edge at per-person rate $q$ contributes $q$ times the origin count, with opposite signs for origin and destination. The edges are $S\to U$, $U\to A$, $U\to R$, $A\to R$, and $R\to U$ at $\lambda,\gamma,\delta_1,\delta_2,\rho$ respectively. Departures occur at rate $\mu$ per person and susceptible entrants arrive at rate $\mu N$. Divide the resulting balances by $N$ to get
$$
\begin{aligned}
s' &= \mu-(\mu+\lambda)s,\\
u' &= \lambda s+\rho r-(\mu+\gamma+\delta_1)u,\\
a' &= \gamma u-(\mu+\delta_2)a,\\
r' &= \delta_1u+\delta_2a-(\mu+\rho)r.
\end{aligned}
$$
The sum obeys $m'=\mu(1-m)$ and remains one from the prescribed start. On each boundary where a compartment vanishes its negative outflows vanish too, with only nonnegative inflows. The feasible simplex is invariant and compact. The closed comparison sets $\mu=0$; the primary open campus uses $\mu=0.25$ per year, implying a mean four-year stay under exponential departure. That law allows departures before and after four years.

## Equilibrium and threshold

Set $k=\gamma/(\mu+\delta_2)$, $\ell=(\delta_1+\delta_2k)/(\mu+\rho)$ and $H=1+k+\ell$. The $a$ and $r$ balances give $a^*=ku^*$, $r^*=\ell u^*$ and conservation gives $s^*=1-Hu^*$. Summing the $u,a,r$ equations at equilibrium cancels their internal flows and yields $\lambda^*s^*=\mu H u^*$. With $B=\beta_U+k\beta_A$ this becomes
$$
\begin{aligned}
0&=(\alpha+B u^*)(1-Hu^*)-\mu H u^*,\\
0&=HB(u^*)^2+(\mu H+H\alpha-B)u^*-\alpha.
\end{aligned}
$$
For $B,\alpha>0$, write $C=\mu H+H\alpha-B$ and solve $u^*=(-C\pm\sqrt{C^2+4HB\alpha})/(2HB)$. The roots have opposite signs; the polynomial goes from negative at zero to positive at $1/H$, giving a unique simple physical root. When $B=0$ solve the linear equation. For $\alpha=0$ the zero-use solution persists and the second root is $(B-\mu H)/(HB)$. Scaling peer rates by $b$ puts the crossing at $b^*=\mu H/B$.

The peer-only reproduction number counts initiation generated by one new $U$ entrant at the all-susceptible state. Let $d_U=\mu+\gamma+\delta_1$, $d_A=\mu+\delta_2$, $d_R=\mu+\rho$. A $U$ visit lasts $1/d_U$ on average and returns after recovery with probability $\rho(\delta_1+\gamma\delta_2/d_A)/(d_Ud_R)=\rho\ell/d_U$. A geometric sum gives total mean $U$ time $1/(d_U-\rho\ell)$ and $A$ time $k/(d_U-\rho\ell)$. Summing the equilibrium flows gives $d_U-\rho\ell=\mu H$. Thus $R_0=B/(\mu H)$ and $b^*=1/R_0$.

## Jacobian and transcritical exchange

Eliminate $s=1-u-a-r$. The product rule gives $\partial_u(\lambda s)=\beta_U s-\lambda$, $\partial_a(\lambda s)=\beta_A s-\lambda$ and $\partial_r(\lambda s)=-\lambda$. The reduced Jacobian is
$$
J=\begin{pmatrix}
\beta_U s-\lambda-d_U&\beta_A s-\lambda&\rho-\lambda\\
\gamma&-d_A&0\\
\delta_1&\delta_2&-d_R
\end{pmatrix}.
$$
At zero use and $\alpha=0$, expanding $\det(\xi I-J)$ along the first row gives
$$
(\xi+d_U-b\beta_U)(\xi+d_A)(\xi+d_R)
-b\beta_A\gamma(\xi+d_R)
-\rho[\gamma\delta_2+(\xi+d_A)\delta_1].
$$
Its constant term is $d_A d_R(\mu H-bB)$. At the crossing the simple zero eigenvector is $(1,k,\ell)^{\mathsf T}>0$. Adding a large diagonal shift gives an irreducible nonnegative matrix with positive diagonal, so its Perron eigenvalue is simple and other real parts lie below it. Shifting back gives stable transverse directions. Positive left and right eigenvectors $w,v$ give $\xi'(b^*)=w^{\mathsf T}J'(b^*)v/(w^{\mathsf T}v)>0$ as the peer terms increase. The nonzero branch has slope $1/(Hb^*)$ at the crossing. The center equation has a factor $z$ from the persistent zero branch and leading form $z[c_1(b-b^*)+c_2z]$. Here $c_1=\xi'(b^*)>0$ and $c_2=-c_1Hb^*<0$ by the branch slope. Thus stability exchanges locally, and only the nonnegative side of the nonzero branch is physically admissible. With positive independent initiation $s'= -\alpha$ at the former all-$S$ point, so this bifurcation is not a claim about the positive-initiation response curve.

# Monthly individual model

State order is $S,U,A,R$ with no departure before graduation. Four groups cross peer sensitivity and recovery access. Each of 250 students per group has the same initial mix in expectation. Peer susceptibility scales both peer coefficients and access scales $\delta_2$ by 0.75 or 1.25. These are centered hypothetical inputs, not effects of income. For $h=1/12$ and $t_n=nh$, the open-campus trajectory generates $u(t_n),a(t_n)$, from which $\lambda_{g,n}=\alpha_g+\beta_{U,g}u(t_n)+\beta_{A,g}a(t_n)$. No student draws feed back to the ODE.

$$
P_{g,n}=\begin{pmatrix}
1-h\lambda_{g,n}&h\lambda_{g,n}&0&0\\
0&1-h(\gamma_g+\delta_{1,g})&h\gamma_g&h\delta_{1,g}\\
0&0&1-h\delta_{2,g}&h\delta_{2,g}\\
0&h\rho_g&0&1-h\rho_g
\end{pmatrix}.
$$
The construction assigns $hq$ to an allowed edge and the remaining probability to staying. It is first-order, omitting within-month multiple transitions. Its rows sum to one algebraically; nonnegative rates and $h$ times every total exit rate at most one ensure stochasticity. Every generated matrix is checked without clipping. The weekly comparison shortens the observation grid and changes the first-order approximation; effects on visit-based outcomes can reflect both changes.

Let $\phi_{g,n}$ be a row of current-state probabilities. By total probability, $\phi_{g,n+1}^j=\sum_i\phi_{g,n}^i P_{g,n}(i,j)$ because the distribution of the next state depends on current state, group and month. Iterating gives $\phi_{g,n+t}=\phi_{g,n}P_{g,n}\cdots P_{g,n+t-1}$. Induction follows by multiplying by $P_{g,n+t}$ on the right. If each month uses the same matrix this reduces to homogeneous Chapman--Kolmogorov and powers. In general matrix order matters.

## First use, addiction, and waiting time

From $S$ no returns are possible, so first use is one minus survival in $S$. For first addiction replace the $A$ row of each $P_n$ by its identity row. The modified process has the original transition law up to the first visit, and then remains in $A$. Its endpoint component $\widetilde\phi_n^A$ equals $F_n=\Pr(T_A\le n)$. Starting outside $A$, $F_0=0$, and partitioning events gives $f_n=F_n-F_{n-1}=\Pr(T_A=n)$. These masses sum to $F_{48}$; if it is positive,
$$
\mathbb E[T_A\mid T_A\le48]=\frac{\sum_{n=1}^{48} n f_n}{F_{48}}.
$$
If $F_{48}=0$, the conditional mean is undefined. From an initial $A$ state the existing episode has hit time zero; we do not report it as a new first hit. For the ordinary restricted wait, write $\min(T_A,48)=\sum_{n=0}^{47}\mathbf 1_{\{T_A>n\}}$ pathwise and take expectations to obtain $\sum_{n=0}^{47}(1-F_n)$. Recovery from $A$ and relapse from $R$ use the respective stopped targets and the same conditional-time calculation beginning at month zero.

## Occupation, episodes, and the transient fundamental matrix

Under the original matrices, additive month-start rewards give $\mathbb E M_j=\sum_{n=0}^{47}\phi_n^j$. Every term assigns each month to exactly one state, so the sum over states is 48. Since trajectories that never visit $A$ contribute zero occupation, $\mathbb E[M_A\mid \text{ever }A]=\mathbb E[M_A]/F_{48}$ for positive $F_{48}$. The endpoint can be the first hit and contribute zero month-start occupation. For transitions, use the indicator of $(X_n,X_{n+1})=(i,j)$ and condition on $X_n$ to get $\mathbb EC_{ij}=\sum_n\phi_n^iP_n(i,j)$. We report entries $U\to A$, recoveries $A\to R$, relapses $R\to U$ and cessations $U\to R$. An initial $A$ is an existing episode.

For a stopped process let $T_n$ be the transient submatrix and $K_n$ its exit block. Beginning transient, surviving to month $n$ in a transient state has probability matrix $L_n=T_0\cdots T_{n-1}$, by induction with $L_0=I$. Summing visits gives $N_{48}=\sum_{n=0}^{47}L_n$. The absorbing probability by 48 sums disjoint first exits, $B_{48}=\sum_{n=0}^{47}L_nK_n$. Their row sums agree with restricted time and hit probabilities respectively after the appropriate multiplication. Shift all indices for a later start. If $T_n$ is constant and transient forever in the mathematical limit, the finite geometric sums satisfy $(I-T)\sum_{n=0}^{m-1}T^n=I-T^m$; if $\rho(T)<1$ this tends to the usual inverse. The infinite homogeneous inverse is inapplicable to the current variable matrices.

# Simulation, intervention, and sensitivity

Draw a starting state from the shared initial distribution, then an independent uniform random number each month and select the first row cumulative probability above it. For each substance we retain the first cohort's paths and repeat 150 cohorts, with 250 independent draws within each of four fixed strata. For binary events, independence gives $\mathbb E C=\sum_i p_i$ and $\operatorname{Var}(C)=\sum_i p_i(1-p_i)$ even when group probabilities differ. Average repeated counts for a Monte Carlo estimate, divide the observed cohort standard deviation by $\sqrt{150}$ for the Monte Carlo standard error, and use an approximate normal interval for that mean. Empirical 2.5% and 97.5% cohort quantiles describe variation of an individual repeated cohort. Apply the same repeated-sample standard error to cohort mean occupation. Both quantify simulation uncertainty conditional on the parameters.

We compare a common 20% or 40% reduction of the initiation mechanism, the same reductions in progression, and recovery support that increases $\delta_2$ by 20% or 40% while reducing relapse by half that fraction. Individual-only runs retain the original external peer trajectory. Campus-and-individual runs change the population rates first, then feed the revised trajectory and corresponding individual rates through the ordinary one-way coupling. Targeted recovery support changes individual rates only for the low-access strata. There are no program costs or measured effects.

For rate $\theta$ and baseline outcome $Y$, approximate elasticity by $[Y(1.2\theta)-Y(0.8\theta)]/(0.4Y)$. This follows by estimating $Y'$ with the centered difference of step $.2\theta$ and multiplying by $\theta/Y$. Record absolute differences and leave elasticity undefined when the outcome is effectively zero. Recompute trajectories as needed, vary turnover, initial conditions, group factors and timing, and compare frozen peers with the primary ordered exposure. The 20% experiments are scenario variations rather than sampling uncertainty for the fitted scales.

# Results, interpretation and assessment

<<RESULTS>>

We distinguish first observed addiction by graduation, time to first hit among students who have a hit, and expected months in addiction across all students of a starting type. Conditional hitting time is not a comparison of lifetime duration. Even with low overall use, a substance can pose a high progression risk in the group already using. Recovery support can reduce persistence without changing pre-addiction transitions unless it also changes relapse from prior cessation or peer exposure. Simulations verify the computational method under the inputs. Historical intake, assumed rates and group modifiers, omitted peer networks, separate substance analyses, and the approximate opioid study proxy all limit empirical interpretation.

# References
