---
title: "Modeling Substance Use Among College Students"
subtitle: "MATH 4470 Mathematical Modeling · Boston College"
author: "Final group project for Professor Slyman"
date: "December 14, 2026"
geometry: margin=0.9in
fontsize: 11pt
colorlinks: true
toc: true
toc-depth: 2
---

# Research question and model design

How do peer influence, substance-specific rates, and recovery access shape use in a college of 1,000 students? How do these mechanisms affect an individual's chance of becoming addicted or the time they spend addicted? We apply two models to alcohol, nicotine vaping, marijuana, and unprescribed opioid use. A homogeneous SUAR ordinary differential equation (ODE) tracks an open campus. A four-state discrete-time Markov chain (DTMC) tracks a fixed student cohort through 48 monthly transitions. Each substance has its own analysis. Outcomes across substances cannot be added to count unique students.

The December 11 office-hours revision keeps the individual transition probabilities constant within a substance and income group. An ODE describes campus counts and supplies a representative peer environment. The individual output is a path of categorical states, simulated by repeated random draws. Earlier SUARD probability ODEs remain an appendix and an audit, with random departure rather than fixed graduation.

# Evidence and parameters

Arria and colleagues followed 1,253 initially enrolled students at a mid-Atlantic university for eight years. Their measures include annual prevalence, cumulative prevalence and incidence, and marijuana was the most commonly used of the drugs they assessed. The paper helps establish that exposure and patterns differ across substances and over time. Its measures do not identify a progression or recovery hazard for this model. Welsh and colleagues review campus peer pressures and treatment barriers including confidentiality and finances. The PTTC resource describes campus intervention approaches including screening and referral. Neither source identifies a treatment multiplier or income-specific hazard for this cohort [@arria2017; @welsh2019; @pttc].

We retained the historical rates and initial states as hypothetical scenarios. Here initiation means first entry to casual use, current active use means $U+A$, and addiction is the model's $A$ classification. A survey measure of recent use and a clinical substance use disorder diagnosis have different definitions. Cessation from $U$, recovery from $A$, and relapse from $R$ are separate transitions.

If a constant hazard $\lambda$ for a single first event produces cumulative probability $p$ over $T$ years with adequate follow-up, the event-free probability obeys $s'=-\lambda s$. Thus $1-p=e^{-\lambda T}$ and $\lambda=-\log(1-p)/T$. Competing events, changing exposure and repeated episodes require additional assumptions. We do not apply this conversion to prevalence or estimate hazards from the cited studies.

We split the modeled cohort equally between lower- and higher-income students as a controlled design. It is not an estimate of the college's income distribution. Both groups use the same initial distribution and rates other than addiction recovery, scaled by 0.75 and 1.25, respectively. These modifiers represent a hypothesized treatment-access gap and are varied in the sensitivity analysis. Income does not change baseline initiation or progression. Group differences here follow from this design and establish no real-world causal relationship.

# Population dynamics and stability

We write $s=S/N,\ u=U/N,\ a=A/N,\ r=R/N$ and $\lambda=\alpha+\beta_U u+\beta_A a$. The normalized balances are

$$
\begin{aligned}
s'&=\mu-(\mu+\lambda)s, & u'&=\lambda s+\rho r-(\mu+\gamma+\delta_1)u,\\
a'&=\gamma u-(\mu+\delta_2)a, & r'&=\delta_1u+\delta_2a-(\mu+\rho)r.
\end{aligned}
$$

Multiplication by $N$ gives the count equations. Internal inflows and outflows cancel, so the total fraction satisfies $m'=\mu(1-m)$ and stays one when initialized at one. At each coordinate face the outward loss terms vanish and remaining inflows are nonnegative. The nonnegative simplex is invariant and bounded. Turnover $\mu=0.25$ per year implies mean residence four years with exponentially distributed departure, so about 63.2% of original students depart by year four. The closed comparison sets $\mu=0$ until the four-year observation. We also run an open campus starting entirely susceptible to distinguish initial conditions from persistent equilibrium.

Let $k=\gamma/(\mu+\delta_2)$, $\ell=(\delta_1+\delta_2k)/(\mu+\rho)$, $H=1+k+\ell$, and $B=\beta_U+k\beta_A$. At equilibrium, $a^*=ku^*$, $r^*=\ell u^*$, and $s^*=1-Hu^*$. The active and recovered balances together give $\lambda^*s^*=\mu H u^*$. Substituting gives
$$
HB(u^*)^2+(\mu H+H\alpha-B)u^*-\alpha=0.
$$
For positive independent initiation, the physical root lies in $(0,1/H)$ and varies smoothly. With $\alpha=0$ the zero branch persists and the second branch is $(B-\mu H)/(HB)$. Scaling both peer coefficients by $b$ gives critical $b^*=\mu H/B$ at baseline $B$. The return-to-use geometric-series derivation in the appendix gives $R_0=B/(\mu H)$. This is the peer-only reproduction number.

The reduced Jacobian uses $(U,A,R)$ with $S=N-U-A-R$. The all-susceptible branch has one simple eigenvalue crossing zero with positive slope as $b$ increases through $b^*$. The positive-use branch emerges to the right with the opposite stability locally. The appendix derives the characteristic polynomial and transcritical normal form. A positive $\alpha$ removes the all-susceptible equilibrium, so its response curve is a separate sensitivity experiment.

# A monthly individual model

## From SIR to conditional transitions

In closed SIR, a uniformly selected person's susceptible probability is $S(t)/N$. With no returns to $S$, conditioning on being susceptible at $x$ gives the probability of remaining susceptible by $x+t$ as $S(x+t)/S(x)$. Its short-interval derivative yields the infection hazard. The appendix shows the expansion with little-$o$ remainders and explains why entry into $S$ through replacement invalidates the simple ratio for one original campus student.

## Constant transition matrices from yearly rates

We average the open-campus fractions over four years, then freeze $\bar\lambda=\alpha+\beta_U\bar u+\beta_A\bar a$. This connects the models in one direction. Student draws do not update the campus trajectory. Initial and equilibrium prevalence are alternative environments. Each group uses monthly $\Delta=1/12$ year and a rate matrix with no departure:
$$
Q=\begin{pmatrix}
-\bar\lambda&\bar\lambda&0&0\\
0&-(\gamma+\delta_1)&\gamma&\delta_1\\
0&0&-\delta_2&\delta_2\\
0&\rho&0&-\rho
\end{pmatrix}.
$$
For a short interval, direct transitions have probability $q_{ij}\Delta+o(\Delta)$. The first-order matrix expanded is
$$
I+\Delta Q=\begin{pmatrix}
1-\Delta\bar\lambda&\Delta\bar\lambda&0&0\\
0&1-\Delta(\gamma+\delta_1)&\Delta\gamma&\Delta\delta_1\\
0&0&1-\Delta\delta_2&\Delta\delta_2\\
0&\Delta\rho&0&1-\Delta\rho
\end{pmatrix}.
$$
Its rows sum to one, and its entries are nonnegative if $\Delta$ times the maximum exit rate is at most one. Its one-step error is order $\Delta^2$ for fixed $Q$. Differentiating the convergent series $e^{tQ}=\sum_{k\ge0}(tQ)^k/k!$ termwise shows it solves $P'=PQ,\ P(0)=I$. We use $P=e^{\Delta Q}$ from SciPy, treating $P$ as the constant monthly DTMC matrix. To see stochasticity, pick $\nu$ at least the maximum exit rate. Then $L=I+Q/\nu$ is stochastic and $e^{\Delta Q}=e^{-\Delta\nu}\sum_k(\Delta\nu)^k L^k/k!$ is a mixture of stochastic matrices. Within-month paths with several jumps can give positive entries where $Q$ has zeros.

For total exit hazard $r_i=\sum_{j\ne i}q_{ij}$, survival in the original state without a jump is $e^{-r_i t}$. The first jump to $j$ by $\Delta$ has probability $\int_0^\Delta q_{ij} e^{-r_i t}dt=(q_{ij}/r_i)(1-e^{-r_i\Delta})$ if $r_i>0$. Later jumps within the interval can change the endpoint. For a single outgoing edge this reduces to $1-e^{-r_i\Delta}$.

## Chapman--Kolmogorov and simulation

Conditioning on $X_m=k$ gives $p_{ij}^{(m+n)}=\sum_k p_{ik}^{(m)}p_{kj}^{(n)}$. Time homogeneity gives the second factor independent of $m$. Starting with $P^{(0)}=I$, multiplying by $P$ inductively gives $P^{(n)}=P^n$ and $\mathbf p_n=\mathbf p_0P^n$. For the professor's illustrative three-state row $(.8,.2,0)$ and second column $(.2,.7,.1)^{\mathsf T}$, the two-step probability is $.8(.2)+.2(.7)=.30$. These are classroom example numbers.

For each of 500 students per group, draw the initial state from that substance's initial mix. At each month, form cumulative sums of the row for the current state. Draw an independent uniform value and take the first cumulative sum strictly above it. For the illustrative row $(.8,.2,0)$, a draw of .83 selects the second state. Save the month-zero state and the 48 subsequent states. We use a fixed seed and generate 150 independent 1,000-person cohorts per substance. The first cohort is the stored path demonstration. Conditional summaries from $S$ and $U$ select paths with those initial states. Cohort-count distributions quantify repeated-cohort variation.

For a binary path event with independent indicators $I_k$, averaging over $M$ paths gives $\widehat p=M^{-1}\sum I_k$ and $\operatorname{Var}(\widehat p)=p(1-p)/M$ by independence. We provide plug-in Monte Carlo standard errors and 95% Wilson intervals for binary estimates. The Wilson interval inverts the binomial score inequality $|\widehat p-p|\le 1.96\sqrt{p(1-p)/M}$. For time durations we use the sample standard deviation divided by $\sqrt M$, and a normal interval. These reflect finite simulation noise conditional on the inputs. They do not measure uncertainty in the model or the chosen rates.

# Individual outputs and interventions

The graduation endpoint is $(P^{48})_{iA}$. To calculate first addiction observed by month 48, replace row $A$ with its identity row. The altered and original chains have identical prefix probabilities up to the first visit to $A$. The modified chain stays there afterwards, so its endpoint $A$ is exactly the event of any observed visit. The definition includes month zero for an initial $A$ student. The initiation probability from $S$ is $1-(P^{48})_{SS}$, because all exits from $S$ pass through initiation and no state returns there. The companion table also reports observed visits to $U$. First observed recovery from $A$ uses target $R$, and first observed relapse from $R$ uses target $U$. Continuous first addiction is computed separately by zeroing the $A$ exit rates before exponentiation. An episode beginning and ending between observations can be missed when absorption is applied after sampling.

Define the months spent in state $j$ by $\sum_{k=0}^{47}\mathbf 1_{\{X_k=j\}}$. Its expectation is $\sum_{k=0}^{47}(P^k)_{ij}$ and the four states total 48 months. The convention credits the state at the start of each interval, with no additional time credited to the graduation endpoint. Active months sum the $U$ and $A$ durations. Occupation includes zero for paths that never enter the state. The expected number of sampled transitions $j\to k$ equals $\sum_{m=0}^{47}(P^m)_{ij}P_{jk}$ by conditioning at month $m$. We sum entries into $A$ from other states to estimate addiction episodes at monthly resolution.

The help-center scenario applies recovery multiplier $1+c$ and relapse multiplier $1-0.4c$ to covered students, with $c=0.25,0.5,1$. The universal comparison covers both income groups. The targeted comparison covers only the lower-income group, with identical initial assumptions and baseline peer environment. At $c=0.5$ this is 50% faster addiction recovery and 20% lower relapse hazard among those covered. These are controlled mathematical comparisons, and coverage scenarios use different resources. Improved recovery alone leaves continuous first addiction unchanged at fixed force, because it changes exits only after addiction. A monthly observed hit can change if episodes become shorter. Relapse support can change first addiction through the pre-addiction cessation and return loop. In the campus intervention, rates change at the population level, allowing additional feedback through changing use prevalence.

# Sensitivity and assessment

For a nonzero outcome, a symmetric rate perturbation approximates $\theta Y'(\theta)/Y(\theta)$ by $[Y(1.2\theta)-Y(0.8\theta)]/[0.4Y(\theta)]$. At zero rates or tiny outcomes, relative changes are ill-defined or unstable. Report an absolute change in that case. The population and individual sensitivity tables use separate outcomes. The perturbation of individual recovery also tests each income group's applicable recovery modifier. Changes in the baseline gap can be obtained by differencing the two groups’ outcomes. We also compare three frozen peer environments, weekly/monthly/quarterly/annual observations, different starting mixes, and month-specific peers, holding other assumptions fixed.

Peer mixing is homogeneous, with no friendship or polysubstance model. Income categories are broad and only proxy an illustrative recovery-access mechanism. $A$ is not epidemiological diagnosis. The open and closed populations answer different questions. Our results are conditional scenarios, with the direction and magnitude depending on rates, measurement intervals and initial states. Screening and support are plausible interventions, but these simulations do not estimate their real-world effect.

# Numerical results and verification

<<RESULTS>>

# Reproducibility

The analysis uses NumPy, SciPy's adaptive ODE solver and matrix exponential, pandas, and Matplotlib. Run the model and tests from the repository root. CSVs give every population trajectory and scenario, all matrix rows, results by starting state and group, and the Monte Carlo summaries and paths. The report and presentation use those same tables. The previous heterogeneous risk model, NotebookLM material and its historical outputs remain available as context and alternatives.
