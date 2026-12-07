# SUAR/SUARD derivations and worked calculations

These are the written workings for the project. The [model write-up](MODEL_WRITEUP.md) discusses the results and assumptions. The [companion notebook](suard_analysis.ipynb) reproduces the worked numerical comparison.

## 1. Start with the SIR population model

Consider a closed population of size $`N`$. Each susceptible person experiences infection at rate $`\beta I(t)/N`$. Multiplying by $`S(t)`$ gives the total flow out of $`S`$. Each infected person recovers at rate $`\gamma_{\mathrm{SIR}}`$.

$$
\begin{aligned}
S'&=-\beta SI/N,\\
I'&=\beta SI/N-\gamma_{\mathrm{SIR}}I,\\
R'&=\gamma_{\mathrm{SIR}}I.
\end{aligned}
$$

Adding gives $`(S+I+R)'=0`$, so $`S+I+R=N`$. For a uniformly chosen person, $`s(t)=\Pr(X(t)=S)=S(t)/N`$ is a marginal probability. To track someone whose starting state is known, define

$$
{}_tP_x^{ij}=\Pr\bigl(X(x+t)=j\mid X(x)=i\bigr).
$$

Here $`x`$ is the starting time on the population clock and $`t`$ is elapsed time. In particular, $`{}_tP_0^{SI}=\Pr(X(t)=I\mid X(0)=S)`$. For a student who enrolls at calendar time $`x`$, the rate at tenure $`t`$ uses the population at $`x+t`$.

In closed SIR, anyone susceptible at $`x+t`$ must also have been susceptible at $`x`$. For $`s(x)>0`$ this gives

$$
{}_tP_x^{SS}
=\frac{\Pr(X(x+t)=S,\ X(x)=S)}{\Pr(X(x)=S)}
=\frac{s(x+t)}{s(x)}.
$$

This argument works for a fixed cohort with no return to $`S`$. In the open college model, replacement adds new individuals to $`S(t)`$, so the population ratio can no longer give the stay probability of an original student.

## 2. From short-time probabilities to intensities

A remainder $`r(h)=o(h)`$ satisfies $`r(h)/h\to0`$ as $`h\to0^+`$. The definition of the derivative gives

$$
\frac{f(y+h)-f(y)}h\longrightarrow f'(y)
\quad\Longrightarrow\quad
f(y+h)=f(y)+f'(y)h+o(h).
$$

In other words, $`f'(y)h`$ approximates the increment to first order. Put $`y=x+t`$. For fixed $`s(y)>0`$ dividing an $`o(h)`$ term by $`s(y)`$ leaves an $`o(h)`$ term since $`r(h)/(h\,s(y))\to0`$. Applying the expansion gives

$$
\begin{aligned}
{}_hP_y^{SS}
&=\frac{s(y+h)}{s(y)}
 =1+\frac{s'(y)}{s(y)}h+o(h)
 =1-\lambda_{SI}(y)h+o(h),\\
\lambda_{SI}(y)&=-\frac{s'(y)}{s(y)}=\frac{\beta I(y)}{N}.
\end{aligned}
$$

Assume finite, continuous hazards near $`y`$ and that two or more jumps in time $`h`$ have probability $`o(h)`$. In SIR only $`S\to I`$ is a direct exit. A path $`S\to I\to R`$ takes two jumps, so $`{}_hP_y^{SR}=o(h)`$ and

$$
{}_hP_y^{SI}=1-{}_hP_y^{SS}-{}_hP_y^{SR}
=\lambda_{SI}(y)h+o(h).
$$

The stay probability starts at one with a negative first-order term. The jump probability starts at zero with a positive first-order term. We assume the Markov property given the current state and time and, in the college model, fixed risk group.

## 3. Build the SUAR population equations

Use $`S`$ for never used, $`U`$ for casual use, $`A`$ for addiction, and $`R`$ for cessation or recovery. The homogeneous initiation intensity is $`\lambda=\alpha+\beta_U U/N+\beta_A A/N`$. Multiplying by $`S`$ gives total initiation. Independent initiation $`\alpha`$ is present even at zero use, while the other terms depend on peer prevalence. The remaining per-person rates govern progression $`U\to A`$ at $`\gamma`$, cessation $`U\to R`$ at $`\delta_1`$, recovery $`A\to R`$ at $`\delta_2`$, and relapse $`R\to U`$ at $`\rho`$. Each state loses enrolled people at rate $`\mu`$ per person. Replacement brings susceptible people in at total rate $`\mu N`$.

$$
\begin{aligned}
S'&=\mu N-\mu S-\lambda S,\\
U'&=\lambda S+\rho R-\mu U-\gamma U-\delta_1 U,\\
A'&=\gamma U-\mu A-\delta_2 A,\\
R'&=\delta_1 U+\delta_2 A-\mu R-\rho R.
\end{aligned}
$$

Internal flows cancel on addition. With $`M=S+U+A+R`$ we obtain $`M'=\mu(N-M)`$ and hence $`M(t)=N+(M(0)-N)e^{-\mu t}`$. A college starting with $`N`$ stays at $`N`$.

For risk groups of sizes $`n_g=300,500,200`$, let $`U_\Sigma=\sum_g U_g`$, $`A_\Sigma=\sum_g A_g`$. Group multipliers rescale $`\alpha,\gamma`$ and both peer coefficients. Applying the same multiplier to both peer coefficients keeps their ratio fixed. The coupled equations are

$$
\begin{aligned}
\lambda_g&=\alpha_g+\beta_{U,g}U_\Sigma/N+\beta_{A,g}A_\Sigma/N,\\
S'_g&=\mu n_g-(\mu+\lambda_g)S_g,\\
U'_g&=\lambda_gS_g+\rho R_g-(\mu+\gamma_g+\delta_1)U_g,\\
A'_g&=\gamma_gU_g-(\mu+\delta_2)A_g,\\
R'_g&=\delta_1U_g+\delta_2A_g-(\mu+\rho)R_g .
\end{aligned}
$$

The same cancellation gives $`M'_g=\mu(n_g-M_g)`$. Allocate each initial compartment $`J`$ by $`J_g(0)=n_gJ(0)/N`$, preserving its aggregate count. If all multipliers are one, substituting $`J_g(t)=n_gJ(t)/N`$ satisfies the group equations and initial condition, so the aggregate equals the homogeneous solution. For the fixed cohort set $`\mu=0`$ through the observation just before graduation. [Rates and group multipliers](Heterogeneity%20Tables/Parameters.csv)

## 4. Reparameterize for an individual

A tracked student can depart to $`D`$. Replacement belongs to the population equations because it describes a different person. For a tracked susceptible student the direct competing hazards are $`\lambda_g(t)`$ and $`\mu`$, giving

$$
{}_hP_t^{SU}=\lambda_g(t)h+o(h),\qquad
{}_hP_t^{SD}=\mu h+o(h),\qquad
{}_hP_t^{SS}=1-(\lambda_g(t)+\mu)h+o(h).
$$

List the direct hazards off the diagonal and use the negative sum of outgoing hazards on the diagonal. In state order $`(S,U,A,R,D)`$,

$$
Q_g(t)=\begin{pmatrix}
-(\lambda_g(t)+\mu)&\lambda_g(t)&0&0&\mu\\
0&-(\gamma_g+\delta_1+\mu)&\gamma_g&\delta_1&\mu\\
0&0&-(\delta_2+\mu)&\delta_2&\mu\\
0&\rho&0&-(\rho+\mu)&\mu\\
0&0&0&0&0
\end{pmatrix}.
$$

### A small example worked by hand

Start in $`A`$ and stop at the first exit from $`A`$. The only possible first exits are recovery and departure.

~~~mermaid
flowchart LR
    A["A · addicted at observation"] -->|Recovery| R["R · first recovery"]
    A -->|Departure| D["D · departure"]
~~~

Write $`a(t),r(t),d(t)`$ for the probabilities of still being in $`A`$, having first recovered, and having departed before recovery in this stopped model. They start at $`(1,0,0)`$, and

$$
\begin{aligned}
a'&=-(\delta_2+\mu)a,& a(t)&=e^{-(\delta_2+\mu)t},\\
r'&=\delta_2 a,& r(t)&=\int_0^t\delta_2 e^{-(\delta_2+\mu)v}\,dv
=\frac{\delta_2}{\delta_2+\mu}(1-e^{-(\delta_2+\mu)t}),\\
d'&=\mu a,& d(t)&=\frac{\mu}{\delta_2+\mu}(1-e^{-(\delta_2+\mu)t}).
\end{aligned}
$$

For alcohol, $`\delta_2=0.10`$ and $`\mu=0.25`$ per year. The probability of first recovery before departure and by year four is $`(0.10/0.35)(1-e^{-1.4})\approx0.2153`$. Over an unrestricted horizon this reaches $`0.10/0.35\approx0.2857`$. In the full model a recovered person can relapse.

## 5. Derive the forward equations

Return briefly to SIR. For a person initially in $`S`$, write $`p_j(t)={}_tP_0^{Sj}`$. Conditioning on the state at time $`t`$ gives

$$
p_I(t+h)=p_S(t)\lambda_{SI}(t)h+p_I(t)(1-\gamma_{\mathrm{SIR}}h)+o(h).
$$

Subtract $`p_I(t)`$, divide by $`h`$, and let $`h\to0`$ to obtain $`p'_I=p_S\lambda_{SI}-\gamma_{\mathrm{SIR}}p_I`$. For all starting and ending states the same conditioning gives

$$
\begin{aligned}
{}_{t+h}P_x^{ij}&=\sum_k {}_tP_x^{ik}\,{}_hP_{x+t}^{kj},\\
{}_hP_{x+t}^{kj}&=\mathbf 1_{\{k=j\}}+h q_{kj}(x+t)+o(h),\\
\frac{{}_{t+h}P_x^{ij}-{}_tP_x^{ij}}h
&=\sum_k {}_tP_x^{ik}q_{kj}(x+t)+o(1).
\end{aligned}
$$

The finite sum of remainders tends to zero. With initial states as rows this proves

$$
P_x'(t)=P_x(t)Q_g(x+t),\qquad P_x(0)=I.
$$

Writing out a row with $`\lambda_g`$ evaluated at $`x+t`$ gives

$$
\begin{aligned}
p'_S&=-(\lambda_g+\mu)p_S,\\
p'_U&=\lambda_g p_S+\rho p_R-(\gamma_g+\delta_1+\mu)p_U,\\
p'_A&=\gamma_g p_U-(\delta_2+\mu)p_A,\\
p'_R&=\delta_1p_U+\delta_2p_A-(\rho+\mu)p_R,\\
p'_D&=\mu(p_S+p_U+p_A+p_R).
\end{aligned}
$$

The first equation separates to give $`p_S(t)=p_S(0)\exp[-\mu t-\int_0^t\lambda_g(x+v)\,dv]`$. Multiplying the addiction equation by $`e^{(\delta_2+\mu)t}`$ gives the integrating-factor result

$$
p_A(t)=p_A(0)e^{-(\delta_2+\mu)t}
+\int_0^t\gamma_g p_U(v)e^{-(\delta_2+\mu)(t-v)}\,dv.
$$

The integral adds arrivals into $`A`$ at time $`v`$ that are still in $`A`$ at time $`t`$. The equation for $`p_U`$ in turn depends on $`p_R`$, so we solve the coupled matrix system with the population trajectory supplying the time-dependent force.

Since $`p_D'=\mu(1-p_D)`$ and $`p_D(0)=0`$ for enrolled students, $`p_D(t)=1-e^{-\mu t}`$. Conditional enrollment probabilities for enrolled states are obtained by dividing their row entries by $`e^{-\mu t}`$. To track a college **position**, redirect departures to $`S`$ in the four-state generator and ignore $`S\to S`$ resets. This inserts $`\mu(p_U+p_A+p_R)=\mu(1-p_S)`$ into the susceptible equation. Multiplying by $`n_g`$ gives the population replacement term $`\mu n_g-\mu S_g`$. [Individual transition probabilities](Heterogeneity%20Tables/IndividualProbabilities.csv)

## 6. Derive absorption and occupation formulas

For a finite homogeneous discrete-time absorbing chain, order transient states first so $`P_{\mathrm{can}}=\begin{pmatrix}T&R_d\\0&I\end{pmatrix}`$. The entry $`(T^k)_{ij}`$ counts the probability of being in transient state $`j`$ at step $`k`$ from $`i`$. Sum over $`k`$ for expected visits. The geometric sum telescopes on multiplication by $`I-T`$ and $`T^k\to0`$ by transience. Summing visits over states gives the expected time to absorption, and summing one-step absorbing fluxes over visits gives the eventual absorption probabilities.

$$
N_d=\sum_{k=0}^\infty T^k=(I-T)^{-1},\qquad
\mathbf t=N_d\mathbf1,\qquad B=N_d R_d.
$$

### What the original chain absorbs

In the unmodified SUARD process, no one can return to $`S`$ and $`D`$ has no exits. In state order $`(S,U,A,R,D)`$, the original transition matrix therefore has the form

$$
P_x(t)=\left(\begin{array}{cccc|c}
p_{SS}&p_{SU}&p_{SA}&p_{SR}&p_{SD}\\
0&p_{UU}&p_{UA}&p_{UR}&p_{UD}\\
0&p_{AU}&p_{AA}&p_{AR}&p_{AD}\\
0&p_{RU}&p_{RA}&p_{RR}&p_{RD}\\ \hline
0&0&0&0&1
\end{array}\right).
$$

The entries are evaluated at elapsed time $`t`$ from start $`x`$. Eventual absorption in this original chain only tells us that everyone departs under the open model's hazard. To ask whether someone reaches a particular state first, stop at the target.

### First addiction in SUARD

Stop at first addiction or departure by making $`A,D`$ absorbing. In order $`(S,U,R\mid A,D)`$ the generator is

$$
\widetilde Q_g(t)=
\left(\begin{array}{ccc|cc}
-(\lambda_g(t)+\mu)&\lambda_g(t)&0&0&\mu\\
0&-(\gamma_g+\delta_1+\mu)&\delta_1&\gamma_g&\mu\\
0&\rho&-(\rho+\mu)&0&\mu\\ \hline
0&0&0&0&0\\
0&0&0&0&0
\end{array}\right)
=\begin{pmatrix}H(t)&K(t)\\0&0\end{pmatrix}.
$$

Let $`T_c(t)`$ be the transient block and $`B(t)`$ the absorbing block for a start among the transient states. Multiply the blocks in $`P'=P\widetilde Q`$ to obtain

$$
\begin{aligned}
\begin{pmatrix}T_c&B\\0&I\end{pmatrix}'
&=\begin{pmatrix}T_cH&T_cK\\0&0\end{pmatrix},\\
T_c'(t)&=T_c(t)H(t),& T_c(0)&=I,\\
B'(t)&=T_c(t)K(t),& B(0)&=0 .
\end{aligned}
$$

Integrate the transient probabilities and absorbing fluxes:

$$
F_\tau=\int_0^\tau T_c(t)\,dt,\qquad
\mathbf t_\tau=F_\tau\mathbf1,\qquad
B(\tau)=\int_0^\tau T_c(t)K(t)\,dt.
$$

The first integral gives expected time by transient state, and $`\mathbf t_\tau`$ sums over transient states, truncating the time at $`\tau`$. The addiction-versus-departure exit block $`K`$ is constant, so $`B(\tau)=F_\tau K`$ even though $`\lambda_g(t)`$ varies. For first use change the target to $`U`$. Then the exit block contains the time-varying $`\lambda_g(t)`$. For first recovery or first relapse, use target $`R`$ from $`A`$ or target $`U`$ from $`R`$, respectively.

### Constant rates and expected time in each state

At equilibrium the hazards are constant and $`T_c(t)=e^{tH}`$. In the open model, departure guarantees transient rows decay at least as fast as $`e^{-\mu t}`$. Thus

$$
F_\infty H=\int_0^\infty T'_c(t)\,dt=-I,\qquad
F_\infty=(-H)^{-1},\qquad
\mathbf t=F_\infty\mathbf1,\qquad B=F_\infty K.
$$

With only $`D`$ absorbing, departure is certain and $`\mathbb E[\tau_D]=\int_0^\infty e^{-\mu t}\,dt=1/\mu=4`$ years. An entry of $`F_\infty`$ gives expected cumulative time in its column's state from its row's start. For time-dependent rates we integrate the original SUARD row instead. For instance, the expected active years from $`S`$ are $`\int_0^\infty(p_U+p_A)\,dt`$. At year 100 the omitted probability is at most $`e^{-100\mu}`$ and omitted occupation time at most $`e^{-100\mu}/\mu`$, in addition to integration error. An annual chain at constant rates is obtained by exponentiating the already stopped generator. Using annual endpoints from the original generator can miss addiction episodes between observations.

### A hand calculation starting in casual use

Before first addiction or departure, someone in $`U`$ can go to $`R`$ and return, but cannot reach $`S`$. Let $`z_U,z_R`$ be the probabilities of hitting $`A`$ before $`D`$. Condition on the next jump and substitute:

$$
\begin{aligned}
z_U&=\frac{\gamma_g+\delta_1 z_R}{\mu+\gamma_g+\delta_1},&
z_R&=\frac{\rho}{\mu+\rho}z_U,\\
z_U&=\frac{\gamma_g}{\mu+\gamma_g+\delta_1-\delta_1\rho/(\mu+\rho)} .
\end{aligned}
$$

For alcohol this is $`0.12/[0.25+0.12+0.25-0.25(0.30/0.55)]\approx24.81\%`$. No initiation rate appears because $`S`$ cannot be revisited.

### Baseline numerical check

These are the open-population results with the original homogeneous rates and initial counts. The first three results come from the stopped process. Occupation times use the original process with only departure absorbing.

| Substance | From $`S`$, first addiction by year 4 before departure | From $`S`$, first addiction before departure | From $`U`$, first addiction before departure | From $`S`$, expected active years | From $`S`$, expected addicted years |
|---|---:|---:|---:|---:|---:|
| Alcohol | 7.78% | 13.53% | 24.81% | 1.574 | 0.402 |
| Vaping | 11.89% | 20.65% | 55.45% | 1.250 | 0.685 |
| Marijuana | 3.98% | 7.66% | 19.05% | 0.993 | 0.199 |
| Unprescribed opioids | 2.09% | 4.31% | 62.75% | 0.248 | 0.155 |

Opioids have the lowest first-addiction probability from $`S`$ and the highest from $`U`$ in this comparison. Entering casual use is a separate step from progressing to addiction. Alcohol leads expected active time and vaping leads expected addicted time. [Heterogeneous first passages](Absorption%20Tables/FirstPassage.csv) · [Lifetime and equilibrium calculations](Absorption%20Tables/EquilibriumFundamentals.csv)

## 7. Solve for homogeneous equilibria

In the open model put $`a=\mu+\gamma+\delta_1`$, $`b=\mu+\delta_2`$, and $`c=\mu+\rho`$. Setting $`A'=R'=0`$ gives

$$
A^*=\frac{\gamma}{b}U^*=kU^*,\qquad
R^*=\frac{\delta_1+\delta_2k}{c}U^*=\ell U^*,\qquad
S^*=N-(1+k+\ell)U^*.
$$

Write $`H=1+k+\ell`$, $`B=\beta_U+k\beta_A`$, and $`d=a-\rho\ell`$. The identity $`d=\mu H`$ follows from $`\lambda S=\mu(U+A+R)`$ at equilibrium, which follows by adding the $`U,A,R`$ equations. Substitution into the $`U'`$ equation then gives

$$
\begin{aligned}
0&=(\alpha+BU^*/N)(N-HU^*)-dU^*,\\
0&=(\alpha+Bu)(1-Hu)-du,\qquad u=U^*/N,\\
0&=HBu^2+(d+H\alpha-B)u-\alpha .
\end{aligned}
$$

For $`\alpha,B>0`$, put $`C=d+H\alpha-B`$. The roots are $`u=(-C\pm\sqrt{C^2+4HB\alpha})/(2HB)`$. The product of the roots is negative. The polynomial is negative at zero and positive at $`1/H`$, so only the positive root gives physical counts. At $`B=0`$ the linear equation gives $`u=\alpha/(d+H\alpha)`$. At $`\alpha=0`$ factor out $`u`$ to get $`u=0`$ and, if $`B>0`$, $`u=(B-d)/(HB)`$. The latter is positive exactly when $`B>d`$. The equilibrium fraction actively using is $`(1+k)u`$.

### Relapse-adjusted reproduction number

Set $`\alpha=0`$ and insert one newly casual user into an otherwise susceptible college. One $`U`$ visit has mean duration $`1/a`$. To return to $`U`$ the user must reach $`R`$ directly or via $`A`$ and then relapse. The probability of this is

$$
r_{\mathrm{return}}
=\frac{\rho}{c}\left(\frac{\delta_1}{a}+\frac{\gamma}{a}\frac{\delta_2}{b}\right)
=\frac{\rho\ell}{a}.
$$

The geometric series for visits gives expected total $`U`$ time $`(1/a)/(1-r_{\mathrm{return}})=1/d`$. Each visit leads to $`A`$ with probability $`\gamma/a`$ and then gives mean $`A`$ time $`1/b`$, yielding total mean $`k/d`$ in $`A`$. Multiply by the respective peer rates:

$$
R_0=\beta_U/d+\beta_A k/d=B/d.
$$

The peer-only positive equilibrium exists if $`R_0>1`$. With $`\alpha>0`$, the flow $`\alpha N`$ at zero use prevents the all-susceptible equilibrium.

## 8. Differentiate and find the bifurcation

Eliminate $`S=N-U-A-R`$. As an example, the product rule gives $`\partial(\lambda S)/\partial U=\beta_US/N-\lambda`$, where the second term comes from $`\partial S/\partial U=-1`$. Do the same for $`A`$ and $`R`$ to obtain

$$
J=\begin{pmatrix}
\beta_US/N-\lambda-a&\beta_AS/N-\lambda&\rho-\lambda\\
\gamma&-b&0\\
\delta_1&\delta_2&-c
\end{pmatrix}.
$$

For groups, differentiating the initiation flow into group $`g`$ with respect to $`U_j`$ gives $`\beta_{U,g}S_g/N`$ plus a local $`-\lambda_g`$ when $`j=g`$. For $`A_j`$ replace $`\beta_{U,g}`$ by $`\beta_{A,g}`$. There is no peer effect from $`R_j`$, so only the local derivative of $`S_g`$ contributes. The block Jacobian is

$$
J_{gj}=\mathbf1_{\{g=j\}}\begin{pmatrix}
-a_g-\lambda_g&-\lambda_g&\rho-\lambda_g\\
\gamma_g&-b&0\\
\delta_1&\delta_2&-c
\end{pmatrix}
+\frac{S_g}N\begin{pmatrix}
\beta_{U,g}&\beta_{A,g}&0\\0&0&0\\0&0&0
\end{pmatrix}.
$$

At the homogeneous zero-use state, set $`\alpha=0`$ and multiply both baseline peer rates by $`m`$. Expanding $`\det(\xi I-J)`$ along its first row gives

$$
(\xi+a-m\beta_{U,0})(\xi+b)(\xi+c)
-m\beta_{A,0}\gamma(\xi+c)
-\rho[\gamma\delta_2+(\xi+b)\delta_1].
$$

The constant term is $`bc(d-mB_0)`$ with $`B_0=\beta_{U,0}+k\beta_{A,0}`$. At $`m^*=d/B_0`$, $`J(1,k,\ell)^{\mathsf T}=0`$. The irreducible matrix has nonnegative off-diagonal entries there. Adding a sufficiently large multiple of $`I`$ gives a nonnegative irreducible matrix with positive diagonal. Its positive eigenvector belongs to a simple dominant eigenvalue, so shifting back shows that zero is simple and all other eigenvalues have negative real part. Differentiate $`Jv=\xi v`$ and multiply by the left eigenvector $`w^{\mathsf T}`$:

$$
\xi'(m^*)=\frac{w^{\mathsf T}J'(m^*)v}{w^{\mathsf T}v}>0.
$$

Both eigenvectors can be chosen positive, and increasing $`m`$ increases the peer terms. Meanwhile the signed nonzero branch $`u(m)=(mB_0-d)/(HmB_0)`$ has slope $`1/(Hm^*)`$ at the crossing. Along the remaining direction, with $`z`$ scaled like $`u`$, the local equation starts with $`z[c_1(m-m^*)+c_2z]`$. The zero branch gives the factor $`z`$. We have $`c_1=\xi'(m^*)>0`$, and the slope $`-c_1/c_2=1/(Hm^*)`$ gives $`c_2=-c_1Hm^*<0`$. This establishes a transcritical exchange. Just above the crossing the physical positive branch is stable and the zero branch is unstable. Below the crossing the signed continuation has negative counts.

Positive $`\alpha`$ gives a simple positive equilibrium root through the former crossing. The numerical results evaluate the reduced Jacobian along these branches and compare its analytic entries to centered finite differences. [Branch data and spectra](Bifurcation%20Tables/Branches.csv) · [Thresholds](Bifurcation%20Tables/Thresholds.csv) · [Figure](Bifurcation%20Graphs/PeerThresholds.png)

## 9. Extend the threshold to heterogeneous groups

The ratio $`r=\beta_{A,g}/\beta_{U,g}`$ is common across receiving groups. Write $`x=(U_\Sigma+rA_\Sigma)/N`$. At equilibrium the local relations from the homogeneous algebra give $`A_g=k_gU_g`$, $`R_g=\ell_gU_g`$, $`S_g=n_g-H_gU_g`$, and $`d_g=\mu H_g`$. Substitute into $`\lambda_g S_g=d_gU_g`$ and divide by $`n_g`$:

$$
\frac{U_g}{n_g}=\frac{\alpha_g+\beta_{U,g}x}{d_g+H_g(\alpha_g+\beta_{U,g}x)},\qquad
x=\sum_g\frac{n_g}{N}(1+rk_g)\frac{U_g}{n_g}.
$$

For positive $`\alpha_g`$, the right side of the resulting scalar equation is bounded, concave, and positive at zero. Subtracting $`x`$ gives exactly one positive root. For $`\alpha_g=0`$, zero is a solution. For $`x>0`$, divide by $`x`$ to get

$$
1=\sum_g\frac{n_g}{N}(1+rk_g)\frac{\beta_{U,g}}{d_g+H_g\beta_{U,g}x}.
$$

The right side decreases to zero when peer rates are positive. A positive root exists exactly when its value at zero exceeds one. To see this as a next-generation calculation, one casual entrant from group $`j`$ spends expected times $`1/d_j`$ in $`U`$ and $`k_j/d_j`$ in $`A`$. At the all-susceptible state the expected number they initiate in group $`g`$ is

$$
K_{gj}=\frac{n_g}{N}\frac{\beta_{U,g}+k_j\beta_{A,g}}{d_j}
=\left(\frac{n_g}{N}\beta_{U,g}\right)\left(\frac{1+rk_j}{d_j}\right).
$$

Writing $`K=vw^{\mathsf T}`$ gives $`Kv=(w^{\mathsf T}v)v`$, and all vectors orthogonal to $`w`$ map to zero. Therefore its sole possibly nonzero eigenvalue is

$$
R_{0,\mathrm{het}}=\sum_g\frac{n_g}{N}\frac{\beta_{U,g}+k_g\beta_{A,g}}{d_g}.
$$

It equals the right side of the positive-root equation at zero. Scaling the peer rates by $`m`$ scales this eigenvalue by $`m`$, so the critical multiplier is the reciprocal of the baseline value. The coupled branch stability is evaluated with the block Jacobian above.

## 10. Translate the model into study outcomes

For $`n_{g,i}`$ initial students in group $`g`$ and compartment $`i`$, the expected number of original students actively using at $`t`$ comes from summing indicator expectations:

$$
\mathbb E[\#\text{ active original students at }t]
=\sum_{g,i}n_{g,i}\bigl({}_tP_{0,g}^{iU}+{}_tP_{0,g}^{iA}\bigr).
$$

Here the subscript $`g`$ on $`P`$ denotes the group. This agrees with the fixed-cohort population count through the observation point. Open-population counts include entrants, so their individual analogue instead tracks replacement positions. The four substance models run separately and give no joint-use probabilities.

For input $`p>0`$ and outcome $`Y(p)\ne0`$, local elasticity is $`pY'(p)/Y(p)`$. Approximate $`Y'`$ with a centered difference of step $`hp`$ and cancel $`p`$:

$$
\frac{pY'(p)}{Y(p)}
\approx\frac{p}{Y(p)}\frac{Y(p(1+h))-Y(p(1-h))}{2hp}
=\frac{Y(p(1+h))-Y(p(1-h))}{2hY(p)}.
$$

We evaluate $`h=0.20`$ and $`h=0.02`$. Interventions replace selected rates and rerun the same equations. For example, subtract baseline $`B_{S,A}(4)`$ from its intervention value to get the change in four-year first addiction from $`S`$. Lowering $`\gamma_g`$ changes the direct absorbing flux into $`A`$. Increasing $`\delta_2`$ changes time in $`A`$ but has no direct effect on a stopped first-addiction calculation. For someone initially in $`S`$, treatment can still affect first addiction indirectly through changes in the population force.

| Model change | Individual outcome to evaluate |
|---|---|
| Lower $`\alpha`$, $`\beta_U`$, or $`\beta_A`$ | First use from $`S`$ with $`U,D`$ absorbing |
| Lower $`\gamma`$ | First addiction from $`S`$ or $`U`$ with $`A,D`$ absorbing |
| Raise $`\delta_1`$ | Cessation from $`U`$, or first addiction allowing for possible relapse |
| Raise $`\delta_2`$ | Recovery from $`A`$ and cumulative time in $`A`$ |
| Lower $`\rho`$ | First relapse from $`R`$ with $`U,D`$ absorbing |

[Year-four counts](Heterogeneity%20Tables/Year4.csv) · [Elasticities](Heterogeneity%20Tables/Sensitivity.csv) · [Intervention comparisons](Intervention%20Tables/Outcomes.csv)
