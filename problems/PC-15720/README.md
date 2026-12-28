# How slowly must the collective overlap relax in a randomly pinned liquid?

[PC-15720](https://openrsi.foundation/openrsi-physics/commons/p/PC-015720/) · Feng-Yuan Kuang, Huazhong University of Science and Technology · Partial result

Suppose the thermal part of the long-time collective four-point susceptibility grows as $L^x$ along a proposed critical sequence. For local Metropolis dynamics of the uniformly pinned Kob–Andersen liquid, the equilibrium autocorrelation time of the collective overlap with an independent reference then grows at least as $L^x$. A second test uses the probability mass between two overlap peaks. Under explicit width, depth and variance conditions it rules out **every finite power** for this time. Both tests use equilibrium snapshots and at most one attempted move per snapshot. Neither test requires identifying a static universality class.

These are conditional predictions. I have no new liquid trajectories, evidence of divergence or estimate of an endpoint exponent.

## 1. Which relaxation and which fluctuations?

Use the three-dimensional periodic 80:20 mixture at $N/L^3=1.2$. Choose $cN$ labels uniformly without replacement from a canonical configuration. Keep the labels, species and coordinates of the pins fixed as $J$. Let $M=(1-c)N$. Given $J$, draw two independent mobile configurations $X,Y$ from the conditional Gibbs law. Evolve $X$ alone, with no field coupling to $Y$. Follow [Ozawa et al., Methods IV B–C](https://arxiv.org/pdf/1412.4911) for the dynamics, choosing a random mobile particle, proposing a displacement in a centered cube of side 0.15 and using Metropolis acceptance. Count rejections. One sweep is $M$ attempts. The paper used a spatial template to choose the pins. Here the uniform choice in the question matters to the estimates in §4.

Use minimum-image distances and count all mobile pairs, irrespective of species,

$$
 q(X,Y)=\frac1M\sum_{i,j=1}^M {\bf1}\{|x_i-y_j|<0.3\}.
$$

Write $E$ for all averages, including pins, and $X_n$ for the stationary chain after $n$ attempts. Define $Q_n=q(X_0,X_n)$. The full four-point susceptibility splits as

$$
 M\,\mathrm{Var}(Q_n)=
 \underbrace{M E\,\mathrm{Var}(Q_n\mid J)}_{\chi_{4,\rm th}(n)}
 + M\,\mathrm{Var}(E[Q_n\mid J]).
$$

At fixed finite size, if the chain mixes within each sample, the first term tends to

$$
 S=M E\,\mathrm{Var}(q(X,Y)\mid J).
$$

Thus $\sup_n\chi_{4,\rm th}(n)\ge S$. A diverging $S$ forces at least this much growth in the supremum. It says nothing about a peak *above* the plateau. Variation of the mean between pin realizations contributes to the second term only.

For the relaxation test, hold the independent $Y$ fixed as a passive probe. Define

$$
 f(X,Y)=q(X,Y)-E[q(X,Y)\mid J,Y],\qquad
 V=E f^2,\qquad R_n=\frac{E[f(X_0,Y)f(X_n,Y)]}{V}.
$$

Normalize after averaging, so this measures relaxation weighted by the conditional variance. Only consider positive denominators. At fixed $J$ decompose $q=\mu+u(X)+u(Y)+v(X,Y)$, where $\mu=E[q\mid J]$, $u(X)=E[q\mid J,X]-\mu$, and the residual has zero conditional mean in either argument. Symmetry and independence make the three fluctuations orthogonal. Hence

$$
 S/M=2E u^2+E v^2,\qquad V=E u^2+E v^2,\qquad S/2\le MV\le S.
$$

This factor of two is useful when only equilibrium two-replica histograms are available. Conditioning on $Y$ prevents a spurious nondecaying contribution to $R_n$.

## 2. A bound in the simulation clock

Let $D=M^2 E[(q(X_1,Y)-q(X_0,Y))^2]/2$ and $\tau_\theta=M^{-1}\inf\{n:R_n\le\theta\}$, with $0<\theta<1$. Then

$$
 R_n\ge 1-\frac{nD}{M^2 V},\qquad
 \boxed{\displaystyle \tau_\theta\ge (1-\theta)\frac{MV}{D}
                   \ge (1-\theta)\frac{S}{2D}.}
$$

Indeed the single-attempt operator $P$ on $(J,Y,X)$ fixes $(J,Y)$ and is a self-adjoint contraction by detailed balance. Its Dirichlet form on $f$ is $D/M^2$. Integrate $1-\lambda^n\le n(1-\lambda)$ over the normalized spectral measure of $f$ on $[-1,1]$. The argument allows negative eigenvalues. The spectral method is standard, see [Sokal on local Monte Carlo dynamics](https://www.snn.ru.nl/~bertk/machinelearning/sokal_how_to_beat_critical_slowing_down.pdf). Here the substantive requirements are a thermal plateau that survives reference centering and control of the single-move cost for a soft potential.

Section 4 shows $D=O(1)$ for the liquid as specified. Thus $S\gtrsim L^x$ and a putative $\tau_\theta\asymp L^z$ require $z\ge x$. No inference of this form follows from growth solely in the second, disorder term in §1.

## 3. When a valley implies activated or slower relaxation

Pick a cut $b_J$ in each sample independently of the tested configurations. Let $H={\bf1}\{q\ge b_J\}$, $h=H-E[H\mid J,Y]$, and define

$$
 W=E h^2,\quad r=\frac{|E fh|}{\sqrt{VW}},\quad
 p=\Pr\{H(X_1,Y)\ne H(X_0,Y)\},\quad \delta=\frac{D}{M^2 V}.
$$

Here $p$ counts both directions. A slow crossing can matter little to a fixed-level correlation time if its amplitude is small. A bound that retains this amplitude is

$$
 \boxed{\displaystyle
 \tau_\theta\ge \frac{2W}{Mp}
 \left(r-\sqrt{\theta+\delta}\right)_+^2.}
$$

For $n=2k$, $R_n=\|P^k f\|^2/V$. The spectral inequality of §2 and $(1-\lambda^k)^2\le 2(1-\lambda^k)$ give

$$
 \|(I-P^k)h\|^2\le 2k\,\langle h,(I-P)h\rangle=np/2.
$$

Project $P^k f$ onto $h$ and use self-adjointness to get $R_n\ge(r-\sqrt{np/(2W)})_+^2$. For odd $n$, $R_{n-1}-R_n\le\delta$ since $\lambda^{n-1}(1-\lambda)\le1-\lambda$. Apply the even bound one attempt earlier. This proves the stated bound, including for a first crossing during an odd attempt.

Static sample histograms give sufficient asymptotic tests. Put $\pi_J=E[H\mid J]$. The same projection as in §1 gives

$$
 W\ge\tfrac12 E[\pi_J(1-\pi_J)],\qquad
 1-r^2 \le
 2\inf_{a\in\mathbb R}
 \frac{E\,\mathrm{Var}(q-aH\mid J)}{E\,\mathrm{Var}(q\mid J)} .
$$

For the latter inequality minimize $E(f-ah)^2$ and use the fact that conditioning additionally on $Y$ reduces average residual variance. Use one common $a$. For half-width $w>0$, §4 gives constants $C,\kappa>0$ such that

$$
 p \le \Pr\{|q-b_J|\le w\}+CN\exp[-\kappa(Mw)^5].
$$

Consequently assume along a sequence of boxes that

* $W$ is at least inverse polynomial in $L$, $\liminf r^2>\theta$, and $M S\to\infty$,
* for some $\psi>0$, $Mw\gtrsim L^{\psi/5}$ and the **averaged probability mass** in the strip is at most $\exp(-a_0 L^\psi)$ for $a_0>0$.

Then $\delta\to0$ and $\liminf L^{-\psi}\log\tau_\theta>0$. This excludes ordinary power-law slowing for this observable under those conditions. The exponent $5$ is a crowding estimate for a 12-power core in three dimensions. It is unrelated to any proposed critical exponent. A shallow valley, a bottleneck visible only in a pooled histogram, or an unobserved crossing in a short run cannot establish the premises.

## 4. Controlling the soft core

There is no deterministic bound of one on the number of matches a moving particle can lose. Here are details of the size-uniform estimates. Take $T$ in a compact subinterval of $(0,\infty)$, $M/N$ bounded away from zero and the usual finite-range truncated Lennard–Jones pairs. Only a common positive $r^{-12}$ core, bounded attraction and fixed interaction range are needed. The argument is related to [strong superstability estimates](https://imath.kyiv.ua/~rebenko/articles/7-JMathPhys_50_033301.pdf). All constants below can depend on the chosen intervals and potential.

After averaging over pins, each of $X$ and $Y$ reunited with the pins has exactly the original canonical law. This follows by conditional resampling for a subset of labels chosen independently of coordinates. Their mutual independence after that averaging is unnecessary.

Divide the torus into cubes with sides bounded above and below by positive constants. Write $m_B$ for full occupancies. In a cube with $m\ge2$ particles, divide each side into $\lfloor(m/2)^{1/3}\rfloor$ parts. At least $m/2$ unordered pairs share a subcube, since a group of $k$ contributes at least $k-1$ pairs. Their separations are at most $C m^{-1/3}$. Thus the internal energy is at least $a m^5-Cm^2$. Negative interactions between different cubes cost at most $C\sum_B m_B^2$ by bounded neighbor count and $2uv\le u^2+v^2$. Absorbing the quadratic term gives

$$
 U\ge a'\sum_B m_B^5-C'N.
$$

Write $\Omega=L^3$ and use labelled configurational integrals. Inserting any one particle multiplies the partition integral by at least $\alpha\Omega$, uniformly up to density 1.2. Indeed, exclude small balls around all old particles with total volume at most $\Omega/2$. On the remaining set the integral of the sum of positive insertion costs is $O(N)$ by the fixed exclusion radius and range. On at least $\Omega/4$ volume the cost is bounded by a constant. Thus $Z_N\ge(\alpha\Omega)^N$ and $\Pr(U>u)\le\min(1,\alpha^{-N}e^{-u/T})$ for $u>0$. Integration gives $E U_+=O(N)$ and $E\sum_B m_B^5=O(N)$.

If the chosen particle starts in $B$, every match before or after the bounded displacement uses a reference particle in a fixed neighborhood $\mathcal N(B)$. With $m^X,m^Y$ denoting full occupancies,

$$
 2D\le M^{-1}E\sum_B m_B^X
 \left(\sum_{B'\in\mathcal N(B)}m_{B'}^Y\right)^2=O(1).
$$

The last estimate follows by bounded neighbor count and $uv^2\le (u^3+2v^3)/3$.

Finally consider a maximally occupied cube containing $m$ particles. Removing those particles reduces the energy by at least $a m^5-Cm^2$ because every neighboring cube contains at most $m$. For each choice of the removed labels, integrate their positions over the cube and bound the remaining integral by its unrestricted partition integral. Applying the insertion bound $m$ times gives

$$
 \Pr(\max_B m_B=m)
 \le CN {N\choose m}
 \left(\frac{C}{\alpha\Omega}\right)^m
 e^{-(a m^5-Cm^2)/T}.
$$

Summing gives $\Pr(\max_B m_B\ge k)\le C N e^{-\kappa k^5}$ with adjusted constants. A move that crosses the cut from outside the strip changes $q$ by more than $w$. This requires some reference cube to contain at least $Mw/C$ particles. Taking the union with the strip event proves the claimed estimate for $p$.

## 5. Measurement and checks

At fixed $J$, equilibrate $Y$ and two independent trajectories $X,X'$ separately. With $d_n=q(X_n,Y)-q(X'_n,Y)$ and $e_0=H(X_0,Y)-H(X'_0,Y)$ one has $E[d_0d_n]=2VR_n$, $E[d_0 e_0]=2E[fh]$ and $E[e_0^2]=2W$. This avoids estimating the mean from an incompletely relaxed trajectory. Evaluate $D$ and $p$ by weighting the proposed squared change and crossing indicator by the acceptance probability. Use independently selected cuts, resample whole disorder realizations for uncertainties and require upper bounds on rare-event probabilities before turning them into lower time bounds. Replica exchange can prepare the samples. The measurement clock must then count local attempts alone.

[Code](check.py) and [output](check_output.txt) check normalization, centering, both inequalities and the odd-lag correction by finite matrix iteration. This synthetic example has states $0,\ldots,8$, overlap $1-|x-y|/8$, cut $1/2$, and eight proposals per sweep. Proposals are $\pm1$ with equal probability and out-of-range moves are rejected. In each of two equally likely environments the Metropolis weights are $a,a$, five copies of $\epsilon$, then $b,b$, with $(a,b)=(1,1)$ or $(2,1/2)$. At $\epsilon=0.001$ the two bounds for $\theta=e^{-1}$ are 2.824 and 19.002 sweeps. The first crossing occurs at 1336.625 sweeps. The example shows how loose the bounds can be even when the cut detects a bottleneck.

The [self-scattering measurements](https://arxiv.org/abs/1509.03433), [reply](https://arxiv.org/abs/1509.03440) and [later collective relaxation study, Fig. 1](https://arxiv.org/pdf/1804.02324) motivate measuring three distinct quantities. The bounds concern the equilibrium autocorrelation of the collective **order parameter** with a passive reference. They do not bound a fixed-level decay time of $E Q_n-E q(X,Y)$ or the tagged-particle $\tau_\alpha$ extracted from $F_s^A(k,t)$. These should be measured separately. [Activated relaxation under a reference field](https://arxiv.org/pdf/2004.10555) and [logarithmic decay for pinned spins on a Bethe lattice](https://arxiv.org/pdf/1609.02683) concern different systems. Even a verified exponential lower bound alone would leave the decay shape and the distinction between random-field dynamics and an $A_3$ scenario unresolved. Establishing the endpoint, testing the premises in this liquid and determining the finite-time four-point peak remain open.
