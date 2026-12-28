# PC-13164 · A necessary length scale for residual directional dependence of Ising surface tension

## Correction and statement

[Schuture’s assessment of #8940](https://github.com/OpenRSI-Foundation/physics-commons/issues/8940#issuecomment-8103365205) is correct. The [earlier rotation test](https://github.com/fykuang02/open-problem/blob/cfe82d7e72035e653ec7e8dd84896043d942925e/problems/PC-13164/README.md) holds for every cubic norm. Its power estimate and sharpness example survive as geometry, but they gave no Ising-specific progress. I retain those results in the appendix.

Here is a different partial result for the [three-dimensional question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013164/). It uses a microscopic free energy that can be defined directly in the zero-field nearest-neighbour Ising model. The key is a field on three adjacent discs, positive on the two outer discs and negative in between. This forces two interfaces in the large-scale variational problem even with free boundary conditions.

Use dimensionless surface tension, i.e. the coefficient in a negative log probability per unit lattice area. Multiplying physical free energies by $\beta$ leaves the ratio unchanged. Put
$$
 t_\beta=\tau_\beta(e_3),\qquad h_\beta(u)=\tau_\beta(u)/t_\beta,\qquad
 \ell_\beta=t_\beta^{-1/2},\qquad |u|=1 .
$$
The length $\ell_\beta$ gives one unit of axial interfacial cost on a square of this side. I use no amplitude relation to a correlation length. It tends to infinity as $\beta\downarrow\beta_c$. See the horizontal tension bounds in [Goel, Section 4 and Conjecture 5.2](https://hexagonmath.org/pdf/2612.04100v2#page=19), or the classical vanishing via the magnetization bound and [critical continuity](https://arxiv.org/abs/1311.1937).

**Proposition.** For $0<\delta<1/24$ the observable $F_{\beta,\delta}(R,u)$ below uses a transverse radius of order $R\ell_\beta$. For any fixed compact interval $J\subset(0,\infty)$,
$$
 \lim_{\beta\downarrow\beta_c}
 \sup_{R\in J,\ u,v\in S^2}
 |F_{\beta,\delta}(R,u)-F_{\beta,\delta}(R,v)|=0 . \tag{1}
$$
On the other hand, at every fixed $\beta>\beta_c$,
$$
 \begin{aligned}
 (1-12\delta)^2 h_\beta(u)
 &\le \liminf_{R\to\infty} F_{\beta,\delta}(R,u)\\
 &\le \limsup_{R\to\infty} F_{\beta,\delta}(R,u)
 \le (1+\delta)^2 h_\beta(u)+3\sqrt3\,\delta(1+\delta).
 \end{aligned} \tag{2}
$$
The inequalities hold uniformly in directions in the sense of vanishing positive violations. In particular the limiting error relative to the **normalized** tension is at most $42\delta$ in absolute units. This gives a necessary scale separation for a counterexample to isotropy, made precise in Section 4. The result does not interchange the critical and thermodynamic limits.

## 1. A field with two forced changes of sign

Let $\mu_\beta$ be the infinite-volume free zero-field state. For integer $n\ge1$ write
$$
 \chi_n=\sum_{x\in[-n,n]^3\cap\mathbb Z^3}\mu_\beta(\sigma_0\sigma_x),
 \qquad X_n(f)=\frac{\sum_x f(x/n)\sigma_x}{\sqrt{n^3\chi_n}} .
$$
Use the **uncentred** two-point function. Choose a nonnegative smooth bump $b$ supported in $(-1,1)$ of integral one, put $b_\delta(s)=\delta^{-1}b(s/\delta)$, and let $g_\delta$ be a smooth radial cutoff equal to one on the unit disc, zero outside radius $1+\delta$, with values in $[0,1]$. For $s=x\cdot u$ and $y=x-su$ set
$$
 f_u(x)=2g_\delta(|y|)
 [b_\delta(s+3\delta)-b_\delta(s)+b_\delta(s-3\delta)].
$$
Here $g_\delta$ denotes the radial profile. The disjoint supports make $|f_u|$ smooth as well. Set $n=\max(1,\lfloor R\ell_\beta\rfloor)$ and
$$
 F_{\beta,\delta}(R,u)=
 \frac1{2\pi R^2}
 \log\frac{\mu_\beta(\exp(\sqrt8\,R^2 X_n(|f_u|)))}
               {\mu_\beta(\exp(\sqrt8\,R^2 X_n(f_u)))}. \tag{3}
$$
The numerator makes the three fields all positive. The factor $2\pi$ counts two unit discs. The $\sqrt8$ compensates for the box convention in $\chi_n$.

## 2. Rotation at bounded multiples of the interfacial length

I use the continuum reflection-positivity theorem in [Qiu, arXiv:2612.26587, Theorem 1.1](https://arxiv.org/pdf/2612.26587#page=3). The following verification is needed because both the temperature and the lattice scale vary here.

Along any sequence of inverse temperatures and $n\to\infty$, the laws of $X_n$ are tight locally as random distributions. In fact, for tests supported in a fixed compact set $K$,
$$
 \mathbb E\exp(\lambda X_n(f))\le
 \exp(C_K\lambda^2\|f\|_\infty^2)
 \quad(\lambda\in\mathbb R). \tag{4}
$$
First replace test coefficients by their absolute values using spin reversal and nonnegative zero-field spin moments. For nonnegative coefficients the GHS inequality makes the second derivative of the log moment generating function nonincreasing on the positive axis. Its initial value is the variance. Cover the support by a bounded number of lattice cubes of side at most $n$ in lattice spacings. In each cube the variance of the unnormalized sum is at most $(n+1)^3\chi_n\|f\|_\infty^2$ by positivity and the definition of $\chi_n$. The triangle inequality in $L^2$ now proves (4). One may take free finite-volume limits in the moment inequality before using this variance bound.

For tightness multiply by a smooth compact cutoff on a larger torus. Every Fourier coefficient has uniformly bounded second moment by (4), giving bounded expected squared $H^{-2}$ norm in three dimensions and compact embedding into $H^{-3}$. Exhaust space and extract a subsequence. The limit is stationary since a fixed translation can be rounded to a lattice translation with an $O(1/n)$ test error in sup norm. It has signed-permutation symmetry. The free laws are reflection positive across the coordinate and face-diagonal planes through zero, by finite free boxes symmetric about each such lattice plane. For these site reflections one can simply condition on the fixed plane, as no edge directly joins opposite open half-spaces. Reflection positivity passes to bounded continuous functions of test evaluations supported on one side and hence by approximation to the field. Bound (4) supplies the required $L^p$ growth, in fact $O_K(\sqrt p)\|f\|_\infty$.

Qiu's continuum theorem therefore makes every such limit rotation invariant. Exponential moments at bounded parameters converge by (4) and uniform integrability. Given any sequence in (1), pass to a subsequence with convergent $u,v,R$ and a limiting field. The tests converge in sup norm and the errors vanish in $L^2$ by (4). Both logarithmic ratios have the same limit, proving (1). This argument needs neither uniqueness of the scaling limit nor any fixed-temperature assumption on that limit.

## 3. Recovering the actual tension to controlled accuracy

**Comparison by two auxiliary spins.** Fix $\beta>\beta_c$ for this section. Restrict attention to $\Omega=(-4,4)^3$ in scaled units, far beyond the support of $f_u$. Bound (3) below using the free law in $n\Omega$ and above using the equally weighted mixture of plus and minus fixed boundary conditions there. Keep $\chi_n$ from the infinite state in both comparisons.

To verify the directions, attach two auxiliary spins $a,b$ to the positive and negative test sites, respectively, with nonnegative couplings given by the absolute coefficients in the exponent. In a finite free box containing the support let $\rho=\langle \sigma_a\sigma_b\rangle$ in this enlarged zero-field system. The ratio inside (3) equals $(1+\rho)/(1-\rho)$ by summing over the two spins. Deleting couplings outside $n\Omega$ decreases $\rho$ by Griffiths' inequality. Wiring all spins of the inner boundary of $n\Omega$ to each other by infinite ferromagnetic couplings increases it. In the wired case before the test tilt, the common boundary sign is fair and the exterior contributes the same factor to either sign. Passing to the free infinite-volume limit proves the bounds. This is the two-ghost comparison as in [Goel, Section 4.2](https://hexagonmath.org/pdf/2612.04100v2#page=19), applied to distributed fields.

**Fixed-temperature variational limits.** Write $m_\beta>0$ for the spontaneous magnetization. The free state is the symmetric mixture of the pure phases by [Bodineau](https://arxiv.org/abs/math/0409079). Ergodic averaging in each phase gives $\chi_n/n^3\to8m_\beta^2$. In the standard two-colour Potts convention the equal-spin coupling is $2\beta$. Use [Cerf and Pisztora, Theorems 1.1 and 1.3](https://www.numdam.org/item/AIHPB_2001__37_6_643_0.pdf#page=10) in $\Omega$ with free, plus or minus boundary conditions. The hypotheses in the Ising case throughout the ordered phase follow from [slab percolation](https://arxiv.org/abs/math/0309300) and [the equality of FK states above the transition in inverse temperature](https://arxiv.org/abs/math/0409079).

For clarity the two ingredients are the following.

* At speed $n^2$, the local phase profile $p$ taking values $\pm1$ has rate the internal perimeter weighted by $\tau_\beta$ plus the boundary mismatch cost for fixed boundary signs. With free boundary the mismatch term is zero. In either case the minimum rate is zero. The equally weighted mixture uses the smaller of the two fixed-sign rates.
* For a smooth compactly supported test $f$, $n^{-3}\sum_x f(x/n)\sigma_x$ is exponentially equivalent at this speed to $m_\beta\int_\Omega fp$. Replacing the spin by its mesoscopic box average changes the integral by $o(1)$ deterministically by uniform continuity, since the averaging diameter divided by $n$ tends to zero. The local-density estimate of Theorem 1.1 then bounds the remaining error at any fixed tolerance by a super-surface-order probability.

Now $R^2/n^2\to t_\beta$, and $\sqrt8\,X_n(f)$ has profile value $\int fp$ with the same exponential equivalence. The log moment divided by $R^2$ has limit $\sup_p(\int fp-P_h(p))$ by the bounded Laplace principle. Here $P_h$ is the stated perimeter cost divided by $t_\beta$, with $h=h_\beta$ and with the corresponding boundary term. The test functionals are bounded for fixed $\beta$ since $m_\beta>0$. In the numerator of (3) the uniform plus profile attains $\int |f_u|$ in both comparisons. Thus the variational cost in the logarithmic difference, before the factor $1/(2\pi)$, is
$$
 \inf_p\left\{ P_h(p)+2\int_{\{p f_u<0\}}|f_u(x)|\,dx\right\}. \tag{5}
$$
All these variational limits are uniform in $u$ at fixed $\beta$ by compactness and the sup-norm Lipschitz bound on the scaled log moments. This Lipschitz bound need not be uniform in $\beta$.

**Upper comparison.** For the wired case take the minus phase on the cylinder $|y|\le1+\delta$, $|s|\le3\delta/2$, and plus outside. There is no mismatch with the test or the plus boundary. The caps cost $2\pi(1+\delta)^2 h(u)$. The side costs at most $6\pi\sqrt3\,\delta(1+\delta)$ since $h(v)\le\|v\|_1$ on unit vectors. This proves the upper side of (2).

**Lower comparison.** For the free case take a supporting vector $z$ with $z\cdot u=h(u)$ and $|z\cdot v|\le h(v)$ for all $v$. Cubic symmetry and convexity give $\|v\|_\infty\le h(v)\le\|v\|_1$, hence $|z|\le\sqrt3$, $h(u)\ge1/\sqrt3$. Use lines
$$
 x=y_0+s z/h(u),\qquad y_0\perp u,\quad |y_0|\le1-12\delta,\quad |s|\le4\delta .
$$
These coordinates have volume Jacobian one. On every such segment the transverse displacement is at most $12\delta$, so the radial cutoff equals one. By slicing the finite-perimeter minus set along the lines, its internal cost is at least $h(u)$ times the integral over $y_0$ of the number of sign changes in the segments. Indeed integration of $|z\cdot\nu|$ on the interface gives that projected count with exactly this factor, since $u\cdot z=h(u)$. One can also see this by differentiating the characteristic function in the $s$ direction in these coordinates.

Almost every segment either matches the desired sign on a set of positive field weight in each of the three ordered slabs, and hence has at least two jumps, or mismatches a whole bump, costing $2\cdot2=4\ge2h(u)$. Thus (5) is at least $2h(u)\pi(1-12\delta)^2$. This proves (2), including the effect of arbitrary tilted competitors. Merely counting intersections on lines parallel to $u$ could lose the required $h(u)$ factor.

## 4. Consequence for a possible failure of isotropy

Suppose along a sequence $\beta_j\downarrow\beta_c$ there are directions $u_j,v_j$ with $|h_{\beta_j}(u_j)-h_{\beta_j}(v_j)|\ge a>0$. Take $\delta<a/336$ also satisfying the original cutoff. Define
$$
 R_j=\inf\{R\ge1:\ |F_{\beta_j,\delta}(R,u_j)-F_{\beta_j,\delta}(R,v_j)|\ge a/2\}.
$$
By (2) each set contains an entire tail since $84\delta<a/4$. By (1), $R_j\to\infty$. Consequently the first field radius seeing half that discrepancy must exceed **every fixed multiple** of $1/\sqrt{\tau_{\beta_j}(e_3)}$ eventually. This rules out a residual anisotropy already visible in this calibrated free energy on the interfacial scale.

The gap is quantitative control of the approach to (2) as $\beta$ varies. For instance it would suffice, for each fixed $\delta$, to bound the positive violations of both sides at one common finite $R=R(\delta)$ by $O(\delta)$ uniformly near criticality. Equations (1) and (2) alone do not establish such a bound. This leaves the thermodynamic ratio in the question open.

## Appendix · The earlier geometric estimate

Let $h(n)=\tau_\beta(n)/\tau_\beta(e_3)$ in the [simple cubic Ising question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013164/), let $\sigma$ be probability area on the unit sphere and define
$$
 R=\frac15\begin{pmatrix}-3&-4&0\\4&-3&0\\0&0&5\end{pmatrix},
 \qquad E=\int (h(n)-h(Rn))^2\,d\sigma(n).
$$
**Reduction with a sharp exponent.** The desired pointwise limit is equivalent to $E\to0$. Quantitatively,
$$
 \frac E4\le\|h-1\|_\infty^2,\qquad
 \|h-1\|_\infty^3\le \frac{2048\sqrt3}{1-\sqrt5/3}\,E.             \tag{A1}
$$
The power $1/3$ for the uniform error in terms of the mean squared discrepancy cannot be increased on the class of cubic norms, even if the three customary reference tensions are exactly equal. This criterion alone gives no temperature dependence. Here $R$ denotes a rotation matrix local to the appendix.

### A1. Inputs and the rotation comparison

Use positivity, cubic symmetry and convexity of the homogeneous extension of surface tension, the standard properties discussed by Cerf and Pisztora in their [Wulff crystal study](https://sites.math.northwestern.edu/~auffing/papers/CerfPistora.pdf) and [phase coexistence analysis](https://www.numdam.org/item/AIHPB_2001__37_6_643_0.pdf). The proof below applies to any such norm, without a stiffness or regularity assumption. Coordinate sign averaging and the triangle inequality imply
$$
 \|v\|_\infty\le h(v)\le \|v\|_1 .
$$
In particular $M=\max_{S^2}h\le\sqrt3$, $m=\min_{S^2}h>0$ and $m\le1\le M$. Write $D=M-m$.

Use the six-rotation case of the [Lubotzky–Phillips–Sarnak sphere estimate](https://doi.org/10.1002/cpa.3160400402), also described in the [Breuillard–Lubotzky survey, Section 4](https://www.ma.huji.ac.il/~alexlub/PAPERS/Expansion%20in%20simple%20groups.pdf). For $p=5$ the norm-five quaternions $1\pm2i,1\pm2j,1\pm2k$ give rotations around the three coordinate axes with cosine $-3/5$ and both signs of sine $4/5$. Their average $P$ on mean-zero functions on $S^2$ has norm at most $2\sqrt5/6$. The factor six divides the unnormalized Hecke sum. For the qualitative implication one could also use density of the generated rotations and compactness, but the gap supplies the power in (A1).

Cubic conjugation makes each squared rotation difference integral equal to $E$. Thus for $f=h-\int h\,d\sigma$,
$$
 E=2\langle f,(I-P)f\rangle\ge 2(1-\sqrt5/3)\operatorname{Var}_\sigma h .
$$

### A2. A cap estimate using self-consistency of the oscillation

Represent $h$ as the support function of the dual unit ball. For a supporting point $z$ at $n$, $|z|\le M$ and $z\cdot n=h(n)\ge m$. Its component transverse to $n$ has length at most $\sqrt{2MD}$. For $r=|n-n'|$, the identity $1-n\cdot n'=r^2/2$ gives
$$
 |h(n)-h(n')|\le Mr^2/2+\sqrt{2MD}\,r.                           \tag{A2}
$$
Indeed $h(n')\ge z\cdot n'$ gives one direction and exchanging the normals gives the other. This gains a factor of order $\sqrt D$ in the linear term near isotropy.

For $D>0$ one extremum differs from the mean by at least $D/2$. Throughout its chordal cap of radius $\sqrt{D/(64M)}$, (A2) bounds the change by $D/4$. The probability area of a cap of chordal radius $r$ is $r^2/4$. Consequently
$$
 \operatorname{Var}_\sigma h\ge \frac{D^3}{4096 M}.
$$
Combining the estimates and $\|h-1\|_\infty\le D$ proves the upper bound in (A1). The other bound is immediate. If the original pointwise limit holds then bounded convergence gives $E\to0$, so the limit must in fact be uniform.

For an implementation on lattice planes, choose spherical cells of chordal radius $\rho$ about normals $n_i$ proportional to integer triples. The partners $Rn_i$ also have integer representatives. Let $E_{\rm grid}$ use the cell areas as probability weights and approximate normalized tensions with absolute errors at most $\epsilon$. The triangle inequality in $L^2$ and (A2) give
$$
 |\sqrt E-\sqrt{E_{\rm grid}}|\le2\epsilon+M\rho^2+2\sqrt{2MD}\,\rho .
$$
This is a deterministic quadrature error. It does not bound finite-box bias in estimating thermodynamic tensions.

### A3. Sharpness even with exact high-symmetry data

[Bittner, Nußbaumer and Janke](https://arxiv.org/abs/0905.4569) investigated the $100,110,111$ orientations. Consider the orbit $V$ of $(1,4,5)/\sqrt{42}$ under signed permutations. For small $s>0$ form
$$
 h_s(v)=\max\left\{|v|_2,\ (1+s)\max_{a\in V} a\cdot v\right\}.
$$
This is a cubic norm. Its axis, face diagonal and body diagonal values on the sphere are all one for sufficiently small $s$, since none of those directions lies in $V$. Yet $\|h_s-1\|_\infty=s$.

There are 48 points in $V$, and $V\cap R^{-1}V$ is empty. Indeed rotating any of the first two signed components, before normalization, gives nonintegral coordinates since the pair has distinct absolute values from $\{1,4,5\}$ and its squared length is nonzero modulo five. Thus the 96 caps centered at the two orbits with angular radius $\arccos(1/(1+s))$ are disjoint for small $s$. Each contributes
$$
 \frac12\int_{1/(1+s)}^1((1+s)t-1)^2\,dt=\frac{s^3}{6(1+s)}
$$
to the squared discrepancy. Hence $E=16s^3/(1+s)$. This proves the exponent claim and shows exactly why three-direction agreement alone cannot prove the Ising limit from convexity and cubic symmetry. The comparison norms are geometric examples without an asserted Ising realization.

The [original checks](https://github.com/fykuang02/open-problem/tree/cfe82d7e72035e653ec7e8dd84896043d942925e/problems/PC-13164) concern the geometric example alone. The new assertions (1)–(2) are analytical. No simulation or numerical extrapolation enters the argument.
