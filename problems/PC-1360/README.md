# PC-1360 · How a magnetization window shifts a quenched Ising energy curve

[Physics Commons PC-1360](https://openrsi.foundation/openrsi-physics/commons/p/PC-001360/) · Partial result for nearest-neighbor Ising energy crossings.

Consider a periodic even-sided box of side $L$ in dimension $d\ge2$, $N=L^d$, with initial law proportional to $\exp(K\sum_{\langle i,j\rangle}\sigma_i\sigma_j)$, at fixed $0\le K<K_c$. Choose a continuous-time, spin-flip-symmetric, translation- and lattice-symmetric single-site dynamics with bounded rates depending on a fixed neighborhood. This includes heat-bath dynamics after a subcritical-temperature quench, also at zero temperature. There is no magnetization constraint during evolution.

Let $M$ be the **initial** total spin, $V=E M^2=N\chi_L$, and $F=-\sigma_0\sigma_{e_1}$ be the energy per bond in coupling units, understood in expectation. Write $g_t=P_tF$ for conditional mean energy given the initial spins, $e(t)=E g_t$, and $e_W(t)=E[g_t\mid |M|\le W]$ for any even $0\le W\le N$. Rounding an arbitrary density window down to the allowed magnetization values gives this convention. Define

$$
\Gamma(t)=\operatorname{Cov}(g_t,M^2)
 =\left.\frac{d^2}{dh^2} E_h g_t\right|_{h=0},
\qquad
b(u)=\frac{2u\phi(u)}{2\Phi(u)-1},\quad b(0)=1,
$$

where $E_h$ inserts $e^{hM}$ into the normalized **initial** law only, and $\phi,\Phi$ are the standard normal density and CDF. The field identity follows by differentiating the normalized expectation. All quantities except $b$ can depend on the volume.

## Result

For any sequence $t=t_L\ge0$ with $t=o(L)$, uniformly over all the windows,

$$
\boxed{\displaystyle
 e_W(t)-e(t)=-\frac{\Gamma(t)}{2N\chi_L}
 b\!\left(\frac{W}{\sqrt{N\chi_L}}\right)
 +o\!\left(\frac{(1+t)^d}{N}\right),
 \qquad |\Gamma(t)|\le C(1+t)^d .} \tag{1}
$$

The statement also holds with $F$ replaced by any fixed bounded local spin-flip-even observable, in particular the local generator applied to $F$. Constants may depend on the preparation temperature. The little-oh is additive, so a vanishing curvature need not give the leading nonzero term.

The window scale for density is $\sqrt{\chi_L/N}$. At fixed time the distinction between exact balance and full sampling is at most order $1/N$. A fixed positive density tolerance becomes a wide window asymptotically. The signed correction requires a field curvature for **each** preparation, not just their susceptibilities.

### Crossing tests

For two fixed preparation temperatures write $G=e_H-e_C$ for the energy difference, hotter minus cooler, and $G_W$ for their windowed difference. Allow distinct windows and abbreviate $b_i=b(W_i/\sqrt{N\chi_{L,i}})$.

* If $G$ and $G_W$ have opposite signs or one vanishes, $|G|\le C(1+t)^d/N$ in this regime. Thus if the canonical gap is at least $c(1+t)^{-p}$ in magnitude, with $p\ge0$, a sign discrepancy requires $1+t\ge c' N^{1/(p+d)}$. An opposite-sign pair of canonical gaps at two times, both much larger in magnitude than the corresponding bounds, forces a crossing also with the window. The converse works as well.
* Suppose a canonical zero $\tau_L$ stays in a compact subinterval of $(0,\infty)$ and $|G'(\tau_L)|\ge c>0$. The windowed zero in a sufficiently small fixed neighborhood exists, is unique and satisfies

$$
\tau_{L,W}-\tau_L=
\frac{b_H\Gamma_H(\tau_L)/\chi_{L,H}
      -b_C\Gamma_C(\tau_L)/\chi_{L,C}}
     {2N G'(\tau_L)}
+o(N^{-1}).
$$

Indeed (1) for the generator gives a uniform $O(1/N)$ derivative difference there. The second derivatives are bounded uniformly since the generator squared on $F$ is bounded and local. Monotonicity on a small common neighborhood, followed by Taylor expansion, gives the formula.

These conclusions separate a finite-size change of the ordering from a crossing with an appreciable gap on each side. They do not predict the canonical gap itself. Times of order $L$ or larger, critical preparation sequences, nonlocal domain-length measurements and the general Potts case remain open here.

## 1. Estimates on the preparation

We give details because a central limit theorem alone does not provide the accuracy needed at exact balance.

**Uniform clustering.** For fixed $K<K_c$, the two-spin correlations on these tori are bounded by $C e^{-c\,\mathrm{dist}(x,y)}$ with torus distance. In detail, use the finite-set criterion in [Duminil-Copin and Tassion, Section 2.1 and Lemma 2.7](https://arxiv.org/pdf/1502.03050). There is a finite set $S$ around zero for which the sum over edges $(x,y)$ leaving $S$ of $\tanh(K) E_{S,\mathrm{free}}[\sigma_0\sigma_x]$ is some $a<1$. The finite-graph zero-field version of their modified Simon inequality bounds the correlation from zero to a site $z$ outside $S$ by the sum of those weights times $E[\sigma_y\sigma_z]$. It applies on a torus by the same finite-volume argument, with the fixed set and its incident edges embedded for all sufficiently large $L$. Each step moves by a bounded distance. Iterating until the target is within that distance gives exponential decay. At $K=0$ this is immediate.

For bounded functions on disjoint sets $A,B$ this implies

$$
 |\operatorname{Cov}(f_A,g_B)|
 \le C\|f_A\|_\infty\|g_B\|_\infty |A|\,|B|
          e^{-c\,\mathrm{dist}(A,B)} . \tag{2}
$$

Indeed, for real functions the two choices $\|f_A\|_\infty\sum_{i\in A}\sigma_i\pm f_A$ are increasing, and likewise for $g_B$. Apply positive association (FKG, since the ferromagnetic weight is log-supermodular) and add inequalities with simultaneous sign reversal, then with opposite signs. Treat real and imaginary parts separately.

For $M_A=\sum_{i\in A}\sigma_i$ we have $N\le V\le CN$, $E M_A^2\le C|A|$, and $E M_A^4\le C|A|^2$. To see the fourth bound, for each ordered quadruple let $r$ be the largest distance from any one index to its nearest other index, allowing repeated positions. Isolate the index attaining $r$ and use (2) and its zero mean to bound the product expectation by $Ce^{-cr}$, with the trivial bound at zero. At distance threshold $r$ the graph on the four indices has no singleton components. Choosing one root per component and a spanning forest shows the number for any given $r$ is at most $C |A|^2(1+r)^{3d}$. Summation proves the claim.

**Gaussian scale.** Put $\varphi(\theta)=E e^{i\theta M}$. Then $\varphi(u/\sqrt V)\to e^{-u^2/2}$ at each fixed $u$. For an elementary blocking proof take cubes of side $\lfloor L^{1/4}\rfloor$ separated by corridors of width $\lceil C_0\log N\rceil$, leaving the remainder as corridors also across the periodic seam. The discarded sum has variance $o(N)$ by the preceding bound. By iterating (2) the characteristic function of the retained sum differs by $o(1)$ from that for independent copies of the cube sums, for $C_0$ sufficiently large. The cross-cube contribution to its variance is likewise $o(N)$ by pair decay. The independent array has total variance $V+o(N)$ and each cube sum is bounded by $O(N^{1/4})$, so the Lindeberg condition holds.

**Fourier damping.** Suppose $B$ has $o(N)$ sites and $Y$ is measurable on $B$. For $|\theta|\le\pi/2$,

$$
\left| E[Y e^{i\theta M_{B^c}}]\right|
\le E|Y|\, e^{-cN\theta^2}. \tag{3}
$$

Condition on everything except one sublattice outside $B$. Those spins are independent, with both probabilities bounded below by a positive constant since $K$ is fixed. Each characteristic factor has squared modulus $1-4p(1-p)\sin^2\theta$. There are at least $N/3$ such factors for large $L$. This proves (3), including the empty-set case for $\varphi$.

## 2. A local signed Fourier estimate

Let $h$ now denote a centered even function bounded by two, supported in a ball of radius $R=o(L)$, $R\ge1$. Let $A$ enlarge this ball by $D=\lceil C_1\log N\rceil$, let $B$ be the next shell of thickness $D$, and $C$ the following such shell. Write $X=M_A$, $Y=M_B$, $Z=M_C$, $U=M_{(A\cup B\cup C)^c}$, $v=|A\cup B\cup C|$. The constant $C_1$ can be chosen so that every use of (2) over distance at least $D$ below costs $O(N^{-12})$, even with the polynomial factors from a fixed number of sums. I claim

$$
 E[h e^{i\theta M}]
 =-\tfrac12\theta^2 E[hM^2]\,\varphi(\theta)
 +O\!\left(|\theta|^3 v^{3/2}e^{-cN\theta^2}+N^{-10}\right).
 \tag{4}
$$

Here and below (4) is used on $[-\pi/2,\pi/2]$. Expand $e^{i\theta X}$ through second order. Its constant term contributes only the mixing error by separation of $h$ from $A^c$. The cubic remainder has the displayed size by (3) and $E|X|^3\le C v^{3/2}$. For the term linear in $X$, expand $e^{i\theta Y}$ through first order. Now $E[hX]=0$ by spin flip and $hX$ is separated from $(A\cup B)^c$. The new remainder costs at most $C|\theta|^3 E[|X|Y^2] e^{-cN\theta^2}$ by (3), of the same order. This leaves

$$
 -\tfrac12\theta^2 E[hX^2 e^{i\theta(Y+Z+U)}]
 -\theta^2 E[hXY e^{i\theta(Z+U)}].
$$

Replace both exponentials by $e^{i\theta U}$. The error uses $|e^{ix}-1|\le|x|$, (3) and the same moment bounds. Factor each remaining expectation by (2) across $C$. Replacing $E e^{i\theta U}$ by $\varphi(\theta)$ costs at most $C|\theta|\sqrt v e^{-cN\theta^2}$ before multiplication by an $O(\theta^2 v)$ coefficient, by (3) on the removed region. Finally

$$
E[hM^2]-E[h(X^2+2XY)]
 = E[h(M-X)^2]+2E[hX(Z+U)]
$$

is negligible by (2) with $E h=E[hX]=0$. This proves (4).

We also need the sharper coefficient estimate $|E[hM^2]|\le C R^d$ without the logarithmic enlargement. Pairs of sites both within radius $4R$ together contribute at most twice the variance of the spin sum there. For any other pair, let $l>4R$ be its larger distance to the center. If both distances are at least $l/2$, separate $h$ from the pair. Otherwise separate the farther spin from the product of $h$ and the nearer spin. In either case (2) gives exponential decay in $l$ times a polynomial, summable with the number of pairs.

## 3. From Fourier estimates to every window

The lattice span is two. For even $W$ put $D_W(\theta)=\sin((W+1)\theta)/\sin\theta$, the sum of $e^{-im\theta}$ over even $|m|\le W$. With integrals over $[-\pi/2,\pi/2]$, set

$$
P_W=\Pr(|M|\le W)=\frac1\pi\int D_W\varphi\,d\theta,
\qquad J_W=\frac V\pi\int D_W\theta^2\varphi\,d\theta .
$$

Uniformly in the windows,

$$
P_W\ge c\min(1,(W+1)/\sqrt N),\qquad
J_W/P_W=b(W/\sqrt V)+o(1). \tag{5}
$$

To check this take any subsequence on which $W/\sqrt V$ converges in $[0,\infty]$. For a finite limit use Fourier inversion at each even $m$ with $u=\sqrt V\theta$. By (3) and the Gaussian limit, the individual terms for $P_W,J_W$ are respectively

$$
\frac{2}{\sqrt V}\big(\phi(x)+o(1)\big),\qquad
\frac{2}{\sqrt V}\big((1-x^2)\phi(x)+o(1)\big),\qquad x=m/\sqrt V .
$$

The errors are uniform by dominated convergence in $L^1(du)$ before inversion. Sum by Riemann approximation for a nonzero finite limit, using $(x\phi(x))'=(1-x^2)\phi(x)$. For limit zero use the values at zero directly, including the single-mass window. For an infinite limit $P_W\to1$ by Chebyshev. In $J_W$ the rescaled kernel is $\sin((W+1)u/\sqrt V)$ times $u^2\varphi(u/\sqrt V)/(\pi\sqrt V\sin(u/\sqrt V))$. The latter, extended by zero off the integration range, tends in $L^1$ to $u e^{-u^2/2}/\pi$ by (3). The Riemann-Lebesgue lemma gives $J_W\to0$. This proves (5).

Integrate (4) against $D_W/\pi$. The bound $|D_W|\le\min(W+1,C/|\theta|)$ shows that the cubic remainder integrates to at most $C(v/N)^{3/2}\min(1,(W+1)/\sqrt N)$ by rescaling. Dividing by $P_W$ yields

$$
 E[h\mid |M|\le W]=-\frac{E[hM^2]}{2V}\frac{J_W}{P_W}
                  +O\big((v/N)^{3/2}+N^{-8}\big). \tag{6}
$$

## 4. Time-dependent support

Bound the influence of initial spins outside a ball of radius $R$ by a graphical construction using rate-bounding Poisson clocks and common independent update uniforms. A discrepancy reaching the fixed local support must follow an ordered path of clock marks with at least $cR-O(1)$ steps. With bounded degree and range, summing the expected numbers of such paths bounds the error by $C\sum_{n\ge cR-O(1)}(C't)^n/n!\le C''e^{C'''t-cR}$. This follows by weighting by $e^n$ in the sum. Fixing all exterior spins initially, then averaging with the globally flipped argument, gives a local even approximation $g_{t,R}$ with this sup-norm error. Once the ball covers the torus take the exact function.

For $R_0=\lceil C_2(1+t)\rceil$ and large enough $C_2$, telescope $g_{t,R_0}$ and the successive radius increments. Apply the coefficient bound in Section 2 by homogeneity to their centered versions. The increments are exponentially small in radius, so $|\Gamma(t)|\le C(1+t)^d$. For (6) choose $R=R_0+\lceil C_3\log N\rceil$ with sup error below $N^{-12}$, center the approximation and finally restore $g_t$. This changes conditional means by at most twice the sup error and the curvature by at most $2V$ times that error. Since $v=O((1+t+\log N)^d)$ and $t=o(L)$,

$$
(v/N)^{3/2}=o((1+t)^d/N).
$$

This follows by splitting at $t=\log N$. Combining (5) and (6) now proves (1).

## 5. Checks and sources

At time zero $\Gamma(0)=-\partial_K\chi_L/d$ by bond symmetry. For an independent start, $\Gamma(0)=-2$ and exact balance raises the initial energy by $1/(N-1)$. As a second check use rate-one zero-temperature heat-bath updates on the square lattice. The conditional new spin is the sign of the four-neighbor sum in mean, with ties giving zero. Its polynomial is $3/8$ times the sum minus $1/8$ times the sum of triple products. Thus for an independent initial law conditioned on a window, writing $u_j$ for the mean product of $j$ distinct spins, applying the generator to the energy gives

$$
 e'_W(0)=-3/4+u_2/2+u_4/4 .
$$

Indeed each endpoint update contributes $u_2-(3/8)(1+3u_2)+(1/8)(3u_2+u_4)$. Hence $\Gamma'(0)=1$ by pairing with $M^2$ at the unconditioned independent start. The leading window shifts of initial energy and slope have opposite signs.

Run `python -I -B check.py` with Python 3.10+ and compare [the output](check_output.txt). The [script](check.py) enumerates all configurations and generator moves on the $4\times4$ torus, checks the conditional identities at the independent start, and also evaluates the initial curvatures at $e^{-2K}=3/4$. For growing independent systems it uses binomial counts at $W=\sqrt N$. These are tests of the formulas, with no assumption of a late-time crossing. [Work log](log.md)

The preparation question is motivated by [Akram et al., Fig. 4](https://arxiv.org/pdf/2605.13564) and the [Mpemba review](https://arxiv.org/abs/2502.01758). Related ensemble comparisons include [Cancrini and Martinelli](https://www.math-mprf.org/journal/articles/id860/) on lattice mixing and [Cancrini and Olla](https://arxiv.org/abs/1701.07705) on local limit methods for continuous systems. The calculation above targets the whole range of symmetric lattice windows for a growing dynamical support and the resulting signed crossing-time correction.
