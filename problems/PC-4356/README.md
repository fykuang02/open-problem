# PC-4356 · Low-energy tests of the proposed transverse singlet exponents

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-004356/) · [Work log](log.md) · [Checks](check.py) · [Output](check_output.txt)

## Result

A slow coherent power law with $0<K<1$ forces two quantitative features in **number-conserving** spectroscopy on the specified eight-leg cylinder. For a length-$R$ pair source of unit coefficient norm matched to the leading harmonic, the pair removal plus addition weight within energy $D/R$ is of order $R^{1-K}$ for sufficiently large fixed $D$. A regularized inverse-energy moment grows as $R^{2-K}$. For $K>1$ these quantities are at most constant and linear respectively. For a coherent tail the larger inverse moment of the two packets still has a lower bound of order $R^{2-K}$. These statements require pair-sector stability, as detailed below. They impose no dispersion law, spin gap, Luttinger description or charge-sector gap.

There is also a finite-cylinder result without stability or power-law assumptions. A signed contrast of **positive** spectral measurements below an explicit cutoff of order $(\log R)/R$ reconstructs the inter-block correlator with a prescribed inverse-power error. Energies here are relative to a chemical potential and the cutoff is one-sided.

This is a partial result. It separates predictions of proposed fits by a dynamical test and gives bounds for implementing the test. It does not determine the spectrum, prove a power law, or establish either exponent.

## 1. Finite-cylinder setting

Set $J_1=\hbar=1$, $t_1=3$, $t_2=0$ or $-0.6$, and $J_2=(t_2/3)^2$. Use the projected Hamiltonian in the question, open axially, periodic around the eight sites. Let $\Omega$ be an exact canonical ground vector at $N=7L$ electrons on $L$ rungs, with energy $E_N$. Fix one transverse position $y$ and write $b_x=\Delta_y(x,y)$. Its norm is one because it maps the spin singlet to the empty bond. For any real $\mu$ let

$$
 H'=H-E_N-\mu(\widehat N-N),\qquad
 P_\pm(dE)={\bf1}_{dE}(H'|_{N\pm2}).
$$

For $X,Y$ linear combinations of the $b_x$ define a sesquilinear spectral measure

$$
 d\nu_{XY}=\langle X^\dagger P_-(dE)Y\rangle+
             \langle Y P_+(dE)X^\dagger\rangle,\qquad
 W_w(X)=\int w(E)\,d\nu_{XX}.
$$

Angle brackets use $\Omega$. The second summand has the reversed order. For real $w\ge0$ the integrated matrix is positive semidefinite. Each diagonal can be obtained from the two sector-resolved spectra of $X\Omega$ and $X^\dagger\Omega$. For two packets $A,B$ on disjoint rungs, $\int d\nu_{AB}=2C$, $C=\langle A^\dagger B\rangle$, by even fermion parity. In particular

$$
 W_w(A+zB)-W_w(A-zB)=4\operatorname{Re}\left(z\int w\,d\nu_{AB}\right),
 \qquad z=1,i.                                                     \tag{1}
$$

Take $A$ left of $B$, with nearest axial separation at least $R$ and each coefficient vector of one-norm at most $\sqrt R$. Define

$$
 M=3(6+2\cosh 2)+|t_2|(4+4\cosh 2),\quad
 T=\tau R,\quad \tau=1/(2M),\quad \epsilon_R=(8R/\pi)e^{-R}.
$$

In the two models $\tau$ is approximately $0.01232341$ and $0.00961493$. These are conservative choices from a propagation bound.

## 2. Two filter estimates

The two weights below have different uses. First, with

$$
 w_T(E)=1-\frac{2}{\pi}\int_0^T(1-t/T)\frac{\sin(tE)}{t}\,dt ,
$$

one has

$$
 \left|2C-\int w_T\,d\nu_{AB}\right|\le\epsilon_R .                \tag{2}
$$

Indeed for $s=TE$ the derivative of $1-w_T$ with respect to $s$ is $\pi^{-1}(\sin(s/2)/(s/2))^2$, whose integral over the positive half-axis is one by Parseval for a unit interval. Thus $0\le w_T\le 2$ on the line and, for $E>0$,

$$
 0\le w_T(E)\le\min(1,4/(\pi TE))\le\frac{1+4/\pi}{1+TE}.        \tag{3}
$$

Second, for $R\ge2$, $p>0$, $u=p\log R$, put $\alpha=u/T^2$, $\Lambda=2u/T$ and

$$
 g(E)={\bf1}_{E\le\Lambda}\operatorname{erfc}\left(E/(2\sqrt{\alpha})\right).
$$

Then

$$
 \left|2C-\int g\,d\nu_{AB}\right|\le
 \epsilon_R+R^{1-p}\left(2+\frac{2}{\pi u}\right).                 \tag{4}
$$

For example, $p=4$ gives an additive $O(R^{-3})$ error. If the computed integral has uncertainty $\eta$, add $\eta$ to the right side before dividing by two. Missing parts of either positive diagonal in (1) must be included in the uncertainty. Formula (4) applies to individual sites as well. If $E<0$ is possible, all such transitions must be retained. They cannot be dropped by using an absolute energy cutoff.

### Proof of the propagation and filter bounds

We use the commutator filtering method of [Hastings and Koma](https://arxiv.org/pdf/math-ph/0507008). Here the low-energy matrix elements are kept explicitly. Put $D(t)=\langle[A^\dagger(t),B]\rangle$ for evolution by $H'$. Then

$$
 |D(t)|\le 4 R e^{-2R}(e^{2M|t|}-1).                               \tag{5}
$$

For details, remove the number term by a phase. A projected hopping and exchange term $h_e$ on a bond has norm $\max(|t_e|,J_e)=|t_e|$ in both models. The single-electron block hops, the two-electron singlet has energy $-J_e$, and the triplets and vacuum have energy zero. For a single pair of separated bonds the usual iteration gives a sum over chains of $n\ge1$ consecutive intersecting interaction bonds joining the supports, each chain weighted by

$$
 2\frac{(2|t|)^n}{n!}\prod_{j=1}^n\|h_{e_j}\|.
$$

To see this, take the supremum of the commutator norm with the fixed right bond over norm-one even operators on a left set $S$. Differentiate the commutator, using only terms meeting $S$ in the derivative of the left operator. Jacobi gives a unitary rotation of the commutator plus source terms bounded by twice the norm of each incident interaction times the corresponding supremum on that interaction bond. Integrate and iterate, starting with the initial bound $2$ on overlapping supports and zero otherwise. Bounded degree makes the factorial remainder vanish.

Encode each chain by choosing a connecting site at each intersection including both ends. Summing over all such choices overcounts. From site $i$ the sum of outgoing weights, tilted by $e^{2(x_j-x_i)}$, equals at most

$$
 \sum_{e\ni i}\|h_e\|\sum_{j\in e}e^{2(x_j-x_i)}\le M .
$$

The path tilt is at least $e^{2R}$. There are two starting sites, giving (5) after summing the exponential series and the two packet norms. This uses the full transverse width without a rung-sized interaction norm.

By spectral expansion,

$$
 D(-t)-D(t)=2i\int\sin(tE)\,d\nu_{AB}.
$$

Thus a filter $1-w=(2/\pi)\int_0^T h(t)\sin(tE)\,dt/t$ with $|h|\le1$ costs at most

$$
 \frac{8R}{\pi}e^{-2R}\int_0^T\frac{e^{2Mt}-1}{t}\,dt
 \le\frac{8R}{\pi}e^{-2R}(e^{2MT}-1)\le\epsilon_R .
$$

This proves (2). Taking $h=e^{-\alpha t^2}$ and extending the integral to infinity gives the error function by differentiating in $E$. The extra cost is at most $(4R/\pi)\int_T^\infty e^{-\alpha t^2}dt/t\le 2R e^{-u}/(\pi u)$ by $|D|\le2R$. Finally $\operatorname{erfc}(x)\le e^{-x^2}$ for $x\ge0$ and the total variation of $\nu_{AB}$ is at most $2R$ by Cauchy–Schwarz. Truncation above $\Lambda$ costs at most $2R e^{-u}$, proving (4).

## 3. Consequences in a stable pair sector

Assume $E_{N+2}+E_{N-2}\ge 2E_N$, using the sector minima. Choose $\mu=(E_{N+2}-E_{N-2})/4$. This makes the two sector bottoms equal to the nonnegative half second difference. Only this pair-sector stability is used. Define a regularized response

$$
 \chi_T(X)=\int\frac{d\nu_{XX}}{E+1/T},\qquad S_X=\int d\nu_{XX}.
$$

This is a sum of two **shifted resolvents**. It is finite even at a degeneracy and can be evaluated without resolving individual states. It is distinct from the static uniform susceptibility. Positivity, (2) and (3) give

$$
 \sqrt{\chi_T(A)\chi_T(B)}
 \ge\frac{T}{1+4/\pi}\left(2|C|-\epsilon_R\right),
 \qquad \chi_T(X)\le T S_X .                                      \tag{6}
$$

Further, if $F_D(X)=\nu_{XX}([0,D/R])$, then

$$
 \sqrt{F_D(A)F_D(B)}
 \ge 2|C|-\epsilon_R-\frac{4\sqrt{S_A S_B}}{\pi\tau D}.             \tag{7}
$$

Split (2) at $D/R$, and apply Cauchy–Schwarz to each part using (3). If $G=(E_{N+2}+E_{N-2}-2E_N)/2$ is positive, (3) also gives $G\le 4\sqrt{S_A S_B}/[\pi T(2|C|-\epsilon_R)]$ whenever the denominator is positive.

### Scaling test

Take a bulk translation-invariant limit in the axial direction, first $L\to\infty$ at each fixed $R$, after solving the finite problem without truncation. The inequalities also work with liminfs and limsups if spectral limits fail to exist. Suppose

$$
 \langle b_x^\dagger b_{x+r}\rangle
   =a e^{iQr}r^{-K}+o(r^{-K}),\qquad a\ne0,\quad K>0.              \tag{8}
$$

Use $R$-site blocks $0,\ldots,R-1$ and $2R,\ldots,3R-1$ with coefficients $e^{-iQx}/\sqrt R$ in each. A Riemann sum gives

$$
 C=(a I_K+o(1))R^{1-K},\qquad
 I_K=\int_0^1\int_0^1(2+y-x)^{-K}\,dx\,dy>0.
$$

The same conclusion holds with finitely many distinct leading harmonics of this exponent when the packet selects one, by summation by parts on the other oscillations. An arbitrary unsigned envelope alone need not imply this coherent lower bound. For either packet $X$, same-rung contributions to $S_X$ are at most two. Disjoint even operators commute, giving

$$
 S_X\le2+4\sum_{r=1}^{R-1}(1-r/R)|\langle b_0^\dagger b_r\rangle|.
$$

Thus for $K<1$, both $S_X$ are at most $B R^{1-K}$ at large $R$, with any $B>4|a|/[(1-K)(2-K)]$ under (8). Take $D>4B/(\pi\tau |a| I_K)$ in (7). The geometric mean is then bounded below by a positive constant times $R^{1-K}$, and the individual upper bounds force the same order for both packets. Applying (6) similarly proves

$$
 F_D(X)=\Theta(R^{1-K}),\qquad \chi_T(X)=\Theta(R^{2-K})
 \quad(0<K<1).                                                    \tag{9}
$$

For finitely many leading harmonics replace $|a|$ in the condition on $B$ by the sum of their magnitudes. At $K=1$ the response is at most $O(R\log R)$. At $K>1$ it is at most $O(R)$ and the larger of the two responses is $\Omega(R^{2-K})$ by (6). If spectral limits are translation invariant the latter lower bound holds for both.

The carrier $Q$ need not be known in advance if the response is maximized over all unit two-norm coefficient vectors on each of these two blocks. For every such vector the upper bound on $S_X$ is unchanged since $\sum_x|f_x f_{x+r}|\le1$ for every shift. The lower bound follows by including the matched packet. In particular, if the optimal response has a log-log exponent $s>1$ and (8) holds, then $K=2-s$.

## 4. A finite-volume error test for trial vectors

For either sector let $M_\pm=H'|_{N\pm2}+1/T$ and take $d_-=X\Omega$, $d_+=X^\dagger\Omega$. For one sector suppress its subscript. Given any trial vector $v$, write

$$
 V=2\operatorname{Re}\langle d,v\rangle-\langle v,M_\pm v\rangle,\qquad
 h=d-M_\pm v.
$$

Completing the square gives the sector contribution to $\chi_T(X)$ as $V+\langle h,M_\pm^{-1}h\rangle$. It lies between $V$ and $V+T\|h\|^2$. This uses the stability hypothesis and avoids resolving small level spacings in the addition or removal spectra.

For use with truncation, suppose certified approximations satisfy $\|\widetilde\Omega-\Omega\|\le\eta$ and $\|\widetilde M_\pm-M_\pm\|\le\delta$, the latter allowing an energy reference error. Define $\widetilde V,\widetilde h$ with the approximate inputs. The triangle inequality and $\|X\|\le\sqrt R$ give an enclosure for the sector contribution

$$
 \left[\widetilde V-b,\quad
       \widetilde V+b+T(\|\widetilde h\|+\sqrt R\,\eta+\delta\|v\|)^2\right],
 \quad b=2\sqrt R\,\eta\|v\|+\delta\|v\|^2 .
$$

Add the two intervals. This is conditional on the stated input errors and requires the full residual norm. A discarded Schmidt weight alone does not supply such an $\eta$. For example, a normalized canonical trial vector with energy excess at most $e$ above a nondegenerate ground state and a certified gap $\gamma>0$ in the same sector permits $\eta=\sqrt{2e/\gamma}$ after phase alignment, by spectral expansion.

## 5. What would distinguish the fits?

[Chen et al., Figs. 3–4](https://arxiv.org/pdf/2311.15092) discuss disparate finite-size fits. Inserting their candidate values into the test gives the following necessary behavior of the **larger** regularized response if (8) holds in the stable regime.

| hopping ratio | candidate $K$ | required growth for $T=\tau R$ |
|---|---:|---|
| $-0.20$ | 0.35 | $\Theta(R^{1.65})$ |
| $-0.20$ | 1.64 | $\Omega(R^{0.36})$ and $O(R)$ |
| 0 | 1.84 | $\Omega(R^{0.16})$ and $O(R)$ |

The small 0.08 fit shown for the pure model in their Fig. 4 uses a longitudinal bond and is not taken as a transverse measurement. The negative-hopping grand-canonical run does not enforce the exact canonical density. The numbers in the table are hypotheses to test. See also the [earlier cylinder calculations](https://arxiv.org/pdf/2304.03963) and the [infinite-cylinder study](https://arxiv.org/pdf/2609.37191), the latter at a different $J/t$. No finite-bond-dimension data are used as ground-state bounds here.

For example, a certified at-most-linear response at $-0.20$ would exclude the coherent 0.35 hypothesis. The estimates do not distinguish all exponents above one by the diagonal response alone. For those, (1) and (4) offer a contrast with a controlled high-energy remainder, but cancellations and numerical state errors would still need control.

## Checks

Run `python -B -I -X utf8 check.py` with Python 3.14.0 and the standard library. The script checks the constants, the block integrals and the order of conjugation and signs in both filters. It uses an open hard-core hopping chain in the one-particle state, with two-particle wavefunctions given by Slater determinants restricted to ordered sites. It tests both a stable and an unstable choice of energy reference. The toy system checks identities only. The eight-leg spectrum has not been simulated.
