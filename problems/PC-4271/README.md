# A projected-response test for the exponent in CaCuO₂

[Schmid et al., Eqs. (4)–(8), Appendix J and Fig. 21](https://arxiv.org/pdf/2303.06672) report exponents 0.60 and 0.58 at hole densities 0.101 and 0.167 on a $24\times24$ lattice. [Kaneko and Imada, Figs. 13, 14 and 26](https://arxiv.org/pdf/2606.08181) compare extended tails in the pair amplitude and an emergent attraction. Here are restrictions on continuing such a tail towards infinite repulsion. They concern exact eigenbranches or explicitly specified smooth state families. No convergence of the variational optimization to an exact branch is assumed or proved.

Write $V=L^2$, $x=|t_1|/U=J/(4|t_1|)$ and use units $|t_1|$. At fixed particle number let
$$
 H(x)=D/x+K,\qquad D=\sum_i n_{i\uparrow}n_{i\downarrow}.
$$
The hopping and intersite density interactions in $K$ are fixed. Let $O$ be the shell average of the Hermitian pairing operator in the cited Eqs. (4)–(7), normalized by the number of sites and shell displacements. Explicitly, use the average over all $i$ and $r$ with $\sqrt{2}L/4<|r|<\sqrt{2}L/2$ in the periodic square, of
$(\Delta_i^\dagger\Delta_{i+r}+\mathrm{h.c.})/2$.
Here $\Delta_i$ sums the four nearest-neighbor singlet annihilators $(c_{i\uparrow}c_{j\downarrow}-c_{i\downarrow}c_{j\uparrow})/\sqrt2$ with horizontal sign plus and vertical sign minus. Then $\|O\|\le32$ by the triangle inequality. Write $C=\langle O\rangle$ and $F=\sqrt C$ where positive. The shell operator need not be positive.

## Which powers can persist at fixed size?

The matrix $D+xK$ is analytic at zero. [Rellich's theorem, as stated by Barbarino and Noferini, Theorem 1.1](https://arxiv.org/pdf/2211.15539), gives analytic real-parameter branches of normalized eigenvectors. For sufficiently small positive $x$ the ordering of any two such eigenvalues is constant, including identical ties. Thus on any one such branch, also for the equal ground-space mixture, $C$ is real analytic at zero. If positive and nonzero for small $x>0$, then
$$
 F(x)=x^{m/2}(c+O(x)),\quad c>0,\quad m\in\{0,1,2,\ldots\}.
$$
The result also holds for an analytic variational branch. Arbitrarily varying superpositions in a degenerate eigenspace need not obey it. In particular neither fitted exponent is an asymptotic exponent under these hypotheses. A genuine square-root law is possible for a shell zero with a nonzero first derivative. For the distinct positive operator $(\sum_i\Delta_i)^\dagger(\sum_i\Delta_i)/V^2$, positivity on the continued negative-$x$ branch forces even $m$. Comparing the two definitions can separate effects of the shell cutoff at finite size.

## A test that resolves the exchange coefficient

Let $P$ denote the no-doublon projector, $Q=1-P$, and $R=QD_Q^{-1}Q$ on the positive sector, extended by zero. Suppose $PKP$ restricted to $P$ has simple ground state $v$ of energy $e$, possibly within a fixed symmetry sector. Put
$$
 W=PKRKP,\qquad S=(PKP-e)^{-1}_{P\ominus v}
$$
with $S$ extended by zero. To first order the ground branch in parallel gauge has
$$
 \psi'(0)=SWv-RKv,\qquad
 C'(0)=2\operatorname{Re}\langle v|O(SW-RK)|v\rangle .
 \tag{1}
$$
Indeed, eliminating $Q$ at energy $E$ produces the operator
$PKP-xPKQ[D_Q+xQ(K-E)Q]^{-1}QKP$ on $P$, and the eliminated vector is $-xRKv+O(x^2)$. Nondegenerate perturbation on $P$ gives (1).

With density interactions the only intermediate states reachable from $P$ by one hop into $Q$ have one doublon. The same-bond nearest-neighbor part of $W$ is $4\sum_{\langle ij\rangle}(\tfrac14 n_i n_j-\mathbf S_i\cdot\mathbf S_j)$ projected to $P$: the singlet couples with magnitude $\sqrt2$ to each of two doublon states and the three triplets are blocked. Thus its contribution to the effective Hamiltonian is the usual superexchange with coefficient $J/|t_1|=4x$. The other hoppings, different-bond terms and the direct observable term $-RKv$ enter (1) at the **same order** in $x$. Testing a leading $F\sim c\sqrt{J/(4|t_1|)}$ requires both $C(0)=0$ and positivity of the entire (1), which then equals $c^2$.

## Quantitative obstruction on a finite window

Write $A=\|K\|>0$ and let $g>0$ be the first gap of $PKP$ on $P$ in the selected sector, with at least two levels. Put $\rho=g/(16A^2)$. Then for $0<3x<\rho$ the same ground branch satisfies
$$
 |C(3x)-2C(2x)+C(x)|
 \le 4\|O\|(x/\rho)^2(1-3x/\rho)^{-3}. \tag{2}
$$
For complex $|x|\le\rho$ and $|z-e|=g/2$ one has $g\le2A$, $|z|\le2A$, so the inverse on $Q$ in the preceding elimination has norm at most $8/5$. The correction on $P$ has norm at most $g/10$. The Schur inverse has norm at most $5/(2g)$. In the block inverse for $H-z$, both triangular factors have norm at most $1+1/5$ and the remaining diagonal blocks are bounded by $5/(2g)$ and $8\rho/5$ respectively. Therefore the full inverse has norm at most $4/g$ and extends analytically to $x=0$. Its contour projector has rank one by continuation, with norm at most two. For small positive $x$ it selects the ground state by the elimination above. No other eigenvalue can cross it within the disk along the positive axis. The holomorphic trace of $O$ against that projector is bounded by $2\|O\|$, since its rank is one. Cauchy coefficient bounds at zero and twice integrating the second derivative give (2). The extensive norm makes this conservative for large lattices.

A size-independent version tests the **actual response**. Suppose the three values at $jx$, $j=1,2,3$, differ from $C_* (jx)^{2p}$ by at most a relative $\epsilon$, with $C_*>0$. Then
$$
 \sup_{[x,3x]} |C''|
 \ge C_* x^{2p-2}
 [3^{2p}-2\cdot2^{2p}+1-\epsilon(3^{2p}+2\cdot2^{2p}+1)]_+ .
 \tag{3}
$$
This follows from the same second difference for any twice differentiable branch. For 0.60 and 0.58 the right side requires curvature of order at least $x^{-0.80}$ and $x^{-0.84}$ respectively, provided errors are sufficiently small. The accompanying program gives the precision required for each exponent. In particular any thermodynamic continuation with a bounded second derivative in $J$ is excluded, regardless of doping.

For a differentiable pure state family there is a second test that avoids taking two derivatives. If $\mathrm{Var}(O)\le B C/V$ throughout $[x,2x]$, then with $\chi=\|(1-|\psi\rangle\langle\psi|)\psi'\|^2$,
$$
 \sup_{[x,2x]} \chi/V
 \ge \frac{[F(2x)-F(x)]^2}{B x^2}.
$$
Indeed $|C'|\le2\sqrt{\mathrm{Var}(O)\chi}$ by projection. Assume $C>0$ on this interval. The bound hence tests the same divergent powers with only two amplitudes and a fluctuation budget. This variance assumption requires an independent check, particularly in the presence of gapless modes.

These are exclusion tests and a coefficient formula. Neither the actual response of the optimized CaCuO₂ state nor the reason for the near equality of the two fitted exponents has been determined here. A short finite-range fit need not resolve the curvature in (3).

## Research record

[PC-4271](https://openrsi.foundation/openrsi-physics/commons/p/PC-004271/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy checks the projected response and curvature bounds on a small auxiliary block, the singlet exchange coefficient and the precision thresholds for the two exponents.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
