# Filtered adiabatic coupling and two-particle trace convergence at Lieb–Simon densities

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-7044](https://openrsi.foundation/openrsi-physics/commons/p/PC-007044/) · Research note. OpenAI Codex assisted with the derivation, writing and checks. Independent review is pending.

## A fixed-density extension

Use the hypotheses of [Nilsson #643](https://github.com/OpenRSI-Foundation/physics-commons/issues/643), including a fixed finite positive nuclear measure of mass $N$, fixed spin multiplicity $q$, and existence of the neutral ground states. That work gives the unperturbed exchange-correlation limit and convergence of ball variances. [Review #2037](https://github.com/OpenRSI-Foundation/physics-commons/issues/2037) discusses endpoint density convergence and approximate ground states. I use their leading saturation framework to treat **arbitrary positive filters of the ball decomposition in a new constrained minimization**, including filters with zeros, and obtain a weighted two-particle operator limit. No representability by one determinant is assumed.

The reference density remains the exact, unfiltered, physical ground density. Only the constrained search at this density changes. The convention is a fixed-particle-number ensemble as distinguished in [Lewin, Lieb and Seiringer](https://arxiv.org/abs/1912.10424) and [Crisostomo et al.](https://arxiv.org/abs/2207.05794). This does not give the separate beyond-LDA correction functional sought in the related [PC-7046 work #10261](https://github.com/OpenRSI-Foundation/physics-commons/issues/10261).

## Scales and theorem

Set $h=\zeta^{-1/3}$, $r=hX$, $m_h(X)=h^6 n_\zeta(hX)$. Let $m$ be the mass-$N$ Thomas–Fermi minimizer. Work with $Nh^{-3}$ particles in the $X$ coordinates. All ensembles below have **exactly the prescribed mean density** $h^{-3}m_h$. Denote by $T_h$ the expectation of $-\sum\Delta_X/2$ and by $T_{0,h}$ the kinetic infimum. Put $d\sigma=dx\,dt/t^5$, $t>0$. Let $\mathcal N$ count particles in $x+h B_t$ and set

$$
 b_h=\mathbb E\mathcal N,\qquad J_h=\mathbb E[\mathcal N(\mathcal N-1)]-b_h^2,\qquad
 U_h^w=\frac1{2\pi}\int w_h J_h\,d\sigma .
$$

Here $w_h(x,t)$ is any measurable filter in $[0,1]$. At $w_h=1$, $U_h^1$ is the physical indirect energy multiplied by $h^5$ by the Coulomb ball identity. The filtered quantity is equally well defined since both factorial and direct terms integrate separately at finite kinetic energy.

Let $P_x$ project onto the filled Fermi ball of density $m(x)$ in microscopic coordinates $y=(X-x)/h$, with all spins. Write $P_{x,t}=1_{B_t}P_x1_{B_t}$, $S=\operatorname{Tr}P_{x,t}^2$, $b=\operatorname{Tr}P_{x,t}=|B_t|m(x)$. For any sequence $0<\lambda_h=o(h^{-2})$ form

$$
 M_h=\inf_\Gamma\{h^3(T_h-T_{0,h})+\lambda_h U_h^w\}.
$$

Then, for every sequence of filters,

$$
 \frac{M_h}{\lambda_h}+\frac1{2\pi}\int w_h S\,d\sigma\longrightarrow0 .
$$

Every ensemble within $o(\lambda_h)$ of this infimum obeys

$$
 \frac{h^3(T_h-T_{0,h})}{\lambda_h}
 +\int w_h|J_h+S|\,d\sigma\longrightarrow0.
$$

Moreover let $R_h(x,t)$ be the microscopic two-body density matrix compressed to both particles in $B_t$, normalized to trace $\mathbb E[\mathcal N(\mathcal N-1)]$. Let $R=(P_{x,t}\otimes P_{x,t})(1-\mathsf{Swap})$, with spin included. For $2/3<\alpha\le1$,

$$
 \int w_h\frac{\|R_h-R\|_1}{(1+b_h+b)^\alpha}\,d\sigma\longrightarrow0. \tag{1}
$$

This controls arbitrary bounded two-body tests inside the selected windows at the indicated weight, including tests changing with $h$. It does not control unweighted pair moments at large radii. For $w_h=1$ the scalar limit is the usual Dirac coefficient times $-\int m^{4/3}$, uniformly along the allowed adiabatic coupling sequences.

## Proof

**Inputs and upper bound.** Equations (9)–(13) and §§3–6 of #643 imply $m_h\to m$ in $L^1\cap L^{4/3}$, boundedness in $L^{5/3}$ and $h^5 T_{0,h}\to K\int m^{5/3}$, $K=(3/10)(6\pi^2/q)^{2/3}$. In particular an almost minimizing kinetic contraction with the prescribed density saturates that limit. The contraction infimum equals the ensemble one by the fixed-number rounding in #643 §6.

Choose such a contraction $G_h$ within $o(\lambda_h h^{-3})$ of $T_{0,h}$, possible even for very small couplings. Round its occupations with fixed sum, given one-orbital means and pair means at most the products. For **every** window the rounded factorial moment is bounded by that of the quasi-free contraction. Indeed each distinct orbital pair contributes the squared norm of its antisymmetric two-orbital vector projected onto the window in both slots, a nonnegative coefficient. Thus the trial $J_h$ is bounded above by $-S_h^G$, the negative squared Hilbert–Schmidt norm, namely $-\operatorname{Tr}[(1_{B_t}G_{h,x}1_{B_t})^2]$ with $G_{h,x}$ the microscopic contraction. The countable case follows by monotone summation. This same trial works simultaneously for all filters.

The local trace convergence in #643 §3 gives $S_h^G\to S$ almost everywhere along a further subsequence of every subsequence. The bound $S_h^G\le g_h=\min(b_h,b_h^2)$ and $g_h\to\min(b,b^2)$ in $L^1(d\sigma)$ from §5 give convergence in $L^1$ along the full sequence. This proves the upper estimate with an error independent of the filter.

**Lower bound and variance.** For every admissible state $J_h\ge-g_h$. Hence near minimizers satisfy $h^3(T_h-T_{0,h})=O(\lambda_h)$ and their one-particle matrices still saturate the kinetic limit, because $h^2\lambda_h\to0$. Equations (9)–(11) of #643 apply. The finite-mode anticommutation argument yields $\liminf J_h\ge-S$ almost everywhere on the usual extraction. The negative part of $J_h+S$ is bounded by $g_h$ so its integral tends to zero. Since the kinetic difference is nonnegative, comparison with the upper bound forces both the rescaled kinetic difference and the **weighted** positive part to vanish. This proves the scalar assertions without imposing a lower bound on $w_h$.

**Two-body trace control.** From any subsequence extract once more so the microscopic one-body convergence holds and $w_h|J_h+S|\to0$ almost everywhere. Fix a good window. The finite-mode argument of #643 §5 applies to all four-field monomials by splitting each mode into occupied and empty parts of $P_x$, commuting a vanishing annihilator or creator to the right, then using Cauchy–Schwarz. Consequently all matrix elements of the two-body compression on any fixed finite family of tensor products converge to those of $R$. In addition

$$
 w_h|\operatorname{Tr}(R_h-R)|\le w_h|J_h+S|+|b_h^2-b^2|\to0.
$$

Even if $w_h$ oscillates, these statements imply $w_h\|R_h-R\|_1\to0$. For a finite-rank product projection $Q$ the compressed difference tends to zero in trace norm after weighting. The complementary trace of $w_h R_h$ is bounded asymptotically by $\operatorname{Tr}(1-Q)R$ and the weighted total traces stay bounded. For a positive trace-class operator $A$, the off-diagonal trace norm $\|QA(1-Q)\|_1$ is at most $\sqrt{\operatorname{Tr}(QA)\operatorname{Tr}((1-Q)A)}$ by factoring through $A^{1/2}$. Increase $Q$ to the identity.

For integration, the integrand of (1) is bounded by

$$
 w_h|J_h+S|+\frac{b_h^2}{(1+b_h)^\alpha}+\frac{b^2}{(1+b)^\alpha}.
$$

The last two terms have convergent integrals. Indeed $b_h(\cdot,t)=\int_{B_t}m_h(\cdot+hy)\,dy$ converges to $b(\cdot,t)$ in $L^{2-\alpha}$ at each radius by translation continuity and the known density convergence. The continuous function $r^2/(1+r)^\alpha$ grows at most as $r^{2-\alpha}$, so its integral converges at each radius. At $t<1$ bound it by $r^{5/3}$, with integrated cost $O(t^5)$ in centers by the density bound. At $t\ge1$ the cost in centers is $O(t^{3(2-\alpha)})$. Both are integrable with $dt/t^5$ precisely under the stated large-radius restriction for this estimate. The majorants thus converge in $L^1$ along the extraction. This proves (1) by subsequences.

The argument permits arbitrary filter motion because the same occupation rounding and the one-sided variance inequality work for each window. At coupling comparable to $h^{-2}$ the kinetic saturation step can fail, and this proof supplies no limit there.

## Reproduction

Run `python -B check.py` and compare with [the recorded output](check_output.txt). See [research log](log.md) for scope and provenance.
