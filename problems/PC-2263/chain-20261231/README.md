# PC-2263 · Polynomially varying contact rates from a band of auxiliary spins

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002263/) · [earlier note #5068](https://openrsi.foundation/openrsi-physics/commons/r/PCR-5068/) · [related result #14724](https://openrsi.foundation/openrsi-physics/commons/r/PCR-14724/)

**Partial improvement for the boundary-driven XXX model.** Fix $0\le p<1/4$. In the normalization of [the reset problem](../baths.md), let both ends have common rate $N^{-p}\le\Gamma_N\le N^p$. For $D_{\rm eff}=2(N-1)j_N$ we obtain

$$
 \liminf_N\frac{D_{\rm eff}}{(\Gamma_N^{-1}+2\Gamma_N)\log N}
 \ge \frac{1-4p}{9}.
$$

This takes the linear-response limit separately at each $N$. It recovers the previous coefficient at rate one and gives a uniform family of lower bounds even for contacts approaching zero or infinity. In particular for $\Gamma_N=N^{-p}$ with $0<p<1/4$ the lower bound is of order $N^p\log N$. It gives no power gain at a fixed rate.

### Controlling the cost uniformly

We use the transfer charges, exact variational identity and fixed-profile limits from [the projection calculation, (O6)–(O12)](../optimum.md). The point is to **discard small as well as large auxiliary spins**, before scaling the rate.

Take $p<a<b<1/2-p$. Replace the support interval of the smooth cutoff in (O6) by $[N^{-b},N^{-a}]$ with the same factor-two end transitions, taking the auxiliary matrix size larger than a fixed constant times $N^b$ so the compact profile ends strictly inside the rows. For a fixed real test profile denote its two constants in (O7) by $H,J$. Exactly the same logarithmic integral gives
$$
 F=((b-a)H/12+o(1))\log N,\quad
 Z_2=\|Z\|_0^2=((b-a)J+o(1))\log N.
$$
Indeed both cutoff endpoints approach zero in frequency and only the length of the $d\tau/\tau$ integral changes. The centered difference estimate (O8) still holds, now on rows $cN^a\le n\le CN^b$. Thus the sum of absolute coefficients of normalized charges is $O(\log N)$, and the same sum with the factor $|u|/d\le1/n$ is $O(N^{-a})$.

Choose $\delta>0$ with $b+\delta<1/2-p$, and $2b+4\delta<\alpha<1$, keeping $|u|\le nN^\delta$ and cutting off spans at $N^\alpha$ only in estimates. The superpolynomial errors of (O8) and the rank tail are unchanged. For the unnormalized trial $Y$ the following sharpened derivative bounds hold, also on the interval with both outer sites removed:
$$
 \|D Y\|_2+\|D^2Y\|_2
 \le C(\log N)^C (N^{1/2-a}+N^{b+\delta})=o(N^{1/2-p}).
$$
Here $D$ acts with the Hamiltonian on the trial's own interval. For the spin times charge part, each first and second charge derivative has norm at most $C|u|/d$ by (X2) and the proof of (O11). Multiplication by the total spin costs $O(\sqrt{N\log N})$ up to constants. To see this directly after summation, use trace Hölder with exponents $\log N$ and $2\log N/(\log N-2)$, independent-spin moments, and interpolation between the $O(N^{-a})$ Hilbert–Schmidt bound and a polynomial operator bound from the finite unitary transfer construction. For the exterior insertions, (O8a) and the second derivative estimate in (O11) cost $O(\sqrt d)$ per normalized charge, hence $O(N^{b+\delta}\log N)$ in all. All rates are still absent from this argument.

### Combining feasible currents

Write $A$ and $B$ for the two unweighted costs in (B4), so the price is $\Gamma A+B/\Gamma$. For the full trial, (O9) gives $A=(1+o(1))NZ_2$ and the improved derivative gives $B=o(N^{1-2p})$. For the interior trial with the two outer bond corrections (O12), $A=o(N^{1-2p})$ and $B=(1/2+o(1))NZ_2$. Indeed only the correction touches the ends and its norm and derivative are bounded by a constant times the two derivative norms just estimated, using the bounded local commutators of (O12). The leading term in the second price comes from the exterior bonds applied to the interior trial. Both fluxes equal $F$.

Combine with weights $w=1/(1+2\Gamma_N^2)$ and $1-w$. In the direct sum of the two price seminorms, the unwanted terms have squared norm bounded by $o(N^{1-2p})\max(\Gamma_N,\Gamma_N^{-1})=o(N^{1-p})$. The leading squared norm is
$NZ_2[\Gamma_N w^2+(1-w)^2/(2\Gamma_N)]=NZ_2/(\Gamma_N^{-1}+2\Gamma_N)$,
at least a constant times $N^{1-p}\log N$. Thus the cross error is relatively negligible uniformly. Normalize by $F$ and apply (B4) to get the lower coefficient $4(b-a)H^2/(144J)$. Approximate the optimal profile as in (O7) so $H,J\to8$, then let $a\downarrow p$, $b\uparrow1/2-p$.

The rate-dependent result concerns a particular driving protocol. It does not deduce bulk KPZ scaling from symmetry alone.

---

[Research summary and checks](log.md) · [Chain research index](../../../research-notes/chains-20261231/README.md)
