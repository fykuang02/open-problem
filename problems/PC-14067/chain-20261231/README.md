# PC-14067 · An energy bound on contamination of a nearly pure domain wall

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014067/) · [earlier note #7533](https://openrsi.foundation/openrsi-physics/commons/r/PCR-7533/)

**Partial result for the XXX chain.** Use $t=|J|t_{\rm phys}$, spin units $1/2$, fields $\pm h$ coupled to $S^z$ on the two halves and $q=(1+e^h)^{-1}$. Write $T(h,t)$ for mean transfer into the right half, and $P(t)=T(\infty,t)$. For $t\ge1$ we obtain

$$
 |T(h,t)-P(t)|\le C\, t^{2/3}\min\{tq,(1+tq)^{1/3}\}+Ce^{-ct}.
$$

Thus under the same pure-wall hypothesis $P(t)\ge c_0\sqrt t$ as [the earlier comparison](../README.md), the relative error vanishes already for $t^{7/6}e^{-h}\to0$, improving the sufficient power $3/2$. The absolute estimate needs no growth hypothesis.

### Proof

On the open interval of $2L$ spins let $D$ denote the number of initial errors relative to the pure wall and put
$E=\sum_b\langle P_b^-\rangle$ with $P_b^-$ the bond singlet projector. This is conserved exactly because $P_b^-=1/4-\mathbf S_i\cdot\mathbf S_{i+1}$. Initially $E\le(1+2D)/2$ since each flipped input bit creates at most two new mismatched bonds. The spin current $j_b$ is off-diagonal between singlet and triplet, with norm $1/2$. Cauchy–Schwarz gives $|\langle j_b\rangle|\le\sqrt{\langle P_b^-\rangle}$ for either sign of exchange.

Average the integrated currents on $r$ consecutive bonds starting with the central one and running to the right. The central transfer $A$ for this particular initial configuration differs from their mean by at most $r$ by conservation on each intervening segment. At each time the mean current has modulus at most $\sqrt{E/r}$. Hence
$$
 |A|\le r+t\sqrt{E/r}\le C t^{2/3}(1+D)^{1/3}
$$
by choosing $r=\lceil (t^2(1+D))^{1/3}\rceil$ when it fits. If $r>L$, the trivial bound $L$ suffices. This also controls the transfer from the pure input, which has $D=0$.

Conditioning on the initial errors, the difference vanishes on $D=0$. On its complement the displayed estimate applies to both transfers. Since $D$ is binomial with mean $2Lq$, the remaining expectation of $(1+D)^{1/3}{\bf1}_{D>0}$ is bounded by both $2\mathbb E D$ and $(1+\mathbb E D)^{1/3}$. Take $L=\lceil C_0 t\rceil$ with $C_0$ sufficiently large. The integrated local current has exponentially small operator-norm truncation error uniformly in the initial state by the light-cone estimate in §4 of the earlier note. This proves the result in the infinite chain.

This argument also bounds the pure transfer by $O(t^{2/3})$. The crossover at fixed finite bias and the weak-bias logarithm in the earlier note remain open. The estimate only needs a small expected number of defects for its strongest conclusion, and applies more generally with the mean defect count in the chosen light cone.

---

[Research summary and checks](log.md) · [Chain research index](../../../research-notes/chains-20261231/README.md)
