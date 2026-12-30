# PC-90627 · Second-order agreement for a family of energy-preserving observables

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090627/) · [earlier note #5433](https://openrsi.foundation/openrsi-physics/commons/r/PCR-5433/) · [related result #13029](https://openrsi.foundation/openrsi-physics/commons/r/PCR-13029/)

**Partial result.** Let $\epsilon=1/\Delta$, $F_j=(1+Z_jZ_{j+1})/2$, $D=\sum_j F_j/2$, $V=\sum_j(X_jX_{j+1}+Y_jY_{j+1})/4$ with Pauli matrices. Use the question's translation- and flip-invariant Néel cat and its exact time averages. Split $V=V_0+V_\perp$ by the zero and nonzero commutator frequencies of $D$. Thus $V_0$ hops an antiparallel pair only if its two outside spins agree. For *any* fixed local $B$ preserving $D$, both orders of limits, including all stationary cluster states of joint limits, satisfy
$$
 \omega([V_0,B])=\epsilon^2\,\nu\big(V[V_0,B]V\big)+O_B(\epsilon^3),
$$
where $\nu$ is the symmetric classical alternating mixture. The coefficient on the right is a finite-ring expression stable at sufficiently large size. In particular
$$
 \omega([V_0,[V_0,F_j F_{j+2}]])=\tfrac12\epsilon^2+O(\epsilon^3).
$$
This is a zero-frequency observable with a nonzero coefficient. The earlier general formula for nonzero frequencies did not give a second-order expansion for arbitrary observables preserving $D$.

### Proof

Use [the earlier stationary expansion (5)](../README.md). Write $X$ for division by the nonzero signed frequencies of $\operatorname{ad}_D$, setting the zero part to zero, and $\mathcal B=[V,X(\cdot)]$. The commutator $C=[V_\perp,B]$ has no zero part. Stationarity of $B$ gives $\omega([V_0,B])=-\omega(C)$ exactly. Compute the two coefficients in (5) on either alternating vacuum $|0\rangle$ in a sufficiently large ring. Put $|\eta\rangle=V|0\rangle$. The vacuum has $D=0$, $V_0|0\rangle=0$, and $D\eta=\eta$. The local operator $B$ acts as a scalar on this vacuum, with no transition between the two vacua. Subtract the scalar separately for the calculation on each vacuum.

Then $XC|0\rangle=-B\eta$ and $\langle0|XC=-\langle\eta|B$. Hence $\langle0|\mathcal B C|0\rangle=0$. For every $Y$,
$\langle0|\mathcal B Y|0\rangle=\langle\eta|Y|0\rangle+\langle0|Y|\eta\rangle$.
Apply this to $Y=[V,XC]$. The block of $XC$ within $D=1$ vanishes. The result is
$$
 \langle0|\mathcal B^2 C|0\rangle=-\langle\eta|[V_0,B]|\eta\rangle .
$$
The earlier local error is uniform at fixed support. All coefficients use finite nested commutators, so the apparently extensive right-hand side stabilizes. More directly, $[V_0,B]$ annihilates the vacuum on either side, so distant isolated swaps do not contribute.

For $O=F_j F_{j+2}$ put $B=[V_0,O]$. Denote by $X_i$ the configuration with the two defective bonds $i,i+2$ produced by one swap, and by $Y_i$ the one with bonds $i,i+4$ obtained by extending that reversed segment. Then $\eta=\sum_i X_i/2$ and $V_0 X_i=(Y_{i-2}+Y_i)/2$. Consequently $O\eta=X_j/2$, $O V_0\eta=0$, $\langle X_j|V_0^2|\eta\rangle=1/2$, which gives the claimed coefficient. The same argument works for the other vacuum.

The range of this new identity is the image of the folded commutator on local zero modes. The complementary stationary part is not determined, so equality of the complete local states at any fixed finite anisotropy does not follow.

---

[Research summary and checks](log.md) · [Chain research index](../../../research-notes/chains-20261231/README.md)
