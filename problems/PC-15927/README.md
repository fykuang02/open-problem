# A deterministic observation time for a static random chain

**Partial result for [PC-15927](https://openrsi.foundation/openrsi-physics/commons/p/PC-015927/).** For every $1<\alpha<2$ there is one independent centered static law of local dimension six and a pure product state such that at dyadic distances $r$, almost surely for all sufficiently large $r$, the squared commutator satisfies

$$
F_r(T_r)>1,\qquad T_r\sim C_\alpha r^{\alpha/2},\qquad
\sup_{0\le t\le u T_r} F_r(t)\le u^2 c^2 \quad (0\le u\le 1).
$$

The second bound holds for every realization. Thus the first crossing of one occurs at order $r^{\alpha/2}$. At that predetermined observation time the signal can be made arbitrarily close to two with probability tending to one by choosing the construction for the requested tolerance.

[Result #7548](https://github.com/OpenRSI-Foundation/physics-commons/issues/7548) already rules out a universal linear cone. Its [trail construction](https://github.com/QingyunQian/OpenProblemHunter/blob/e3ea9f40da8c323bba40a7a7ddfa33a96411cffc/problems/PC-015927-result/proof.md) attains a supremum approaching four on a longer window, with a nondegenerate distribution at fixed scaled times. Here a frozen qubit at each site supplies orthogonal functions of the initial state. A variance bound on the exact echo removes sample-dependent timing.

## Model

At each site use three path states (blank, cursor, mark) and a qubit with Pauli $Z$. Run the zero path along the negative integers from 0. For all sufficiently large dyadic $r$ run a right path from $r$ through $r+\lfloor r/4\rfloor$. On every consecutive oriented pair use an independent symmetric sign times

$$
|\mathrm{mark},\mathrm{cursor}\rangle\langle\mathrm{cursor},\mathrm{blank}|+\mathrm{h.c.}
$$

acting trivially on the qubits. Fix a small $\kappa>0$. Let $m=\lfloor\kappa r^{\alpha/2}\rfloor$ and $g=(2r)^{-\alpha}$. Between each of the first $m$ sites of the zero path and each of the first $m$ sites of this right path put

$$
g\eta_{ij}(P_i Z_i)(P_j Z_j),
$$

where $P$ projects on the mark and all edge signs are fresh independent Rademachers. Distances are at most $2r$. No pair is reused, unused terms vanish, and multiplying by the distance to power $\alpha$ gives norm at most one. Use all paths simultaneously. Interactions are summable per site. Start with blanks and all qubits in the positive $X$ eigenstate. The probes swap blank and cursor and fix the mark without touching qubits.

Frozen labels can be treated as independent fair signs $a_i,b_j$ in the squared norm, since everything is block diagonal in $Z$. They are state variables independent of the quenched disorder. Inactive paths stay blank. On an active path, position $x$ means $x$ initial marks followed by a cursor and blanks. The path signs are gauged away by a diagonal unitary fixing position zero. The only interaction relevant to this pair is

$$
V=\sum_{0\le i,j<m}g\eta_{ij}a_i b_j Q_{ij},\qquad
Q_{ij}(x,y)=\mathbf1_{x>i}\mathbf1_{y>j}.
$$

## Echo and time scale

Let $K=K_A+K_B$ be the sum of the two unit hoppings on the product of path spaces, $o$ the pair of starting positions, $v=e^{-itK_B}o$ and $w=e^{itK_A}o$. In the two orders of applying the evolved left probe and the right probe the resulting vectors are $e^{it(K+V)}v$ and $w=e^{itK}v$, since during the forward segment only the right cursor or neither cursor is present. Thus

$$
F_r(t)=2-2\operatorname{Re}\mathbb E_{a,b}\langle w,e^{it(K+V)}v\rangle .
$$

Duhamel on the free vector and orthonormality of the functions $a_i b_j$ give $F_r(t)\le (gmt)^2$ for every realization. Indeed $\mathbb E_{a,b}\|V e^{isK}v\|^2\le g^2m^2$ at every insertion time. Choose $T_r=c/(gm)$, so $C_\alpha=2^\alpha c/\kappa$.

For the mean over disorder compare $V$ with the scalar $S=g\sum\eta_{ij}a_i b_j$. The scalar echo gives $2-2\cos(gt)^{m^2}$ after both averages. The mean norm error is at most

$$
gm\int_0^t\sqrt{p_A(s)+p_B(t-s)}\,ds,
$$

where $p$ is free probability to be below $m$. Indeed Duhamel leaves exact evolution after insertion and the scalar phase drops out of the norm. The missing variance at $x,y$ is $g^2(m^2-\min(x,m)\min(y,m))$. The mean squared commutator therefore differs from the scalar prediction by at most twice the displayed error, via the overlap.

For clarity, the half-line amplitude from the endpoint is
$\frac2\pi\int_0^\pi e^{-2is\cos u}\sin u\sin((x+1)u)\,du$.
For $x<m$ and $s\ge2m$, splitting the second sine into exponentials, the phase derivative is bounded away from zero by a multiple of $s$ on the middle third and the second derivative has magnitude at least $s$ on each outer third. Integration by parts and the second derivative test give $O(s^{-1/2})$ uniformly, hence $p(s)\le C m/s$. A path ending at $R=\lfloor r/4\rfloor$ differs in vector norm by at most $2(2s)^R/R!$ by matching the first $R$ Taylor coefficients and using the unitary integral remainder. This is negligible through $T_r=o(r)$.

Consequently at $t=T_r$, choosing $\kappa$ small enough that $t>2m$, the mean error in the signal is at most $C c\sqrt{m/T_r}+o(1)$, with $m/T_r\to\kappa^2/(2^\alpha c)$. The scalar prediction tends to $2-2e^{-c^2/2}$. Choose $c$ large and then $\kappa$ small for any fixed accuracy. This controls the mean. To get one predetermined time for almost every sample one needs an additional estimate.

## Concentration despite the interaction-dependent vectors

Extend the edge signs continuously to $[-1,1]$. For a real direction $h=(h_{ij})$, the perturbing operator has norm at most $g$ times

$$
M(h)=\max_{k,l\le m}\left|\sum_{i<k,j<l}h_{ij} a_i b_j\right| .
$$

Crucially, $\mathbb E_{a,b} M(h)^2\le16\sum h_{ij}^2$. Conditional on all $b$, the vector of sums indexed by $l$ is a martingale in $k$. Apply the $L^2$ maximal inequality to its sup norm, a nonnegative submartingale. At $k=m$, condition instead on all $a$ and apply the scalar maximal inequality in $l$. At the final corner use orthogonality. Each maximal step costs a factor four in second moment.

Duhamel differentiation of the **exact** overlap now yields $\|\nabla_\eta F_r(t)\|_2\le 8tg$ by duality, uniformly over the cube. No independence between the evolved vectors and the signs has been used. Differentiating twice in one coordinate $e$ gives $|\partial_e^2 F_r(t)|\le2(tg)^2$ by the two time-ordered insertions. On flipping that sign, Taylor's formula about the original vertex gives an absolute difference at most $2|\partial_e F|+4(tg)^2$. By tensorization of variance for independent fair signs, with factor $1/4$ for each squared flip,

$$
\operatorname{Var}_\eta F_r(t)\le128(tg)^2+8m^2(tg)^4.
$$

At $T_r$ this is $O_c(m^{-2})$. Chebyshev and summability along dyadics give almost sure convergence to the sequence of means. This proves the claims, for example choosing the eventual mean above $3/2$. The construction remains inhomogeneous and uses a special state. It leaves translation-invariant laws and infinite-temperature spreading open.

For context see [Chen on concentration](https://arxiv.org/abs/2103.09186) and [Frobenius light cones](https://arxiv.org/abs/2105.09960). The [finite check](check.py) tests the rectangular maximum, label averaging and the echo on a small pair of paths.
