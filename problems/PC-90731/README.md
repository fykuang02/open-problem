# A fourth-level gap test for period-three order at fixed spin one-half

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90731](https://openrsi.foundation/openrsi-physics/commons/p/PC-090731/) · [Research log](log.md) · [Verification](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with derivation, source comparison, writing and checks. Partial result for expert review.

For [#5714](https://github.com/OpenRSI-Foundation/physics-commons/issues/5714) at any fixed field $h$, let $E_1\le E_2\le\cdots$ include multiplicity, $N=L^2$, $6\mid L$, and
$$
 M=N^{-1}\sum_x \omega^{x_2-x_1}S_x^z,\qquad \omega=e^{2\pi i/3}.
$$
Assume a simultaneous ground vector $\psi$ of translations and total $S^z$ has $\|M\psi\|^2\ge b>0$ along the sizes in question. Milestone 3(a) would suffice. Put $g=\min(1,E_4-E_1)$. Then with constants depending only on $h,b$,
$$
 E_3-E_1\le 9/(2 b N),\qquad
 E_3-E_1\le C N e^{-c Lg}\quad(g\ge 1/L,\ L\ \text{sufficiently large}).
$$
When $g\ge1/L$ at large sizes, the first three states have identical charge and momenta $p,p+K,p-K$ where $p$ is that of $\psi$. Thus a uniform fourth-level gap plus the order hypothesis would give milestone 3(b) with exponentially small splitting. Conversely an algebraic lower bound on the splitting forces $E_4-E_1=O((\log L)/L)$ along those sizes. No assumption about the plateau width enters.

This is conditional fixed-spin progress on the relation between the two parts of milestone 3. The [thermodynamic large-spin limit](https://github.com/wwwbxy123/physics-commons-solutions/blob/6fd42aae549cbd50b0c16bbf570508b8a4d5abf0/pc-90731/PROOF.md) in [#6846](https://github.com/OpenRSI-Foundation/physics-commons/issues/6846), the [growing-spin spectrum](https://github.com/JD-AI-Research-Labs/physics-commons-pc90731/blob/2ba44a0351e665166b00b0b10a2a9cd1e586937a/spectrum.md) in [#6855](https://github.com/OpenRSI-Foundation/physics-commons/issues/6855) and the [fixed-spin field bracket](https://github.com/yuema137/physics-commons-tasks/blob/bbfdb2524e1519214f379bdf716feefb41b1e67a/results/pc-090731-pc-90731/wheel.tex) in [#13349](https://github.com/OpenRSI-Foundation/physics-commons/issues/13349) do not give these hypotheses at spin one-half.

## An initial three-dimensional subspace

$M$ and $M^\dagger$ commute, so both applied to $\psi$ have the same norm. They preserve charge and shift momentum by opposite order-three characters. Their excess energy numerators sum to
$\langle[M^\dagger,[H(h),M]]\rangle$. The field and diagonal terms commute. On each of $3N$ bonds the off-diagonal exchange has norm $1/2$ and the double commutator multiplies it by $-3/N^2$, since the endpoint phases differ by modulus $\sqrt3$. Both numerators are nonnegative, hence each is at most $9/(2N)$. The three mutually orthogonal momentum sectors give the first bound by variation.

For $g\ge1/L$ this accounts for all three levels below $E_1+g$ at large $L$. Write $P$ for their projector. The squared norms of $(1-P)M^{\pm}\psi$ are at most $9/(2Ng)$, writing $M^\pm=M,M^\dagger$. In each shifted sector the unique low level therefore has matrix element of modulus at least $\sqrt{b/2}$ with $\psi$ for the appropriate multiplier.

## A local filter

Let $\tau_t$ denote Heisenberg time evolution. For any operator $A$ write $\Phi(A)$ for the Gaussian average of $\tau_t(A)$ with mean zero and variance $L/g$. It multiplies an energy-basis matrix element of difference $\Delta$ by $\exp(-L\Delta^2/(2g))$. Since the first three levels have width $O(1/N)$, they are separated from the rest by at least $g/2$ for large $L$. Applied column by column on $P$ this gives
$$
 \|(1-P)\Phi(A)P\|\le\sqrt3\,\|A\| e^{-Lg/8}
$$
and the adjoint bound. Within $P$ the multiplier is at least $1/2$ for large $L$ by $g\ge1/L$.

For $A$ on one site and $B$ on a bond or site at graph distance at least $L/8$,
$$
 \|[\Phi(A),B]\|\le C\|A\|\|B\|e^{-cLg}.
$$
Here is an elementary propagation estimate. Let $C_X(t)$ be the supremum of $\|[\tau_t(A),B]\|$ over unit-norm $A$ supported on $X$, and write $H(h)=\sum_Y h_Y$ in bond and site terms. Differentiating the commutator and using Jacobi, its homogeneous part is commutation with $i\sum_{Y\cap X\ne\emptyset}\tau_t(h_Y)$, which preserves norm under propagation. The remaining terms give, for $t\ge0$,
$$
 C_X(t)\le C_X(0)+2\sum_{Y\cap X\ne\emptyset}\|h_Y\|\int_0^t C_Y(s)\,ds .
$$
The same argument runs backwards. At each iteration the sum with its factor two is bounded by $J=4(6\cdot3/4+|h|/2)$ since $|X|\le2$. Reaching the support of $B$ needs at least the graph distance $d$ iterations. Thus $C_X(t)\le2\|B\|\sum_{k\ge d}(J|t|)^k/k!\le2\|B\|\exp(eJ|t|-d)$, with $e$ Euler's number. Integrate this bound up to $|t|=L/(16eJ)$ and the trivial bound on the Gaussian tails. This proves the estimate.

## Turning locality into spectral splitting

Compression now yields
$$
 \|[P\Phi(A)P,PBP]\|\le C\|A\|\|B\|e^{-cLg}
$$
by the two leakage estimates. Every translation preserving $x_2-x_1\bmod3$ acts on $P$ by a common scalar, since the three momenta differ by multiples of $K$. Consequently $P\Phi(S_x^z)P$ depends only on the color. For **each** local term $B=h_Y$ we can represent $P\Phi(M)P$ by the phase-weighted average of three sites, one per color, all at least $L/8$ from $Y$. For example choose a row displaced by half the torus from an endpoint and take three successive sites. The representative can vary with the term since its compression is exactly unchanged.

Summing these commutator bounds gives $\|[P\Phi(M)P,PHP]\|\le C N e^{-cLg}$ and likewise for the adjoint. Between $\psi$ and either shifted eigenvector the appropriate matrix element before commutation still has modulus at least $\sqrt{b/2}/2$. Commuting multiplies it by the energy difference, proving the second bound.

The check verifies the character reduction, phase difference and local double commutator using exact arithmetic in the third roots of unity.

## Reproduction

From this folder run `python -B -X utf8 check.py` with Python 3.11 or later.
