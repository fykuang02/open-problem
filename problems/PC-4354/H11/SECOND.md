# H11 · An explicit trial through two simultaneous seam transfers

Using the edge estimate in [JOINT.md](JOINT.md), the following **finite degree-two trial** gives

$$
 E_0(28,28)/64>-0.810117 .
$$

This separate comparison uses a single open array of 36 boxes. Its purpose is to isolate what a quadratic filter achieves. The higher-order argument in [JOINT.md](JOINT.md) gives a stronger conclusion. We make no optimality claim for the truncation or its coefficients.

## Inputs

Use the notation of (J0)–(J5) in the joint proof. Thus $E$ is the minimum of $H-\mu(N-56)$ on one open 8 by 8 box, and $\omega$ is its real, symmetry-averaged minimizing state commuting with both spin counts. A lower bound on $E$ also holds in the balanced 28 + 28 sector. Set

$$
 A=162613/200000,\qquad t=2948/10^6.
$$

Assume that $E/64\le -A+t$. The estimate (J5), **evaluated at this value of $t$**, implies

$$
 u+v < a S-K,\qquad a=59/2,\qquad K=34017/5000 .
$$

The finite checker reevaluates the right side of (J5) at this $t$. In particular, the improved constant $K$ uses the dependence of (J5) on the assumed threshold.

## Counting terms on the 6 by 6 array

Let $\Omega=\omega^{\otimes36}$, let $H_0$ sum the shifted box Hamiltonians and let $W=\sum_e W_e$ be the hopping on the $B=60$ seams of the open array. The array has $V=2304$ sites. For every seam the [one-seam identities](BASELINE.md) give

$$
 f=\Omega(W_e^2)=4S,\qquad
 d=\Omega(W_e(H_0-36 E)W_e)=4(u+v).
$$

A pair of seams is allowed if the two edges of the box grid are disjoint and are not opposite edges of a unit square. There are

$$
 P=\binom{60}{2}-\left(4\binom22+16\binom32+16\binom42\right)-2\cdot25=1572
$$

such unordered pairs. The first subtraction accounts for shared vertices, using the degrees at the four corners, the sixteen other boundary vertices and the sixteen interior vertices. The last subtraction counts opposite-edge pairs. Let

$$
 \mathcal F=1-z W+w\sum_{\{e,e'\}\ {\rm allowed}}W_e W_{e'},
 \qquad z=327/5000,\qquad w=19/5000 .
$$

The product on each allowed pair is Hermitian because the two factors are even and supported on disjoint boxes. The linear and quadratic coefficients are independent choices.

The three levels of the filter toggle the parities of zero, two and four boxes, respectively. Two different allowed pairs cannot have the same four endpoints, since two perfect matchings of those four vertices would form a four-cycle. Every four-cycle of the grid is a unit square. Thus all distinct terms are orthogonal in the norm and in the quadratic form of $H_0$, by invariance under each box parity. The squared norm and unnormalized excess from $H_0$ are therefore

$$
 Z=\Omega(\mathcal F^2)=1+B f z^2+P f^2 w^2,\qquad
 \Omega(\mathcal F(H_0-36E)\mathcal F)=B d z^2+2P d f w^2 .
$$

Here each quadratic term contributes $2df$ before its coefficient, by product factorization over its two pairs of boxes.

For the hopping $W$, a sign change on every other box gives a minus sign to each seam operator. Hence only terms linking levels zero and one, or one and two, survive. For a fixed pair at level two, a level-one edge and a connecting hop must together cover its four vertices once each. The only such decomposition is the original pair, in either order. Each order contributes $f^2$ before coefficients. Including both bra and ket arrangements gives

$$
 \Omega(\mathcal F W\mathcal F)=-2 B f z-4P f^2 z w.
$$

This parity argument works for the mixed state $\Omega$ and uses no independence between two seam operators that touch a common box.

## Scalar comparison

The total energy gain in the normalized filtered state exceeds $Vt$ if

$$
 2 B f z+4P f^2 z w-B d z^2-2P d f w^2-Vt Z>0 .
$$

Replace $f$ by $4S$ and $d$ by its upper bound $4(aS-K)$ to obtain a lower bound $Q(S)=q_2 S^2+q_1S+q_0$, with

$$
\begin{aligned}
 q_2&=64Pzw-32Paw^2-16VtPw^2,\\
 q_1&=8Bz-4Bz^2(a+Vt)+32Pw^2K,\\
 q_0&=4Bz^2K-Vt.
\end{aligned}
$$

Strict rational comparisons give, for every $S\ge0$,

$$
 10^4 Q(S)>11077S^2-9207S+1916>0,
 \qquad 4\cdot11077\cdot1916-9207^2=125279.
$$

The energy per site for the shifted Hamiltonian on this open 48 by 48 square would be strictly below $-A$, contradicting (J0). This closes the degree-two comparison.

Run `python -I -S -B -O verify_second.py` in this directory. The [checker](verify_second.py) recomputes the edge inequality, enumerates the allowed pairs and level transitions, and checks the polynomial with rational arithmetic. It relies on the analytic identities and the [H13 grand-canonical input](AFFINE.md).
