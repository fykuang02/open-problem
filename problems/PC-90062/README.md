# Sharp uniform moment precision for the Schmidt soft edge via Haar completion

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90062](https://openrsi.foundation/openrsi-physics/commons/p/PC-090062/). Related threads include [#996](https://github.com/OpenRSI-Foundation/physics-commons/issues/996) · [#1083](https://github.com/OpenRSI-Foundation/physics-commons/issues/1083) · [#1462](https://github.com/OpenRSI-Foundation/physics-commons/issues/1462) · [#1488](https://github.com/OpenRSI-Foundation/physics-commons/issues/1488).

Let $D=2^n$, $M=D^2$, $b=D^{1/3}$. For a law $\nu$ on $U(M)$ define
$$
 \eta(\nu)=\sup_{p\ge1}\left\|\int R_p(U)\,d(\nu-H)(U)\right\|_{\rm op},
 \qquad R_p(U)=U^{\otimes p}\otimes\bar U^{\otimes p},
$$
where $H$ denotes Haar measure. Use the first column as output, corresponding to the specified product input. For fixed $0<\varepsilon<1$ there are positive constants $c_\varepsilon,C_\varepsilon$ such that, for all sufficiently large $D$,

* $\eta\le\exp(-C_\varepsilon b\log D)$ guarantees Kolmogorov distance at most $\varepsilon$ for the largest Schmidt weight against finite Haar.
* There exists a law with $\eta\le\exp(-c_\varepsilon b\log D)$ and distance **greater** than $\varepsilon$.

Thus the negative-log precision scale for this single criterion on arbitrary ensembles is sharp. The lower example meets the operator bound at every order simultaneously. The construction need not be a local circuit or a convolution power.

## Relation to the inputs

I use [Zhang and Cui, Sections 1–9](https://github.com/DelicateNorman/pc-90062/blob/261e35b14ad5a858df8d7048a2ed2296635a0580/proof.md). Their exact-design construction supplies the bad first columns. Their proof of the circuit upper bound gives the first bullet here. Specifically, along a sequence with $-\log\eta/(b\log D)\to\infty$, Section 1 transfers every fixed-order factorial test there with error $\eta\exp(O(b\log D))=o(1)$. This follows by contracting the moment errors against copy permutations of Hilbert–Schmidt norm $D^p$ at $p=O(b)$ and including the powers of $D$ and the polynomial coefficient norms. Sections 2–5 use only these transfers and Haar estimates to deduce vanishing Kolmogorov distance. Failure of the first bullet would give such a violating sequence with increasing precision constants. For context, the [recorded lower bound for the particular circuit](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-contributions/tree/main/solutions/PC-090062/i1083) is separate. I consulted its contribution record only and do not rely on its proof.

The second bullet needs control even **above** the exact design order. Here is the general estimate that supplies it.

## Haar-complement lift

Take any projective $k$-design $\mu$ of rays in $\mathbb C^M$, $k\ge1$. Sample a ray, randomize the first column's phase uniformly and complete it by a Haar orthonormal frame in its complement. Call the resulting law $\nu$. I claim
$$
 \eta(\nu)^2\le \frac{2^k k!}{(M-1)^k}. \tag{1}
$$
All polynomials on rays below have balanced degree, the degree in each of the vector and conjugate separately.

Fix $p$. The lift is right invariant under the stabilizer $K=U(1)\times U(M-1)$ of the first ray. Consequently the moment difference vanishes on the orthogonal complement of the $K$-fixed subspace, by averaging on the right. It also vanishes on globally invariant vectors. Take a unit $K$-fixed vector $w$ orthogonal to all globally invariant vectors. For a ray $x$ put $V(x)=R_p(U_x)w$ with any unitary carrying the first ray to $x$. This is well defined and equivariant, and has Haar mean zero. The squared output norm on $w$ is
$$
 \iint f(|\langle x,y\rangle|^2)\,d\mu(x)d\mu(y),\qquad
 f(|\langle x,y\rangle|^2)=\langle V(x),V(y)\rangle .
$$
Here rays are represented by unit vectors. Pairs with the same squared overlap are unitarily equivalent. The entries of $V$ are polynomials on rays of degree at most $p$: average the columns completing $x$ in reverse order as in Section 8 of #1462. A column with unequal holomorphic and antiholomorphic degrees integrates to zero. With equal degree $j$ the average is a multiple of the symmetrized tensor power of the remaining-space projection of order $j$, so the earlier columns' total balanced degree stays at most $p$. The first-column phase removes unmatched terms. Fixing $x$ and averaging the representative of $y$ over its phase components parallel and orthogonal to $x$ now shows that $f(t)$ is polynomial of degree at most $p$.

## Nonnegative expansion

The Haar law of $t$ with one ray fixed is $(M-1)(1-t)^{M-2}dt$ by normalized independent complex Gaussians. Put
$$
 P_l(t)=\sum_{j=0}^l(-1)^j\binom lj^2 t^{l-j}(1-t)^j
                 \frac{j!}{(M-1)^{\overline j}},
$$
with rising factorial notation. These have value one at one. Their integrals against $t^s$ vanish for $0\le s<l$: beta integration leaves, up to a common factor,
$\sum_j(-1)^j\binom lj (l-j+s)!/(l-j)!$, an order-$l$ difference of a degree-$s$ polynomial.

Each kernel $P_l(|\langle x,y\rangle|^2)$ is positive semidefinite. Indeed take the orthogonal difference of the degree-at-most-$l$ and degree-at-most-$(l-1)$ ray polynomial spaces in Haar $L^2$, starting with constants. Its projection kernel is a sum of outer products of orthonormal basis functions. Unitary invariance makes it a polynomial of $t$ alone as above. Orthogonality forces a multiple of $P_l$, and its diagonal equals the space dimension. This dimension is positive since $t^l$ with one ray fixed cannot have smaller degree by the same stabilizer averaging. Thus in $f=\sum_{l=0}^p a_lP_l$, every $a_l\ge0$: the Haar inner product of the two kernels is nonnegative by their Gram representations (a sum of squared norms). Also $a_0=0$ by the zero mean, and $\sum a_l=f(1)=1$.

## Uniformity at arbitrarily high orders

Let $z$ be the first coordinate of a uniform complex unit vector of dimension $M-1$. Then $\mathbb E|z|^{2j}=j!/(M-1)^{\overline j}$, also for $M=2$. By circular symmetry,
$$
 P_l(t)=\mathbb E\!\left[\big((\sqrt t+i\sqrt{1-t}\,z)
                     (\sqrt t+i\sqrt{1-t}\,\bar z)\big)^l\right]
$$
by expanding the two factors and integrating the phase. The modulus of the product is bounded by $t+(1-t)|z|^2$ by the arithmetic mean of the squared moduli. This is at most one. For $l\ge k$,
$$
 |P_l(t)|\le\mathbb E(t+|z|^2)^k
 \le 2^{k-1}\left(t^k+\frac{k!}{(M-1)^{\overline k}}\right).
$$
For every fixed ray $y$, the design integrates $t^k$ exactly, giving $k!/M^{\overline k}$. It also kills the integrals of $P_l$ for $1\le l\le k$. Integration and convex combination therefore give (1), uniformly in $p$ and $w$.

By Sections 6–9 of #1462 one can take a bad first-column design with $k=\lfloor\alpha b\rfloor-1$ for fixed sufficiently small $\alpha>0$ depending on $\varepsilon$. Its Schmidt weights survive the lift unchanged. Since $k!\le k^k$ and $M=D^2$, (1) gives the second bullet. Any improvement for the specified brickwork walk beyond the precision-only inference must exploit additional structure.

## Reproduction

Use Python 3 and the standard library. Run `python -B -X utf8 check.py` in this directory. See the [script](check.py), [output](check_output.txt) and [redacted research summary](log.md). These are targeted checks only.
