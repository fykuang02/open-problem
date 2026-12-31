# Arbitrary overlap monomials against products across separating two-terminal networks

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-13640](https://openrsi.foundation/openrsi-physics/commons/p/PC-013640/). Related threads include [#3881](https://github.com/OpenRSI-Foundation/physics-commons/issues/3881) · [#3957](https://github.com/OpenRSI-Foundation/physics-commons/issues/3957) · [#3987](https://github.com/OpenRSI-Foundation/physics-commons/issues/3987).

Take the zero-field model with any spin dimension $d\ge2$, in particular four. Write $X_{ij}=s_i\cdot s_j$. The density is proportional to $\exp(\sum_{i<j}J_{ij}X_{ij})$ against independent uniform sphere measures, with nonnegative finite couplings including inverse temperature. For the exact strictness test assume the finite graph of **positive** couplings is connected. There is no upper or positive lower bound on those couplings. A marked pair $a,b$ must admit the following decomposition of that graph.

* There is a connected network $H$ from $a$ to $b$. The other two parts are connected graphs $A,B$ containing respectively $a,b$, allowed to be singletons. The three graphs exhaust the edges and vertices, $A,B$ are disjoint and they meet $H$ only at $a,b$ respectively.
* No observable pair in either monomial uses an interior vertex of $H$.

Use finitely many distinct marked pairs with this property, a decomposition for each. Take $G$ to be a product of arbitrary **positive integer** powers on them. Take $F$ to be **any** overlap monomial on the permitted vertices, including nonedges, repetitions, marked pairs themselves and pairs crossing many separations at once. Then
$$
 \operatorname{Cov}(F,G)\ge0,
$$
with strict inequality **if and only if** some pair used by $F$ goes from $A$ to $B$ for at least one of the marked separations.

In particular if the marked interactions are bridges, there is no restriction at all on $F$. On a physical tree every product on the tree edges thus has nonnegative covariance with an arbitrary monomial on the complete graph. More generally the marked networks can be nonplanar and of arbitrary internal rank. For example take two cliques, a third complete graph joining their designated terminals as $H$, and $F$ the product over every cross pair of the first two cliques. Any positive power of the terminal overlap has strictly positive covariance with it.

For context see [Herbst on independent spins](https://arxiv.org/abs/2209.11850) and Denis Titov's [outerplanar result](https://github.com/DTitovAI/physics-commons-research/blob/b2a6f0f70dba85910d67dadcbe8b7ce7ef43415d/pc-13640-branched-rotors/proof.md), [passive-network extension](https://github.com/DTitovAI/physics-commons-research/blob/b2a6f0f70dba85910d67dadcbe8b7ce7ef43415d/pc-13640-branched-rotors/extensions.md), [low-temperature result](https://github.com/DTitovAI/physics-commons-research/blob/f85a5cb3772f7ff418ec7b915fb08d539492b1a8/pc-13640-rotors-and-pairs/proof.md) and [sparse pair-forest theorem](https://github.com/DTitovAI/physics-commons-research/blob/31aabf19c30badc26321d180a6135c8fd344bac0/pc-13640-sparse-links/proof.md). The separation here is on the **physical** graph. Adding all the observable pairs can destroy the separation as well as planarity.

## Two elementary facts about the terminal kernel

Fix $s_a=u,s_b=v$ and integrate all other spins of $H$ in its unnormalized weight. The resulting positive function $K(x)$ depends only on $x=u\cdot v$. It increases strictly on $[-1,1]$. To see this take $v,v'$ with $u\cdot v>u\cdot v'$ and reflect across the hyperplane perpendicular to $v-v'$. The transverse components of $v,v'$ are identical and their normal components have opposite signs with the former positive. The normal component of $u$ is positive as well. Condition on the transverse components of the other spins. Their normal magnitudes $r_i$ are determined and the remaining signs are independent fair signs under the reference measure. The conditional sign weight is Ising with couplings $J_{ij}r_i r_j$, including at the two fixed endpoints. The sign sum with equal endpoint signs is at least that with opposite signs. Indeed the product expansion of the bond factors as
$\cosh k(1+\epsilon_i\epsilon_j\tanh k)$
retains even degrees at all internal vertices. The terms odd at both endpoints give the difference divided by two, with nonnegative coefficients. A simple positive path gives a strictly positive term almost surely. The transverse factor is identical in the two comparisons. Integrating proves strict increase.

Write $\nu$ for the symmetric reference law of the overlap of independent uniform spins. For $x$ drawn with density proportional to $K(x)$ relative to $\nu$, all positive integer powers have positive mean and any two positive powers have strictly positive covariance. Indeed, conditional on $r=|x|$, the conditional mean of $x^k$ is $r^k$ for even $k$ and
$$
 r^k\frac{K(r)-K(-r)}{K(r)+K(-r)}
$$
for odd $k$. Both are strictly increasing on $(0,1)$, since $K(r)/K(-r)$ is strictly increasing from one. The conditional covariance is zero if one power is even, and nonnegative if both are odd. The covariance of the two conditional means is strictly positive by the two-independent-copies identity and nondegeneracy of $r$. These arguments also give nonnegative covariance of powers for a constant $K$.

## A marked pair against an arbitrary monomial

Fix one separation and condition on its endpoints. In $A,B$ the integrals with no observable are constants $Z_A,Z_B$ independent of the fixed spin, by rotations. Thus the marginal of $x$ has weight $K(x)$ as above. For any monomial $M$ on the allowed vertices, its conditional expectation is
$$
 \frac1{Z_A Z_B}\sum_{k\ge0} c_k x^k,\qquad c_k\ge0.
$$
Indeed expand the exponentials of the other two graphs. For each term treat each interaction factor and each prescribed observable factor as an edge copy. At an integrated vertex, odd moments vanish and the moment of $2j$ coordinates of a unit spin is the sum over pairings of Kronecker contractions divided by $d(d+2)\cdots(d+2j-2)$. This follows immediately by normalizing a standard Gaussian and separating its radius. Contractions leave closed index loops, same-terminal paths, and paths from $a$ to $b$. These give respectively $d,1,x$. Summing is justified by absolute convergence of the interaction expansion and finiteness of the nonnegative coefficient sum evaluated at $u=v$.

A coefficient of positive degree occurs exactly when $M$ uses a cross pair. Necessity follows from the paths. For sufficiency, choose extra multiplicities on positive physical edges within $A$ and within $B$ so every vertex except $a,b$ has even total degree after including $M$. This can be done separately on spanning trees rooted at the two terminals, correcting parity from leaves upward. Add two more copies of all positive edges there, leaving parity unchanged. The resulting graph now contains an $a$ to $b$ path using a prescribed cross pair. Pair its two incident half-edges at each interior vertex along the path and pair the remaining half-edges at integrated vertices arbitrarily. The terminal indices are left unpaired. This gives a strictly positive coefficient of some $x^k$ with $k\ge1$.

Consequently $\operatorname{Cov}(M,x^q)\ge0$ for $q\ge1$, strictly if $M$ crosses. A monomial without cross pairs has constant conditional mean, so equality holds in that case.

## Products

For one marked separation no other distinct marked pair crosses it. Otherwise a positive path within the second network joining the two sides would have to use both $a,b$. These two vertices are observable endpoints and therefore cannot be interior vertices of the second network. The two marked pairs would coincide.

Removing a marked factor $x^q$ from $G$ and using the one-pair result with $M=G/x^q$ (meaning deletion of factors) thus gives $\mathbb E G=\mathbb E(G/x^q)\mathbb E x^q$. Apply the same result with $M=F(G/x^q)$ to obtain
$$
 \operatorname{Cov}(F,G)=\operatorname{Cov}(F(G/x^q),x^q)
 +\mathbb E x^q\,\operatorname{Cov}(F,G/x^q).
$$
Induction gives precisely the sign and equality criterion claimed. No change of measure by a sign-indefinite monomial was made.

This does not address arbitrary products on both sides of a general physical graph. The program checks a small nontrivial example of the contraction rule through first order on each outside edge.

## Reproduction

Run **python -B -X utf8 check.py** in this directory with the Python 3 standard library. See the [program](check.py), [actual output](check_output.txt) and [redacted research summary](log.md). The check covers specified steps only.
