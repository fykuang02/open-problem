# Anisotropic thermal entanglement on the hyperhoneycomb via cyclic walk averaging

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-10560](https://openrsi.foundation/openrsi-physics/commons/p/PC-010560/) · Research extension · Not independently refereed

## Scope and claim

Use the periodic spin model of the card with positive couplings in units $J_z=1$. Put $s=\max(J_x,J_y)$, $t=\min(J_x,J_y)$ and assume $0<t\le s\le1/25$. Set
$$
 A=\frac7{256}s^4t^2,\quad B=\frac7{256}s^2t^4,\qquad
 x=e^{-\beta A},\quad y=e^{-\beta B}.
$$
For every fixed inverse temperature such that
$$
 x+y+3xy<1, \tag{1}
$$
the trace distance (half the trace norm) of the full spin Gibbs state from mixtures of geometrically local polylogarithmic-depth states tends to one with superpolynomial accuracy. The statement allows local product ancillas and a final partial trace. All limits here take $L\to\infty$ first for fixed couplings and temperature.

This extends [#5422](https://github.com/OpenRSI-Foundation/physics-commons/issues/5422), which already proves the existence asked for on $J_x=J_y\le1/100$. At equality of the two weak couplings (1) gives the same temperature formula through $1/25$. With $t/s\to0$ a sufficient inverse temperature is $\log(8A/B)/A$, much smaller than order $1/B$. Indeed, putting $a=B/A\le1$ gives $x=a/8$ and $1-y\ge a\log 8/(1+a\log 8)>a/2\ge x(1+3y)$. This does not locate the transition. See [the hyperhoneycomb physics](https://arxiv.org/abs/1309.3068) and [the thermal obstruction](https://arxiv.org/abs/2503.02928).

I rely on the geometric filling and homology lemmas, the Majorana sector representation, the cleaning channel and the spin exchange obstruction in the [pinned proof of #5422](https://github.com/wwwbxy123/physics-commons-solutions/blob/0416d36f40b36c1c7ed24ad63f086712ee0c5221/pc-10560/proof.md), called P. These inputs have not been rederived independently. Here the new steps are a uniform anisotropic walk estimate, cancellation in the sum over roots, and a weighted contour count.

## 1. Four types of flux

In P §2 each vertex of the contracted diamond lattice has four edge types. Two have modulus $s$ and two modulus $t$. Write $j_i$ for their moduli. An elementary hexagon uses each of three different types twice. For plaquette $p$ write $d_p$ for the product of those three squared moduli. Each dual vertex is incident to two edges of cost $d_p=s^4t^2$ and two of cost $s^2t^4$ by P §2.4.

The parity and flux decomposition of P §3 is algebraic and independent of the values of the couplings. In its hopping matrix replace $\varepsilon\bar T$ by $D$ with the corresponding weights on each edge. Row and column absolute sums are at most $2s$, so singular values of $I+D$ are between $1-2s$ and $1+2s$. In particular the parity comparison of P Lemma 3.2 costs at most $2e^{2\beta(1+2s)}$ for a ratio, by the same single-mode parity toggle. We have $\|D+D^T+DD^T\|\le4s+4s^2<3/4$, and $x+y+3xy\ge2x+3x^2$, so $\beta A>\log 3$ and in particular $\beta>40$.

Consider sectors $u,u'$ with a nonempty set $\Gamma$ of negative plaquettes removed and no other flux changes. I claim that for sufficiently large $L$,
$$
 F_f(u)-F_f(u')\ \ge\ \frac7{256}\sum_{p\in\Gamma}d_p . \tag{2}
$$
Here $F_f$ is the unprojected free energy in P §4. Expand as in P Lemma 4.2. Absolute convergence follows by replacing every edge modulus by $s$ in its proof, since $(4/3)(4s+4s^2)<1$. The only change in a rooted walk is that $\varepsilon^{2k}$ becomes the product of its actual moduli, independent of how consecutive steps are grouped. The sign of a walk is the product of the gauge signs along it.

## 2. Averaging before the triangle inequality

For a closed walk of length $2k$ lifting to a closed walk on the infinite diamond, the two orientations between sublattices traverse each type equally often, say $a_i$ times each, with $\sum a_i=k$. This follows from zero displacement in the three primitive directions and equal sublattice counts. Thus there are $k$ letters $T$ and $k$ letters $t$ in the step notation of P, independent of the coupling named $t$ above. Let $h$ count cyclic $T,t$ successions, so $1\le h\le k$. On rerooting, the linear count $q$ is $h-1$ on a fraction $h/(2k)$ of cuts, otherwise $h$. Rotation permutes rooted walks even if some are periodic. The sign, its difference between sectors, and the modulus are invariant. Consequently the zero-temperature part of the coefficient can be replaced by
$$
 (1-h/(2k))\binom{h+1/2}{2k}
 +(h/(2k))\binom{h-1/2}{2k}
 =\frac{1}{2h+1}\binom{h+1/2}{2k}.
$$
Its absolute value is at most $c_k=|\binom{1/2}{2k}|/(4k-3)$. Indeed successive absolute ratios for $h\to h+1$ are $(h+1/2)/(2k-h-3/2)\le1$ through $h=k-1$. At $k=3$ the only flux-sensitive walks are the hexagons with $h=1$. The twelve roots and orientations and the sign change give $24\binom{3/2}{6}/3=7/128$ times $d_p$ per removed plaquette. Shorter liftable walks have zero difference.

## 3. A weighted bound without an aspect-ratio loss

Choose a type of modulus $s$ as reference 0 in the filling lemma of P §2.3. This is a geometric relabeling only. Subtract its displacement from the four displacements by shifting the second sublattice, and take the three remaining differences as a basis. This is a unimodular change on the torus since the original four displacements form a unit simplex. Keep the original physical $T,t$ labels. The filling uses only triangles of types $\{0,i,j\}$ in the sense of type triples of hexagons, and at most $2a_i a_j$ plaquettes of each such type. Any walk with a sign difference uses at least three types, since the subgraph on just two types in the infinite diamond consists of lines. Whenever a plaquette $p$ occurs in this filling,
$$
 \prod_\ell j_\ell^{2a_\ell}\le d_p\,s^{2k-6}.
$$
Indeed one pair each of $i,j$ is present, with all other pairs of modulus at most $s^2$. The reference type need not itself occur. This last point prevents a factor blowing up as $t/s\to0$.

For a given walk shape and fixed changed plaquette, at most as many translations hit it as there are filling plaquettes of its type. This is P (4.2), applied after the cyclic averaging. For $k=4,5,6$ put
$$
 N_k=\sum_{\sum a_i=k,\ |\mathrm{supp}(a)|\ge3}
 2a_1a_2\binom{k}{a_0,a_1,a_2,a_3}^2 .
$$
The square counts the two sublattice step lists. Permutation of the four count variables gives the same total for every pair. Including a factor two for starting sublattice and two for the sign change, the loss divided by $\sum_\Gamma d_p$ is bounded by $\sum_{k=4}^6 4N_k c_k s^{2k-6}$. The three integers are $4032,83200,1551600$, giving a loss below $0.026461$.

For $k\ge7$, use $2\cdot16^k$ shapes, at most $k^2/2$ plaquettes of one type, and $c_k\le1/(100\cdot25)$. The additional loss is bounded by
$$
 \frac{2\cdot49\cdot16^7 s^8}{2500(1-32s^2)}<0.000073.
$$
Here $k^2\le49\cdot2^{k-7}$. For the thermal correction at all $k\ge3$, P Lemma 4.1 gives $2^{-44}4^k$, so the loss is at most $18\cdot64^3/[2^{44}(1-128s^2)]<0.000001$. Nonliftable walks have $k\ge L$ and cost at most $4L^3(64s^2)^L/(1-64s^2)$ in absolute free energy. For fixed positive $s,t$ this is eventually below $0.0001\,s^2t^4$. The total loss is smaller than $7/256$, proving (2).

## 4. The anisotropic contour test

As in P (5.1), a removable dual cycle $\Gamma$ costs at most $2 e^{2\beta(1+2s)}\prod_{p\in\Gamma}\exp[-7\beta d_p/256]$ in probability. For a connected even component use an Euler tour. After one edge the potential next steps, excluding the reverse, have weighted transition matrix
$$
 D_*=\begin{pmatrix}x&2y\\2x&y\end{pmatrix}.
$$
For length $j$ sum over starting vertices and directions to get at most $2L^3(2x,2y)D_*^{j-1}\mathbf1$ for the total component weight. This overcounts, which is harmless. The Perron root is below one exactly under (1), by the determinant of $I-D_*$ and $x,y<1$. Hence the sum for lengths at least $\ell$ is $O_{\beta,s,t}(L^3 e^{-c\ell})$ for some $c>0$.

A homologically nontrivial component has length at least $L$. Since the total homology vanishes, the class of this component is spanned by other nonzero classes, so at most three others are needed to cancel it over $\mathbb F_2^3$. A trivial component can be removed alone. For $\ell\le L$ this bounds the probability of any component of length at least $\ell$ by a constant times the sum of the first four positive powers of the tail bound, with the parity cost paid once per removal. Choose $\ell=\lceil\log^2 L\rceil$. P Propositions 6.1 and 7.3 are statements about the flux algebra and light cones. They apply unchanged, giving a cleaned empty-flux test with acceptance $1-O(L^{-\infty})$ here and $O(L^{-\infty})$ on shallow mixtures. This proves the claim.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. See the [output](check_output.txt) and [research record](log.md). The program verifies the coefficient arithmetic with exact fractions and evaluates several illustrative contour tests. It does not verify the cited operator lemmas. Development, checks and writing used OpenAI Codex. The grades of earlier contributions do not apply to this note.
