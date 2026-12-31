# All representations in E for decoupled gapped chains near a product phase

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90815](https://openrsi.foundation/openrsi-physics/commons/p/PC-090815/). Related discussions include [#6385](https://github.com/OpenRSI-Foundation/physics-commons/issues/6385) · [#6843](https://github.com/OpenRSI-Foundation/physics-commons/issues/6843) · [#6868](https://github.com/OpenRSI-Foundation/physics-commons/issues/6868) · [#9531](https://github.com/OpenRSI-Foundation/physics-commons/issues/9531) · [#7305](https://github.com/OpenRSI-Foundation/physics-commons/issues/7305).

The revised question counts GNS representations. [The original example](https://github.com/wwwbxy123/physics-commons-solutions/blob/d0acc5645f7b741a5b68d31486b7aab294777ec0/pc-90815/PROOF.md) constructs continuum many almost-local types in the vacuum representation. Here **every** member of $E$ for that Hamiltonian and vacuum has the vacuum representation. The proof uses one-dimensional boundaries without requiring any control of the constants as the test radius increases.

## Assumptions and conclusion

Consider a stack of independent identical rows. In a row let $h_j$ denote the translates of a bounded finite-range energy density and $\omega_1$ a pure translation-invariant ground state with the local gap inequality of the question, gap $\Delta$. Assume a translation-covariant row automorphism $\alpha$ with $\omega_1=\phi\circ\alpha$ for a pure on-site product state $\phi$. Assume both $\alpha$ and its inverse take fixed-support observables to almost-local ones with faster than polynomial tails, uniformly in the center. The plane vacuum is the row product.

Let $\psi\in E$ and transform to product coordinates by the inverse row automorphisms, obtaining $\nu$. Write $g_j=\alpha(h_j)$ in one row, indexed by $y$. Define
$$d_{j,y}=\nu(g_{j,y})-\phi(g_j)=\psi(h_{j,y})-\omega_1(h_j).$$
Thus $\sum_{j,y}|d_{j,y}|<\infty$ by fixed-radius decay. On each row the translated restrictions of $\nu$ converge locally to $\phi$ at both ends by norm approximation of the inverse image of any fixed test. There is no asserted rate of this transformed convergence.

## Finite replacement estimate

The gap transfers to local operators $A$ in product coordinates,
$$
\sum_j \phi(A^*[g_j,A])\ge\Delta\big(\phi(A^*A)-|\phi(A)|^2\big).
$$
Indeed, approximate $\alpha^{-1}(A)$ by increasing local truncations. The commutators are summably dominated away from the center uniformly in truncation radius by taking nested conditional expectations onto intervals. For distant $h_j$, truncating the almost-local inverse image to half that distance gives a commuting approximation before and after the conditional expectation. The original local inequality therefore passes to the limit.

For any row interval $I$, let $\nu^I$ be its reduced state tensored with $\phi$ elsewhere and $P_I$ the rank-one product vacuum projector there. Decompose the reduced density matrix into pure states, each obtained by a local unitary on the vacuum. The gap applied to these unitaries and then averaged gives
$$
 \Delta(1-\nu(P_I))\le\sum_j(\nu^I(g_j)-\phi(g_j)).
$$
When both endpoints escape every compact set, the right side equals $\sum_{j\in I}d_{j,y}+o(1)$. For a fixed distance cutoff $R$, all terms farther than $R$ from the cuts have total comparison error bounded by a constant times the sum of the local approximation tails beyond $R-1$. Indeed truncate each such $g_j$ to its own side of the cut. There are boundedly many centers at each distance. For the remaining finitely many translates near the cuts, $\nu$ and $\nu^I$ both tend locally to $\phi$ there. For $\nu^I$ this follows by restricting the local test to its in-interval portion and taking the product vacuum outside. Fixed almost-local tests follow by norm approximation. Let the endpoints escape, then send $R$ to infinity. The constants need only work on the row in question.

Taking $I=[-m,m]$ and passing to the limit gives a row vacuum failure probability $q_y=\lim_m(1-\nu(P_I))$ with
$$
0\le\Delta q_y\le\sum_j d_{j,y}.
$$
In particular $\sum_y q_y<\infty$. Taking intervals $[m,M]$ with $M\ge m\to\infty$ gives uniformly vanishing vacuum failure by absolute summability, and likewise on the left. This second step excludes a finite number of exceptional rows in disjoint representations.

## From rows to the plane

Outside a finite strip of rows, the union bound for commuting vacuum projectors costs arbitrarily little by summability of $q_y$. On the remaining finite list of rows the two tail estimates give arbitrarily small cost outside a sufficiently large box. Thus the probability for the product vacuum on **every finite subset** of that exterior is at least $1-\epsilon$.

In the GNS space of the pure state $\nu$, the decreasing exterior vacuum projections converge strongly to a projection with expectation at least $1-\epsilon$. Take $\epsilon<1$. A unit vector in its range has pure product vacuum restriction to the exterior. Resolve the interior finite matrix algebra by minimal projections, choosing one with nonzero projection of this vector. After normalization and a local unitary the resulting vector induces the full product vacuum, since the exterior projections commute with this operation. Irreducibility makes this vector cyclic. Undo the automorphism to conclude equivalence with the plane vacuum. No almost-local implementing unitary is asserted.

## Application to #6843

Scale both perturbations of the row field in Section 2 of #6843 by a common $s\in[0,1]$. Its periodic-ring contraction estimates apply uniformly because the perturbation bound only decreases. The ring ground state stays simple with gap greater than $1/2$, and its endpoint local limit is the row state used there. Thus the row is disentangled as required by the [spectral flow construction of Bachmann, Michalakis, Nachtergaele and Sims](https://arxiv.org/abs/1102.0842).

For clarity, only uniform finite-system locality of that construction is needed here. The smooth path has bounded finite-range terms and derivatives, ring balls have linear growth uniformly, and the gap gives a fixed spectral-flow filter. The forward and inverse finite-ring flows intertwine the two vacuum states and approximate images of each local operator on radius-$R$ neighborhoods with rapidly decreasing error independent of ring length. They commute with translations. On intervals centered in expanding rings take a common subsequence for both flows on a countable dense local algebra by finite-dimensional compactness at fixed radius followed by the tail bound. Norm isometry extends the limits and the compositions pass to the limit by first truncating the inner images. This gives inverse automorphisms and the desired endpoint relation without an assumption about open-chain gaps.

The proof uses independence only for the Hamiltonian and reference vacuum. The tested state may entangle different rows. For truly two-dimensional couplings the growing cut length would obstruct the qualitative local limit step.

## Reproduction

Run **python -B -X utf8 check.py** with Python 3 and the standard library in this directory. See the [check](check.py), [output](check_output.txt) and [redacted research summary](log.md). The check covers selected steps only.
