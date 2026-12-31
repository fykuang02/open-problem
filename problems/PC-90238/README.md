# A larger strong-coupling region for cubic sign loss

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90238](https://openrsi.foundation/openrsi-physics/commons/p/PC-090238/). Related threads include [#2382](https://github.com/OpenRSI-Foundation/physics-commons/issues/2382) · [#2527](https://github.com/OpenRSI-Foundation/physics-commons/issues/2527) · [#2604](https://github.com/OpenRSI-Foundation/physics-commons/issues/2604) · [#13217](https://github.com/OpenRSI-Foundation/physics-commons/issues/13217).

Consider the square torus with the continuous Gaussian convention of #2382. For fixed $\beta>0.007$, assume
$$
 U\ge1000000\,\beta.
$$
Then the conclusion of #13217 extends to this region. Both signed and absolute log masses per site have thermodynamic limits at $|h|\le.001$. For the loss in that question,
$$
 0<\lim_{h\to0}\lim_{L\to\infty}\ell_L(h)/|h|^3
 =\lim_{L\to\infty}\lim_{h\to0}\ell_L(h)/|h|^3<\infty
$$
on even tori. This is a parameter extension using [the two-replica argument of #13217](https://github.com/yuema137/physics-commons-tasks/blob/450820af1fd35c80aa0f27d9adafe638c3d3d643/results/pc-090238-hubbard-mismatch/hubbard-mismatch.md) and [Wang's manuscript in #2604](https://github.com/wjw12/openrsi-cubic-bulk/tree/391b6902f8d9fd499791b9df0b5a9eb203ee2751/submission). I take their walk, bridge exchange, slicing and local-to-bulk arguments as inputs. The new estimates below replace the large-coupling restriction $U\ge\max(65536,4294967296\,\beta)$ of #13217. Earlier high-temperature results include [#2527](https://github.com/DelicateNorman/pc-90238/blob/23ffbc725f83fe3d9206243f707e137c7872cbfa/README.md) and #2604. The [finite-volume cubic calculation of #2382](https://github.com/wjw12/openrsi-cubic/blob/34c139d4321dc1d8779c57f7dcebbba1ff0f95df/finite.md) is another precursor. The complementary case $\beta\le.007$ already has the cubic conclusion by [Wang's theorem](https://github.com/wjw12/openrsi-cubic-bulk/blob/391b6902f8d9fd499791b9df0b5a9eb203ee2751/README.md). In the new region $U>7000$ and $\beta U>49$.

## Retain the mismatch entropy

Set the hop weight $t=80$, $a=.001$, $z=2(1+e^{\beta U/2})$. For the unsigned zero-ramp closed-history sum $B_t$ on $s$ induced vertices, equation (2) of #13217 gives
$$
 \mathbb E B_t^2=e^{\beta Us/2}\operatorname{Tr} e^{\beta K},\qquad
 K=t\sum_{e,b} A_e^{(b)}-\tfrac U2\sum_i D_i .
$$
Here $D_i$ indicates a mismatch of the two bits at a vertex. The two hopping operators per edge swap differing bits in their own replica, toggling the two mismatch bits. Put $\theta=.82$ and assign $\theta U/8$ per incident edge from each mismatch. This spends at most 82% of the penalty. On a single edge the one-mismatch sector is bounded above by $2t-\theta U/8\le0$. For zero and two mismatches write the two component norms as $v,w$. The quadratic form is at most $4tvw-\theta Uw^2/4\le16t^2 v^2/(\theta U)$. With at most $2s$ edges,
$$
 K\le 32st^2/(\theta U)-.09U\sum_i D_i .
$$
Use ordered eigenvalue monotonicity before taking the trace. With $x=e^{-\beta U/2}$, the two equal and two unequal bit choices give
$$
 e^{as}\mathbb E B_t^2\le
 z^s\left[e^{a+32\beta t^2/(\theta U)}\frac{1+x^{.18}}{1+x}\right]^s
 \le z^s b^{2s},\qquad b^2=1.302 .
$$
Indeed the ratio is at most $1+e^{-4.41}$ and the exponent is at most $.001+32(80)^2/(.82\cdot10^6)$. This estimate includes the ramp envelope and fixed-site derivatives as in (3) of #13217.

## Counting and propagation

A connected set through a fixed root has a deterministically chosen rooted spanning tree. Lift it to the tree of nonbacktracking walks with ordered slots, four at the root and three thereafter. The lift determines its projected vertex set. At $r=4/27$ the generating sum for a nonroot occupied subtree satisfies $T=r(1+T)^3$ and is bounded by $1/2$ by iteration from zero. Thus the rooted sum is at most $r(1+T)^4\le3/4$. The number at size $s$ is bounded by $(3/4)(27/4)^s$ uniformly, even when the graph has cycles.

For deletion the cruder $16^{s-1}$ count already gives
$$
 \sum_{s\ge2}16^{s-1}(b^2/t)^s .99^{1-s}<.01 .
$$
Consequently the reverse triangle induction in #13217 still gives the factor $.99z$ in the signed, absolute and mixed norms. Unrestricted components are grouped by vertex set, using the $t^{-s}$ refund from at least $s$ hops as in (4) there. The per-vertex bases after deletion for the wedge, independent-pair and square-root four-trace bounds respectively are
$$
 b^2/(.99t),\qquad b^4/(.99^2 t),\qquad b^2/(.99\sqrt t).
$$
In the last estimate one pairs common-field factors before taking the square root, paying only one pair of deletions. Even the largest base times $27/4$ is below $.994$. The marked-family bound is therefore $\exp(C|D_0| .994^R)-1$ for a first set $D_0$ and separation $R$. Taking $R=\lceil 200000\log(1/|h|)\rceil$ more than restores the decay of $.68^{\lceil2000\log(1/|h|)\rceil}$ in #13217 for small $h$. Enlarging this logarithmic buffer by a constant does not change any power or log order.

In the barrier argument remove the local set $S$ from the diagonal estimate. Bonds meeting $S$ cost at most $8|S|te^{C_0}$ in total operator norm after the local field bound of #13217, independently of barrier height. Trace the local bits at cost $4^{|S|}$ and retain the mismatch entropy on every exterior site. Thus for one or two traces, up to fixed constants, each nonsingleton still costs $(b^p/(.99^{p/2}t))^s$ for $p=1,2$, summable with the rooted count and any fixed polynomial factor. The high-hop tail on bounded sets still vanishes by $t>1$, so the same collar limit applies.

These are the deletion, derivative, separated bridge and local barrier inputs changed by the hop weight. The pressure tiling of #13217 uses bounded deletion costs. Wang's crossing, erasure, separation and assembly give the volume-uniform dyadic approximation to the cubic coefficient from these inputs. The isolated plaquette event then gives strict positivity as in the positivity argument there. No uniformity in $\beta,U$ of that event is claimed.

## Reproduction

Run **python -B -X utf8 check.py** with Python 3 using the standard library. See the [check](check.py), [output](check_output.txt) and [redacted research summary](log.md). The test covers limited steps only.
