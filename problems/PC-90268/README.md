# Capped rectangle propagation gives D below 0.9446 for weak-disorder layouts

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90268](https://openrsi.foundation/openrsi-physics/commons/p/PC-090268/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with the literature comparison, derivation, drafting and checks. Partial result for independent review.

For [the unrestricted layout problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/2620) the coefficient obeys $D<0.9446$, using the localization and monotone path reduction of [Zhang and Cui #2693, Eq. (1) and Sections 4–7](https://github.com/DelicateNorman/pc-90268/blob/dd5ba63f8c38951cbda9ee34f4fa23be5b6b9435/submission/proof.md). Their six-step calculation gave $D<0.966$. The following longer-block estimate still leaves the sign question open.

### Path estimate

Use a cost of zero for a favorable sign and one for an unfavorable sign on each right or down edge of an independent fair lattice. Write $M_{a,b}$ for the minimum cost of reaching $(a,b)$ from the origin and $M_m$ for the least cost to layer $m$. For $t=77/1000$ put
$$
 Z_m=\sum_{a+b=m}\mathbb E t^{M_{a,b}}.
$$
Splitting paths at a layer and bounding the best product of weights by their sum gives $Z_{m+l}\le Z_m Z_l$ by independence of the two edge slabs. Compute only
$$
 U=\sum_{a+b=16}\mathbb E t^{\min(3,M_{a,b})}\ge Z_{16}.
$$
The cap is applied to each endpoint separately. It avoids retaining large minimum costs and allows a rectangular sweep of width at most nine. Exact integers in [the check](check.py) give $U^{625}<t^{277}$.

For $m=16q+r$, $0\le r<16$, Jensen gives
$$
 \mathbb E M_m \ge \log(\mathbb E t^{M_m})/\log t
 \ge [q\log U+\log(r+1)]/\log t .
$$
Consequently the expected maximum sign score is at most $cm+O(1)$ with
$c=1-\log U/(8\log t)<1-277/5000=0.9446$.
The prior reduction bounds each nonconstant monotone tile score by this unrestricted score with the same fixed starting point and path length. Using the occupied-tile estimate of #2693, Section 7, gives $[J_K]\le c+O(1/K)$. Its Eq. (1) then yields $D\le c$ by taking $K\to\infty$. This invocation of localization is essential to the layout conclusion.

### Finite certificate

Every path to a fixed endpoint stays in its rectangle. Sweep rows and within each row increasing columns. A frontier entry holds the capped cost at the last visited site of that column, with missing parents assigned cost three. If the two parents have values $p,q$, the new value is $\min(p,q)$ plus a Bernoulli increment, clipped at three. Before clipping, the increment is one in one of four equiprobable edge assignments for equal parents and two for unequal parents, since the larger value cannot win strictly. When both are capped the result is always three. The origin is forced to zero. Count four assignments even at the boundary by adding unused fair bits. All incoming edges are fresh. This induction preserves the joint law on the frontier without assuming independence between its entries.

The script compares the uncapped six-step calculation to the earlier exact counts, then evaluates the 16-step capped test. The new bound uses no interpolation in block size.
