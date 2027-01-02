# Late ellipse landings on the first attempt in a connected opening

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91189](https://openrsi.foundation/openrsi-physics/commons/p/PC-091189/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with analysis, source comparison, drafting and checks. Partial result for independent review.

In the setting of Xinglang Zhang and Zhiqing Cui [#10688](https://github.com/OpenRSI-Foundation/physics-commons/issues/10688) let $h>0$ be fixed. In position and unoriented angle take the open set of poses strictly feasible against particles accepted through $h$. Count actual acceptances after $t=zV^{17/7}$ which are the **first proposal after $h$ anywhere in their own connected component of this open set**. No distance cutoff on later neighbors is imposed.

The count converges to a Poisson variable of mean
$$
                   A_{h,0}\lambda^{1/5}z^{-2/5}
                  +B_{h,0}\lambda^{4/3}z^{-1/3}.
$$
Use the integrals of [Yue Ma §4](https://github.com/yuema137/physics-commons-tasks/blob/3c411678bc85b014a373e4d32d430a51e086039d/results/pc-091189-local-landings/PC-91189-r1-v1.md), [#12629](https://github.com/OpenRSI-Foundation/physics-commons/issues/12629), setting $b=0$ there. The planted probability now requires that all planted disks be accepted and **no ordinary accepted center ever be within one of the origin**. The coefficients are positive and finite. They are the increasing limits as $b\downarrow0$ in Ma's fixed-buffer theorem, by local finiteness of the final packing and absence of ordinary centers exactly at distance one. This proof takes the definitions of $g,K_3,K_4,D$ and the integral expressions in §4 of Ma's note at the stated zero-buffer limit as inputs. It also uses Ma's mesh and local coverage estimates and the bounds on duplicate witnesses. The new component restriction and competition between pockets are separate arguments below. [Haoyu Sun's revised work](https://github.com/DavetheSlayer/physics-commons-solutions/blob/5318e51e5638cb82d1055a4dc8d88c19cf4d77b7/pc-91189/proof.md), [#11463](https://github.com/OpenRSI-Foundation/physics-commons/issues/11463), separates proposal estimates from actual acceptances. Here the latter distinction matters even for a component's first proposal.

## Component truncation

Use clearance $g$ and exclusion bodies as in Ma §1. If a counted component has maximum $s\ge\epsilon/16$, it contains a mesh box of pose volume at least $c\epsilon^3$ empty of rain over $(h,t)$. Indeed a box at a maximizer lies inside by uniform Lipschitz continuity and connectedness. Ma's mesh bound makes this negligible, including the empty initial packing case. A positive maximum on the closure belongs to the component.

When $s\to0$ the projected component diameter tends uniformly to zero. Otherwise start at a maximizer and follow a path in the component to a fixed small distance. After translation and extraction its projected compact connected image has a nontrivial connected Hausdorff limit. Local early centers converge along a subsequence by packing. Each limit point has nearest-center distance one by $0<g\le s$. If only one center were at distance one there, a short fixed outward segment from approximating poses at unchanged angle would increase that gap by a fixed amount with all other gaps bounded away from zero. This stays in the component and contradicts $s\to0$. Pairwise unit-circle intersections form a finite set, a contradiction.

Consequently the maximizing contacts are local early witnesses. Apply Ma §§1–2 with the following change. Every void-volume lower bound there can be taken **inside this component**. The small ball times angle interval around the maximizer is connected. For a triple the equal-gap tube follows a continuous curve from the maximizer and has connected disk fibers centered on that curve. The one-sided choice when a single extra blocker is close preserves connectedness. Thus with clearance $s$ the same costs $\exp[-c(t-h)s^3/\epsilon]$ for four contacts and $\exp[-c(t-h)s^{5/2}/\sqrt\epsilon]$ for triples apply, using the first bound and the extra annular factor $O_h(\epsilon s)$ for triples with two close extras. These bounds use only early history and a subsequent Poisson void.

This gives precisely Ma's compact truncations in clearance units $(\sqrt\epsilon/t)^{2/5}$ and $(\epsilon/t)^{1/3}$, respectively. In particular the candidate measure before testing the void on fixed truncations is bounded. The same generic exclusions apply, except that the competing angular branch in Ma §3 needs a new argument.

## Other angular components

Insert the truncated early tuples as in Ma §4. Couple to the planted disk experiment there. On failure a finite rejection of a plant or an ordinary accepted center strictly within one makes the desired late acceptance impossible for large $V$, by finite-horizon coupling and the vanishing projected diameter.

On success, for any sufficiently small fixed radius $\rho>0$, at a finite random horizon the annulus $[\rho,2]$ is strictly covered by accepted exclusion disks. This is exactly Ma's coverage argument. A remaining equality maximum requires three centers on a unit circle, and the only possible such center of a circle is zero. Also no ordinary center was accepted within one. Thus at a large fixed horizon $H$ with error tending to zero as $H\to\infty$, coverage transfers to the ellipse process and ordinary centers through $H$ have positive limiting slack at zero. All small central feasible pockets tending to zero survive through $H$ on this coupling. Choose $\rho<1/4$ small enough for the limiting planted normals to isolate zero locally by strict positive spanning.

After $H$ any new acceptance capable of interfering with a central pocket must itself be inside radius $\rho$, by coverage. All such acceptances preclude a later central acceptance by unit separation. For a four-contact witness where Ma's angular function $D$ is negative somewhere, Ma §3 supplies a feasible ball of radius $c\epsilon$ over a fixed angle interval at distance $O(\epsilon)$ from zero. It survives through $H$ by the slack just proved. A late central acceptance requires **no** proposal there from $H$ to $t$, even if this ball belongs to a different component. The probability is at most $\exp[-c'(t-H)\epsilon^2]$, which vanishes. The estimate is conditional on the history up to $H$ on the transferred coverage and slack event. Generic configurations failing the strict angular test have such a negative value by Ma §3.

## Retained pockets

For retained triples and quadruples Ma §3 gives the full volume in a sufficiently small ball,
$$
             R\sim K_3s^{5/2}/\sqrt\epsilon
             \quad\text{or}\quad R\sim K_4s^3/\epsilon .
$$
Every feasible pose there tends spatially to zero. In fact every such pose is isolated from the outside by a fixed infeasible annulus already at $h$, by the planted positive spanning and local disk obstruction. The first proposal there after $H$ is accepted and is first after $h$ in its component. To see the latter point, there are almost surely no proposals through $H$ other than the planted tuple in a sufficiently small neighborhood of zero in the limit coupling. All central feasible poses shrink into this neighborhood. Conversely any counted landing for this witness must be that first central proposal. Connectedness of the entire central pocket is unnecessary.

It follows that the finite-horizon proxy from Ma §4 with buffer zero and void from $H$ to $t$ in the **whole** pocket has expected mismatch tending to zero on compact truncations, first in $V$, then $H$, by bounded convergence in the candidate measure. This compares actual counts because each counted component has a maximizing witness and each successful proxy yields a counted landing. The bounded-separation duplicate estimates of Ma §5 concern early tuples alone and still apply. The same local proxy dependency graph and kernel integrations there give the claimed law. This proof takes no limit in a shrinking finite-volume spatial buffer.

## Scope and verification

The result uses the geometric and Poisson estimates of #12629. It does not control all accepted proposals after earlier rejected attempts in the same component, or prove a uniform large-h estimate. Run `python check.py` in this directory with Python 3.10 or newer. The finite check is separate from the proof.
