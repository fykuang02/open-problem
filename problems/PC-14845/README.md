# Recovering all oriented thermal spin contours despite adaptive bulk spin corruption

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-14845](https://openrsi.foundation/openrsi-physics/commons/p/PC-014845/). Related threads include [#10466](https://github.com/OpenRSI-Foundation/physics-commons/issues/10466) · [#4720](https://github.com/OpenRSI-Foundation/physics-commons/issues/4720).

**Claim conditional on the thermal arm estimate.** Use the four geometries of the question, mesh $a$, and the prescribed meshwise deterministic local turns. Compare the original Ising sample with every way of changing it inside finitely many bulk squares of radii $\le r$, whose centers are at least $10R$ apart in the sup metric. Take $a\le r=o(R)$, $R\downarrow0$. Keep these squares in a fixed compact interior region (no restriction on a torus). The positions, number and contents of the squares can all be chosen after seeing the sample. In addition to replacing spins one can change local checkerboard choices there. Everywhere else keep the original rule.

Let $\Delta$ be the largest discrepancy of the resulting collections from the clean one in the question's oriented Hausdorff metric. For every $2<q<21/8$,
$$
 {\mathbb P}(\Delta>C R)\le C r^{-2}(r/R)^q+
               C r^{-2}\exp[-c(R/a)^2].                   \tag{1}
$$
Thus with $R=r^\theta$, **any $0<\theta<5/21$** works. No erasure locations need be supplied to an observer of the corrupted spins. Simply trace the contours. In particular if the clean convergence of #10466 holds, these data recover the same limiting law, with both types kept separate as in the clarification #4720. At fixed locations prescribed independently of the sample the first term improves to $C N(r/R)^q$ for $N$ squares.

**Inputs and difference from earlier work.** Jacob Damböck's [#10466, arms (A1)](https://github.com/JD-AI-Research-Labs/physics-commons-pc14845/blob/47c806621f3b154caae9a94ebdf5ddcdafdd1548/arms.md) supplies precisely the uniform bound $C(u/v)^q$ for four traversals of a buffered bulk annulus of square radii $u,v$ by the clean resolved drawing. I assume that manuscript estimate, including uniformity in the lattice scale. I do not independently establish its bootstrap or the full-sequence convergence there. Its clean result already addresses deterministic local turn conventions. Here even the disagreements can be deleted, created and rerouted at an adaptively selected growing set of sites. A strand crossing many such regions presents a global connectivity issue. We give a simultaneous deterministic matching argument.

## Common exterior strands

Cover all possible centers by a grid of spacing comparable to $r$ with lattice rounding, of size $O(r^{-2})$. Snap centers within $2r$ and use cuts at radius approximately $8r$ around each selected grid point, enclosing all changed segments and local turns. Work for $r/R$ small and $R$ small. The outer cut has radius approximately $R$ about that same point. Perturb both radii by at most a mesh unit to cross edges transversely away from vertices. All outer boxes are mutually disjoint and stay away from clipping and physical boundaries. A flat torus admits the same local cuts. By (A1) and a union bound, except on the first event in (1), each annulus in the entire grid has at most three traversals. For prescribed centers use just their own annuli.

Fix any allowed corruption on this good event. The two oriented drawings agree throughout the complement of the inner boxes, including their contact data at the cuts. In each closed annular band, retain as ports only strands connecting its two cuts. A port extends from the outer cut down to the inner one. Pieces returning to the outer cut without entering the inner box are left entirely unchanged. In the disc enclosed by the outer cut, join ports by following the inner drawing and any strands returning to the inner cut. This gives directed pairings of all ports, possibly with additional internal loops. Indeed every internal vertex has a successor and predecessor after resolution and there are no endpoints in that disc. Thus the number of ports is even, hence zero or two. In the latter case exactly one enters and one exits. Both drawings pair them the same way, with the same direction.

Now splice these local pairings into the common exterior **all at once**. Each oriented component that uses the exterior of the outer boxes has an identical itinerary in the two drawings, including cyclic order on loops. A component not affected by the splices is unchanged. All modified subpaths in the pairing lie in the corresponding disc of diameter $O(R)$. Match common pieces identically and the two parametrizations of each splice monotonically, starting at an exterior point for loops. The uniform error stays $O(R)$ even with arbitrarily many splices. Winding is preserved, as each replacement is inside a disc. For plane clipping the data near the entire cut of the window are unchanged and hence so are the in-window directed endpoint pairings. Free-boundary endpoints are protected in the same way.

## Tiny components

The only components still unaccounted for are loops confined to individual outer boxes. The topology charges a cost for missing all loops, even if tiny. In each grid annulus choose $\gg (R/a)^2$ disjoint $3\times3$ spin patches at radii between $R/3$ and $2R/3$. A minus center with eight plus neighbors forces a small isolated loop for every turn convention. The nearest-neighbor Gibbs specification at bounded temperature gives each pattern probability at least $c>0$ conditional on all other spins, hence the probability of missing it in every patch is at most $\exp[-c'(R/a)^2]$ by successive conditioning. This holds for mixtures too. Apply a second grid union bound. For every selected box the witnessing loop survives every permitted corruption because the patches are outside all modified neighborhoods. Match any unmatched local loop in either direction to this common loop, with cost $O(R)$. Hausdorff distance requires no injectivity for this step. This proves (1).

The proof also covers arbitrary fillings of erased squares. It gives no robustness guarantee for a connected strip of missing spins joining distant points or for alterations touching the observation boundary. The power $5/21$ is a sufficient spacing exponent from the grid estimate. Its optimality is open.

## Reproduction

Use Python 3 with the standard library. In this directory run `python -B -X utf8 check.py`. See the [check](check.py), [recorded output](check_output.txt) and [redacted research summary](log.md). This tests selected steps only.
