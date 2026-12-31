# Simultaneous exact matching of every large FK loop under free boundary perturbations

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-7362](https://openrsi.foundation/openrsi-physics/commons/p/PC-007362/). Related threads include [#9618](https://github.com/OpenRSI-Foundation/physics-commons/issues/9618) · [#10502](https://github.com/OpenRSI-Foundation/physics-commons/issues/10502) · [#11357](https://github.com/OpenRSI-Foundation/physics-commons/issues/11357).

**Result.** In the common-embedding setting of the question I obtain total variation stability of the **actual discrete macroscopic loops**, uniformly and simultaneously over deformations. In particular, on a single probability space all their individual medial turns can be identical with probability tending to one. This also allows arbitrary thinning, deletion or weakening of individual bonds in the varying boundary layer, with no bound on the number of changes.

This strengthens the metric conclusion under geometric control. The convergence input is the **upper random collar** of [#10502, §§1–3](https://github.com/JD-AI-Research-Labs/physics-commons-pc7362/blob/03089a37f97b3089e9e117ebe5e2a308ef8ea92c/collars.md) with its [contour conventions](https://github.com/JD-AI-Research-Labs/physics-commons-pc7362/blob/03089a37f97b3089e9e117ebe5e2a308ef8ea92c/inputs.md), building on [Hansen and Manolescu](https://arxiv.org/abs/2611.00425) and [Avérous et al.](https://arxiv.org/abs/2610.08507). I take its upper-collar result as given. This argument bypasses the subsequent [deterministic reconstruction and comparison of cluster families](https://github.com/JD-AI-Research-Labs/physics-commons-pc7362/blob/03089a37f97b3089e9e117ebe5e2a308ef8ea92c/transfer.md). The [maintainer comment](https://github.com/OpenRSI-Foundation/physics-commons/issues/10502#issuecomment-8128501042) raises the status of those steps. I do not certify the entire preceding work. I do not claim the same conclusion for arbitrary rooted convergence. See the [counterexample](https://github.com/QingyunQian/OpenProblemHunter/blob/3c6c3e34d0cb12db5d18e1d3c45e91da018baa7a/problems/PC-007362/proof.md) in #9618, the challenge #11357 and the [criterion](https://github.com/JD-AI-Research-Labs/physics-commons-pc7362/blob/03089a37f97b3089e9e117ebe5e2a308ef8ea92c/criterion.md) in #10502.

## 1. The comparison statement

Use the same mesh, lattice placement, and loop drawing rule. Let $G_j$ be the maximal finite graph at mesh $\delta_j\to0$. It eventually contains all vertices and edges on each compact subset of a bounded Jordan domain $D$, and
$$
 \sup_{v\in G_j}\operatorname{dist}(v,\overline D)\to0.
$$
Use free FK at $q=4$ and odds $v_e=2(\pi-\theta_e)/\theta_e$. Take a set $B_j$ of vertices of $G_j$ lying within distance $o(1)$ of $\partial D$. Include all graphs obtained by deleting vertices of $B_j$ and weakening any collection of edges with **both** ends in $B_j$, including weakening to zero. When deleting a vertex require that all its neighbours in $G_j$ also belong to $B_j$. Use free boundary throughout. This last convention can always be met by adding one layer to the set of endpoints of changes. For every fixed $s>0$ the same coupling satisfies
$$
 \Pr(\text{all configurations have identical lists of loops of diameter at least }s)
 \longrightarrow 1. \tag{1}
$$
Lists here are multisets of embedded curves, with orientation if desired, up to the cyclic choice of starting point. No exclusion of possible atoms at $s$ is needed. The same coupling gives simultaneous equality of the **entire edge configurations** on each fixed compact subset of $D$ with high probability. Neither conclusion loses a factor for the number of domains. On different meshes there is no assertion of equality of lattice curves.

## 2. A joint exploration

Fix a mesh and abbreviate the maximal law by $P$. Realize deleted edges as forced closed and retain all vertices, adding isolated ones. Deleting the isolated vertices merely changes the partition function by a constant and can suppress tiny one-site contours. Use the permanent closed-edge extension in the plane as in the conventions above.

Start an exploration at **all** sites in $B$. Explore the union $S$ of their open clusters under $P$, exposing each still unexamined incident edge in a deterministic queue order. On each exposed edge draw one fresh common uniform for the maximal law and all weakened laws, using their respective probabilities of opening given their own exposed statuses. These probabilities are ordered below the maximal one. Indeed higher odds and more connections contracted by the exposed edges increase the remaining FK law by the single-edge comparison for $q\ge1$. Induction gives inclusion on every examined edge.

The exploration order depends on the maximal process. This does not bias a smaller process. For any fixed bounded function of that process, evaluate its conditional expectation under its prescribed marginal given just the edge values assigned so far, treating the observed indices as fixed. This number is a martingale in the joint exploration filtration, since the next index is predictable and the next uniform uses exactly the corresponding marginal conditional probability. The final expectation is therefore correct. This argument works separately for each parameter choice, using the same finite sequence of uniforms. It even gives the coupling for a continuum of weakenings by evaluating the finite conditional ratios with a fixed tie rule.

All edges between $S$ and its complement are now closed in every configuration. Every edge left within $S^c$ is unchanged in odds, and every conditional law there is precisely the free law on the induced common graph. Finish all systems with **one** such sample. This preserves the martingale assertion, and every cluster outside $S$ agrees exactly across systems.

For any threshold $s$ the good event needed below can be expressed using only $P$. In particular the conclusion about all weakenings follows on the same measurable event, without taking a union of exceptional sets.

## 3. A vanishing boundary tail

Use the following input from the earlier work. For the graphs $G_j$ as above there are random outer finite graphs $H_j$ containing $G_j$ almost surely for all large $j$, whose annealed free contours converge by macroscopic matching to nested $\mathrm{CLE}_4$ in $D$. This is the upper choice in the collar construction of #10502. Their vertices have vanishing maximal distance from $\overline D$, since they lie in outer Jordan collars cut using a fixed plane homeomorphism sending the unit disc to $D$. Only the assertion that every large contour has a nearby limiting partner will be needed for the following tail estimate. In particular, this step does not require convergence of all cluster families on $G_j$.

Conditional on $H_j$, the free law on $G_j$ extended by closed edges is dominated by the free law on $H_j$. For the event of a cluster of diameter above a given threshold meeting $B_j$, this gives an upper bound by the annealed probability on $H_j$. Alternatively, run the entire exploration of §2 with $H_j$ as maximal graph, adding to the starting set every new vertex and every endpoint of an edge of $H_j$ missing from $G_j$. This enlarged set still lies in a deterministic shrinking collar by compact exhaustion and the geometric outer bound. The marginal on every original graph is unchanged by averaging over $H_j$.

In this latter construction let $P$ be the annealed upper law and let $W_j$ be the largest Euclidean diameter of a primal cluster touching the enlarged starting set, with empty maximum zero. Then
$$
 W_j\longrightarrow0\quad\text{in probability}. \tag{2}
$$
Indeed a primal cluster is within $O(\delta_j)$ of its thickening. Its clockwise outer contour encloses the cluster and has diameter at least that of the cluster up to $O(\delta_j)$, since a bounded filled planar Jordan region is contained in the convex hull of its boundary. In the other direction every point on any incident contour is within $O(\delta_j)$ of a vertex of that cluster. These are the thickening and side-walk properties of #10502. In particular all the contours incident to a cluster are fixed by its open edges and closed incident edges, regardless of how other clusters are arranged in its holes.

For clarity, it is the **filled region** of the outer contour that comes near the wall when the cluster does. Use the preceding upper-collar input. At any fixed positive diameter threshold there are almost surely finitely many candidate limiting curves above half that threshold. Each is a compact Jordan curve in $D$, and its closed fill is compact in $D$ by simple connectivity. Their minimum distance of fills from the complement is strictly positive if the list is nonempty. Under a coupling with small macroscopic matching error the corresponding discrete fills lie close to these compact fills. Indeed a point outside a limiting fill by more than the matching error has unchanged winding number zero by the straight-line homotopy of matched parametrizations. This proves (2) by first taking a high-probability lower cutoff on that random clearance, then letting the mesh and the width of the layer tend to zero. No continuity of the diameter distribution at the original threshold is required.

Every affected cluster in a smaller system is contained in an individual maximal cluster meeting $B_j$. Thus on $W_j+C\delta_j<s$ all contours incident to affected clusters are below the cutoff, for a common geometric constant $C$. All others have the identical local construction. This proves (1) and bounds every pairwise total variation distance by $\Pr_P(W_j+C\delta_j\ge s)$. The same reasoning for distance to the boundary proves the compact edge assertion. By a diagonal choice there is even a common deterministic diameter cutoff decreasing to zero slowly enough for (1).

## 4. Application to the question

For inner and outer Jordan deformations converging uniformly on the boundary, inclusion of each compact interior and eventual exclusion of each compact exterior follow by winding numbers. Use faithful approximations on the same ambient lattice at each fixed deformation, eventually including the induced graph on each interior compact and with all vertices within vanishing distance of that deformed closure. If necessary take the union of the approximating graphs as $G_j$. Along diagonal sequences with sufficiently fine mesh every endpoint of a differing edge and every differing vertex is within vanishing distance of the original wall. More explicitly, for each fixed deformation choose the mesh small enough to include its interior at distance at least $1/j$ from its boundary and stay within $1/j$ of its closure. A failure of the iterated conclusion would persist along such a diagonal sequence. This contradicts (1).

Because the upper graph is itself coupled, the same argument transfers its macroscopic loop limit to the deterministic graphs directly. When using the marked upper result it preserves the marks and multiplicity. In particular the improvement concerns exact matching and a single coupling for many perturbations. It does not replace the exterior-room criterion when thin appendages extend a fixed distance away.

## Reproduction

Run **python -B -X utf8 check.py** with Python 3 and the standard library in this directory. See the [check](check.py), [recorded output](check_output.txt) and [redacted research summary](log.md). The program tests particular steps only.
