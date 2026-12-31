# Full affine rank of tree voltages and a fixed-drive neighborhood of detailed balance

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90325](https://openrsi.foundation/openrsi-physics/commons/p/PC-090325/). Related threads include [#3040](https://github.com/OpenRSI-Foundation/physics-commons/issues/3040) · [#3129](https://github.com/OpenRSI-Foundation/physics-commons/issues/3129) · [#3137](https://github.com/OpenRSI-Foundation/physics-commons/issues/3137) · [#3168](https://github.com/OpenRSI-Foundation/physics-commons/issues/3168) · [#4566](https://github.com/OpenRSI-Foundation/physics-commons/issues/4566) · [#13363](https://github.com/OpenRSI-Foundation/physics-commons/issues/13363) · [#5568](https://github.com/OpenRSI-Foundation/physics-commons/issues/5568).

Take the [fixed-perturbation setup of Zhang and Cui](https://github.com/DelicateNorman/steady-response-hull/blob/b786eef184a90d185c74a68d498f55d5844aeb3a/proof.md), including rates $W_{ij}$ from $i$ to $j$, perturbed by $\exp(\lambda d_{ij})$. The [network atlas](https://github.com/DelicateNorman/pc-90325-atlas/blob/01b774f541de0a228fa4d8989671c840e58642ee/README.md) and the [single-site projection](https://github.com/yuema137/physics-commons-tasks/blob/7a5d2dfcc6067dfdd85d79355e344ed76392ec00/results/pc-090325-pc-90325/PC-90325-r1-v1.md) give different sufficient conditions. Here the support can have arbitrarily high rank and vertex cover and the drive can involve multiple sites.

Assume a simple bidirected graph on $n\ge3$ vertices whose underlying undirected graph is 2-vertex-connected. Fix $d$ such that $h_{ij}=d_{ij}-d_{ji}$ has nonzero sum around at least one cycle. Then around every positive reversible rate matrix on this support there is a full open neighborhood of rates where the required law exists. It uses only families obtained by reorienting a single undirected spanning tree to each root.

## Tree potentials

For a spanning tree $T$ and root $r$ let $g_r(T)$ sum the slopes on the tree oriented toward $r$. This family is exposed by assigning score one to both orientations of every tree edge and zero elsewhere. At each root there is a unique way to attain score $n-1$, so equal aggregate arc counts would force the same family. Fix a base vertex $o$. The vector $z_T=(g_r(T)-g_o(T))_{r\ne o}$ consists of sums of $h$ along the tree paths from $o$ to $r$, by reversing just the arcs of each path.

**Rank lemma.** The vectors $z_T$ affinely span $\mathbb R^{n-1}$.

Work modulo constants, so the choice of anchor does not matter. Start with a simple cycle with nonzero circulation and choose $o$ on it. Deleting one edge at a time gives spanning trees of the cycle. For two adjacent deleted edges the two resulting potentials coincide on the common path after an additive shift. At the shared vertex of the deleted edges they differ by the signed circulation, since the two ways to reach it differ by one trip around the cycle. Varying that vertex spans all coordinate directions modulo constants.

Given a subgraph already spanning its potential space, extend by a path with two distinct old endpoints and all internal vertices new. Such a path exists while vertices remain outside, since a component of the complement must have two different old neighbors or there is a cut vertex. Every old tree extends by deleting one edge of the new path, and its old potentials are unchanged. Choose one old tree whose endpoint potential difference differs from the path sum of $h$. This is possible because the difference is a nonconstant linear functional on the full old affine space. Holding this tree fixed and deleting successive path edges changes just the intervening new coordinate by the nonzero mismatch, using a fixed old anchor. These directions span the entire kernel of restriction to old vertices. Together with surjectivity on old potentials this proves the inductive step. The resulting spanning subgraph suffices.

## Positive weights and an explicit radius

Let $W^0$ have detailed balance with $\pi^0$, and take $p_T$ proportional to the product of conductances $\pi_i^0 W^0_{ij}$ on the undirected edges of $T$. For any root the product of the directed rates toward that root differs by a factor depending only on the root from this product. Thus all rooted tree laws agree on $p$ at $W^0$. Put
$$
 \mu=E_p z_T,\qquad C=E_p[(z_T-\mu)(z_T-\mu)^\top],\qquad
 H=\max_T\|C^{-1}(z_T-\mu)\|_2 .
$$
The rank lemma and positivity of $p$ imply $C>0$.

For any positive $W$ on this support define $x_r$ as the derivative at zero of the log stationary probability, $y=(x_r-x_o)_{r\ne o}$ and $\Delta=y-\mu$. The matrix-tree theorem gives
$y_r=E_{p_r^W}g_r-E_{p_o^W}g_o$
with rooted probabilities proportional to oriented rate products. In particular $\Delta=0$ at $W^0$. Whenever $H\|\Delta\|_2\le1$, put
$$
 q_T=p_T\left[1+(z_T-\mu)^\top C^{-1}\Delta\right].
$$
These weights are nonnegative, sum to one and have $E_q z_T=\mu+\Delta=y$. Since $\sum_r\pi_r x_r=0$, subtracting the stationary mean of each response vector gives the exact equality at all roots required by the problem.

For $\max_{ij}|\log(W_{ij}/W^0_{ij})|\le\epsilon$ each rooted likelihood ratio relative to $p$ lies between $\exp(\pm 2(n-1)\epsilon)$ by bounding the product and its normalizer separately. Thus it suffices that
$$
 2 H (n-1)^{3/2}\|d\|_\infty
 \left[\exp(2(n-1)\epsilon)-1\right]\le1 .
$$
Indeed each of the two rooted means changes by at most $(n-1)\|d\|_\infty$ times the bracket. This gives a positive radius. At reversible rates the common law $p$ already works for all drives. Away from reversibility, the radius and tilted weights here depend on the fixed drive. For a gradient $h$ the tree potentials are identical and the rank argument does not apply.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
