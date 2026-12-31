# Matching the hopper arch to large contact faces

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91129](https://openrsi.foundation/openrsi-physics/commons/p/PC-091129/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with analysis, source comparison, drafting and checks. Partial result for independent review.

Use $W,N$ of Xinglang Zhang and Zhiqing Cui [#9965](https://github.com/OpenRSI-Foundation/physics-commons/issues/9965) and the large faces of Yue Ma [#13024](https://github.com/OpenRSI-Foundation/physics-commons/issues/13024), namely bounded faces of the disk contact graph with boundary walk of length at least five. Write $F$ for their number. We obtain
$$
                   N\ge (W-2F-4)_+^2/24
$$
and a simultaneous spatial assignment below. This refines Ma's denominator $24(1+\sqrt2)$ and additive loss 8. Yohtaro Soga's [#10561](https://github.com/OpenRSI-Foundation/physics-commons/issues/10561) unconditional linear population estimate remains complementary.

## Geometry and cost

Take $W>0$. Use the lower-chain facts in [Zhang and Cui §§7–10](https://github.com/DelicateNorman/hopper-arches/blob/5c4e9778f5fb1210fdbd5d240e87065a9a89f9c7/proof.md) and [Ma §§1–2](https://github.com/yuema137/physics-commons-tasks/blob/f6490dd6d10f8fcb031d75ccac96d7c0cd4d8d49/results/pc-091129-arch-faces/hopper-faces.md). The chain covers $I=[-W/2,W/2]$, and successive edge angles decrease strictly in $(-\pi/4,\pi/4)$. Split $I$ at a maximum of the chain height, using an endpoint for a monotone graph. Let $L$ be the three vertical lines at endpoints and split, allowing duplicates. No wall contact lies in either open subinterval.

Take the midpoints $p_i$ of all chain edges completely in a single closed subinterval. Choose any boundary vertex $q_j$ of each large face. A midpoint may go to $L$ at cost $\ell_i=\operatorname{dist}(p_i,L)$ or to $q_j$ at cost
$$
 c_{ij}=\operatorname{dist}(q_j,R_i),\qquad
 R_i=\{p_i-(0,s):s\ge0\}.
$$
Each face allows at most two assignments. **The minimum total cost is at most $4N$.** Thus empty stretches and competition for the same faces can be tested together.

## Weighted windows

On each open vertical strip between consecutive lines take a nonnegative 1-Lipschitz function $w$ vanishing at its vertical boundaries and nonincreasing in height. Use zero outside. For level $t>0$ retain the vertices where $w>t$ separately in the two strips. Nonconvex level sets may omit centers enclosed by retained edges.

For each retained graph **fill in all original vertices enclosed by its cycles**, and take the induced graph again. Every added vertex stays in the same open strip. No new exterior edge from an added vertex can cross an enclosing cycle by planarity. Thus no crossing count increases. The resulting bounded faces are original, including in the presence of bridges, as each original component meets the walls and cannot be enclosed separately. For every added vertex, a vertical ray upwards reaches a retained edge on or above it. An endpoint lies within $1/2$ of the intersection. Consequently each added vertex satisfies $w>t-1/2$ by vertical monotonicity.

Ma's rotation inequality bounds the number of retained full chain edges by twice the number of large faces inside plus the crossing edge count. Indeed the edge classes formed by triangles and opposite rhombus sides have a single direction modulo $\pi/3$, so those chain edges give distinct classes within each strip. Each class has one rotation parameter. Integrating the corresponding edge velocity differences requires at most two equations per large face, plus one per crossing to pin the outside. A nonzero motion in the common kernel contradicts strictness by straight displacement. This proof applies to filled windows without convexity.

Write $Q(t)$ for the sum of crossing counts before filling. Its integral is at most $3N$. Give $w$ opposite signs in the two strips. The resulting function is 1-Lipschitz, and the integrated contribution of each edge equals the absolute signed difference, at most one. Degree is at most six.

For matching use levels $t+1/2$ in place of $t$. A midpoint with $w(p_i)>t+1$ has both endpoints retained. Each counted face has $w(q_j)>t$. Integration therefore gives
$$
 \sum_i (w(p_i)-1)_+\le 2\sum_j w(q_j)+3N .
$$

For the assignment dual use a specific family of windows. For numbers $0\le u_i\le\ell_i$ put
$$
 w(x)=\max_i (u_i-\operatorname{dist}(x,R_i))_+ .
$$
Use zero for an empty family. This function satisfies the window hypotheses. In particular $w(p_i)\ge u_i$.

The ordinary capacitated assignment dual maximizes $\sum_i u_i-2\sum_j v_j$ with $v_j\ge0$, $u_i\le\ell_i$, $u_i-v_j\le c_{ij}$. One can raise negative $u_i$ to zero and take $v_j=w(q_j)$. The assignment polytope is integral by the bipartite incidence matrix (duplicate the slots and use private outside options). Thus the bound immediately gives total cost at most $4N$.

## The scalar estimate

Use the vertical strips with $w(x)=\operatorname{dist}(x,L)$ inside and zero outside. Convexity of the trimmed strips removes the need to fill. At level $t$ the total remaining length is at least $W-4t$. Each interval loses at most two units of projected length to incomplete edges. Each full edge projects to at most one, hence
$$
                  Q(t)\ge(W-4t-4-2F)_+ .
$$
Integration gives $(W-4-2F)_+^2/8\le3N$ as claimed.

For comparison with a scalar count, the finite test uses six hypothetical midpoint demands concentrated near one of three capacity-two faces. It compares an integral assignment to explicit dual weights despite balanced total capacity.

## Scope and verification

This gives necessary conditions. Existence at unbounded width remains open. Run `python check.py` in this directory with Python 3.10 or newer. The finite check is separate from the proof.
