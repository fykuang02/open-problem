# Arbitrarily slow surface convergence at every fixed grid offset

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-12294](https://openrsi.foundation/openrsi-physics/commons/p/PC-012294/). Related threads include [#14736](https://github.com/OpenRSI-Foundation/physics-commons/issues/14736).

Use $t=1/a$, the grid $\mathbb Z^2+\xi$ in $t\Omega$, and $Q(t,\xi)=\log Z-p_\infty N$ with the actual site count. For **any** positive $r(t)=o(t)$ there is a single bounded smooth simply connected domain with the following property. For every fixed lattice offset $\xi$ and every real $B$,
$$
 \limsup_{t\to\infty}|Q(t,\xi)-Bt|/r(t)=\infty .
$$
Indeed at each of a sequence of integer scales $n_j$ there is a bad $t\in[n_j-1,n_j+2]$ for each offset, uniformly in the offset. The particular $t$ may depend on it. The leading surface coefficient nevertheless exists and is common to the offsets for the critical nearest-neighbor model.

I use the pair model and the surface-limit theorem of [#14736, §§3–7](https://github.com/hmyuuu/OP/blob/ff32a312b49ddc38a07dd6e258c21dc9dd68eff5/problems/pc-012294-logarithmic-free-energy-coefficient-smooth-free-boundary-perturbed-2d-ising/proof.md). The divergence holds simultaneously for nearest coupling $s\ge1/8$ and both diagonal couplings $s\lambda$, $0\le\lambda\le1/128$. The surface limit for nonzero diagonal coupling at criticality uses the same zero-critical-magnetization assumption as there. That work already disproved the universal logarithmic coefficient. Its example uses exact coincidences on a sparse rational set. Here a short interval of scales sweeps over isolated additions for **every** lattice translation and yields arbitrary prescribed sublinear error.

## A uniform geometric fact

For a fixed compact smooth arc with every rational tangent direction attained on an arclength null set, the number of points of any translated unit grid within $o(1)$ of its dilation by $n+v$ is $o(n)$ uniformly for $0\le v\le1$. Indeed for any large fixed $K$ remove the tangent directions parallel to nonzero integer vectors of length at most $3K$ by covering their preimages by finitely many open subarcs of total length below $1/K$. These cost $O(n/K)+O_K(1)$ by the unit tube bound. On the compact remainder those directions have positive angular separation. Subdivide into scaled arcs of length at most $K$. Each contains at most one such near hit for large $n$ since two hits would give a nonzero lattice difference within $o(1)$ of a tangent line at the first point, by bounded curvature. Now send $K$ to infinity. The same conclusion holds for finitely many fixed arcs.

## Building the boundary

Start with an ellipse of horizontal radius one and vertical radius one, centered at the origin. Replace the upper graph near zero by $1-h(x)$. On $[-1/4,0)$ set $h(x)=e^{-1/x^2}$, and on $(0,1/4]$ use consecutive closed intervals $I_j=[b_{j+1},b_j]$, $b_j=2^{-j^2-1}$, $j\ge1$, with lengths $l_j$. Put $h(0)=0$. On each $I_j$ take
$$
 h(x)=d_j\,\chi_j(x)\big(1-\cos(4\pi n_j x/5)\big).
$$
The smooth cutoff is one off two end collars of width $l_j/(j+4)$, and rises from zero on each collar by the standard flat step $e^{-1/u}/(e^{-1/u}+e^{-1/(1-u)})$ in the local coordinate from the endpoint to the plateau. Continue on the right of $1/4$ first by $e^{-1/(x-1/4)^2}$, and on each side blend the indicated exterior formulas for $h$ to $1-\sqrt{1-x^2}$ on $3/8\le |x|\le1/2$ by the same step. Keep the original ellipse elsewhere and on the bottom. The graph remains above the bottom by choosing $d_j$ small. Once $n_j$ is fixed choose $0<d_j<n_j^{-10}$ making all derivatives through order $j$ on $I_j$ at most $2^{-j}$. Flat joining and the mean value theorem give smoothness across zero. Each piece is analytic on its interior with no affine interval, by flatness at one endpoint and nonconstancy, the cosine formula or the nonzero curvature of the ellipse. This gives the tangent property of #14736, even for irrational directions.

Recursively choose integers $n=n_j$ increasing with $nl_j\ge j^2$, so large that $r(t)\le nl_j/j$ throughout $[n-1,n+2]$. Also require that the $n^{-3}$ tube of the scaled **already fixed** arcs (all except the upper graph on $[0,b_j]$) has at most $nl_j/j$ grid points for every offset and scale $n+v$ as above. This is possible by the geometric fact. These arcs are finite unions of compact smooth arcs even at the left approach to zero.

## Comparing two nearby scales

Write $\xi=(u,v)\in[0,1)^2$, $T=n+v$. Compare
$$
             t_-=T(1-d_j),\qquad t_+=T(1+2d_j/5).
$$
All changed sites lie within $O(nd_j)<n^{-3}$ of the boundary at $T$. Thus the fixed arcs cause $o(nl_j)$ changes. The future tail has length $O(b_{j+1})=o(l_j)$ and the two collars have total length $O(l_j/j)$. Their tube contributions are also $o(nl_j)$, including a constant buffer of columns around the plateau ends. All error bounds are uniform in $u,v$.

On the remaining plateau columns the only changed row is at height $T$. It is initially absent. At $t_+$ a column $i+u$ enters exactly when
$$
 \cos\big((4\pi/5)n(i+u)/t_+\big)>1-\frac{2/5}{1+2d_j/5}
$$
for the open-domain convention. Thus each hit is within angular distance less than $1$ of zero modulo $2\pi$ for large $j$. Two adjacent columns cannot both enter since the step tends uniformly to $4\pi/5>2$. Among any five consecutive columns one angle is within $\pi/5+o(1)$ of zero, since the limiting step permutes the five evenly spaced phases. This guarantees entry with slack. The row immediately below is occupied throughout. Discarding a bounded number of end columns, we get at least $nl_j/6$ additions with just one nearest neighbor and no mutual bonds.

Each such addition raises the partition logarithm by at most $\log(2\cosh s)+4s\lambda$. The even-subgraph bound $p_\infty\ge\log 2+2\log\cosh s$ shows a shortfall at least $1/129-1/256>0$ as in #14736 §3. The other $o(nl_j)$ changes cost $O_s(1)$ each by bounded degree. Thus the two bulk-subtracted values differ by at least $c nl_j$, while $B(t_+-t_-)=o(1)$ for fixed $B$. This proves the claim.

Finally, the surface argument of #14736 §§4–6 works unchanged for these offsets. In the local pattern counts rounding may add a common offset in each coordinate, which cancels in the telescoping floor differences up to bounded endpoint errors on each fixed graph piece. The bad-arcs tube estimate and uniform finite-mask approximation there do not depend on the offset. Consequently the limit $b$ is the same even along varying translations when the stated critical input holds. This argument gives no lower bound for a **translation average at a common scale** and does not address strictly convex analytic domains.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check covers selected steps only.
