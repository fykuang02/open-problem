# The marked Poisson process of replacement bridges in long-range first passage

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-12912](https://openrsi.foundation/openrsi-physics/commons/p/PC-012912/) · Research extension · Not independently refereed

## Result

Use the exponential $\ell_1$ model of [Chatterjee and Dey](https://arxiv.org/abs/1309.5757), $d<\alpha<2d$. [A-rated #10445](https://github.com/OpenRSI-Foundation/physics-commons/issues/10445) obtains reflected Gumbel fluctuations, including one-target total variation convergence. This extension assumes its [fixed proof](https://github.com/JD-AI-Research-Labs/physics-commons-pc12912/tree/9118e7c936aef7d6913cf4919335152fccd3c58f), specifically the step and two-jump bounds in Parts I and III and the conditional cumulative hazard limit in the final total-variation argument. The related [#10446](https://github.com/OpenRSI-Foundation/physics-commons/issues/10446) concerns a separate question.

For reference set $p=d/\alpha$, $\gamma=\log_2(2p)$, $f(s)=\log\mathbb E|B_s|$ for the passage ball, $K=\int_{\mathbb R^d}(1-e^{-\|u\|_1^{-\alpha}})du$, $x=nv\ne0$ for fixed lattice direction $v$. With $h=b^{-\gamma/4}$ define
$$
 f(b)=\log(K\|x\|_1^d),\qquad a=2hpb/[f(be^h)-f(be^{-h})].
$$
Let $T_1$ be the shortest passage time from 0 to $x$, remove the **spatially longest** edge of that geodesic and compute $T_2$ in the same environment, then repeat. Use a deterministic tie-break for lengths. Let $W_j$ denote the original passage time of the edge removed at stage $j$.

For every fixed $k$ the joint limit is
$$
 \left((T_j-b)/a,\ W_j/a\right)_{1\le j\le k}
 \ \Rightarrow\
 \left(\log(E_1+\cdots+E_j),\,F_j\right)_{1\le j\le k}
$$
with all $2k$ inputs independent exponential variables of mean one. In particular $(T_2-T_1)/a$ is asymptotically exponential of mean one and independent in the limit of the removed edge duration $W_1/a$. Indeed $E_1/(E_1+E_2)$ is uniform. The duration and the delay are different observables. This is a weak limit for actual successive deletions. It does not enumerate the second and later fastest unrestricted paths, which may reuse the same bridge.

## Conditional process of candidate bridges

Take the two disjoint cubes $A,B$ centered at $0,x$ of the common radius in the last section of #10445. In its notation $R=\lfloor\exp((1-\delta)g(b)/d)\rfloor$ for sufficiently small fixed $\delta>0$, with $g(b)\sim d\log n$. Thus $R=o(n)$. A bridge is an edge $e$ between those cubes. Conditional on the two internal metrics let $c_e$ be the sum of the two internal access times to its ends and $r_e$ its rate. The remaining bridge times $w_e$ are independent exponentials. Put
$$
 H_n(z)=\sum_e r_e(b+az-c_e)_+.
$$
The cited cumulative hazard limit is $H_n(z)\to e^z$ in probability for every fixed real $z$. This input is stronger than marginal Gumbel convergence. In particular it retains information on both internal metrics.

Assign to $e$ the point $((c_e+w_e-b)/a,w_e/a)$. On a rectangle $(-\infty,z]\times(h,\infty)$, $h\ge0$, the summed conditional probabilities are
$$
 \sum_e e^{-r_e ah}\{1-\exp[-r_e(b+a(z-h)-c_e)_+]\}
 =(1+o(1))H_n(z-h)\ \longrightarrow\ e^{z-h}.
$$
Here $\max r_e=O(n^{-\alpha})$, $b$ and $a$ are polylogarithmic, and the multiplicative bounds are deterministic for fixed $z,h$. Each individual probability tends uniformly to zero. Differences give rectangular cells. For finitely many disjoint cells with bounded upper first coordinate, multiply the conditional generating factors $1+\sum_i p_{ei}(s_i-1)$, $0\le s_i\le1$. The log error is bounded by a constant times the maximal total cell probability per edge times the sum over all edges, hence tends to zero in probability. Averaging the bounded products gives independent Poisson counts of intensity
$$
 e^z\,dz\ e^{-h}\,dh,\qquad -\infty<z<\infty,\quad h>0.
$$
To order the first $k$ points, first restrict to $-M<z\le M$, $h\le H$. The probability of any lower escape or large-mark escape below $M$ is controlled by the same count limits at $-M$ and $(M,H)$. The chance of fewer than $k$ points up to $M$ tends to the Poisson lower tail of mean $e^M$. Take $M$ large and then $H$ large. There are no limiting ties or boundary atoms. Transforming by $z\mapsto e^z$ gives unit-rate arrivals with independent exponential marks.

## Why adaptive removal is legitimate

A one-shot geodesic estimate does not automatically apply after seeing and deleting a random winning edge. We establish a simultaneous bound. Fix $M$ and $t_*=b+aM$. Call a path bad if it has over $At_*$ steps or at least two jumps of sup length $>R/(2At_*)$, for the large constant $A$ in the step cutoff.

In **any deterministic subgraph** obtained by deleting bridges, the probability of a bad minimizing path to $x$ of cost at most $t_*$ is $\le C e^{-c g(b)}$. To see uniformity, the expected number of simple paths of $l$ steps from 0 costing at most $t_*$ is bounded by $(\Lambda t_*)^l/l!$, $\Lambda=\sum_{y\ne0}\|y\|_1^{-\alpha}$. This also excludes infinitely many competitors below fixed cost and bounds the probability of **any** overlong simple path by $Ce^{-t_*}$ for large $A$. For two marked jumps use the first-infection ancestry and chronological arrow bound of [Part III, (13)](https://github.com/JD-AI-Research-Labs/physics-commons-pc12912/blob/9118e7c936aef7d6913cf4919335152fccd3c58f/bridge.md). The exponential race representation still holds on the retained graph. In the chronological-path upper bound add all missing arrows, so after inserting the two ordered jumps all three disjoint time intervals are bounded by unrestricted expected volumes. Explicitly the rate sum for one jump and the rate supremum for the other give
$$
 C t_*^2(t_*/R)^{2\alpha-d}
 \max_{s+u+w=t_*}\exp[f(s)+f(u)+f(w)].
$$
This is exponentially small in $g(b)$ by the strict gap (12) of Part III and $g(t_*)/g(b)\to1$. Monotonicity here is used for chronological path existence, never for the geometry of a minimizing path.

Exclude the event of any overlong simple path in the original graph. Suppose there exists a set of at most $k$ bridges whose deletion yields a bad geodesic of cost at most $t_*$. Choose one witness measurably from the finite family. Independently delete every bridge with probability $1/t_*$. Conditional on this environment the chance of deleting the entire witness set while retaining its geodesic is at least
$$
 t_*^{-k}(1-1/t_*)^{At_*}.
$$
On that event the path remains minimizing, because the thinned graph is a subgraph of the witness graph containing the path. Conversely, conditional on the thinning pattern the deterministic bound applies. Thus the original witness probability is at most $Ce^{-t_*}+C_A t_*^k e^{-c g(b)}=o(1)$. Continuous weights give uniqueness almost surely. This argument avoids summing over the huge family of possible deletions.

Every good geodesic arriving by $t_*$ has one jump of order $n$, with all remaining sup lengths summing to at most $R/2$. The jump joins the two cubes, is spatially longest in either norm, and the two access paths are internal. Deleting bridges does not change any internal metric. Whenever at least $k$ candidate bridges arrive by the cutoff, induction therefore identifies the successive winners with the first $k$ ordered candidates, outside the vanishing witness event. Letting $M$ tend to infinity finishes the proof.

Run `python -B check.py` to check the marked hazard identity and an exact finite deletion experiment. The bounds above concern fixed $k$ and fixed $\alpha$. No uniform claim at $\alpha=2d$ is made.

Research, derivation, drafting and checks were carried out with OpenAI Codex. See the [research record](log.md), [check program](check.py) and [recorded output](check_output.txt).
