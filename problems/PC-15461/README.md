# Deterministic mesoscopic scales and a martingale of contour velocities

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-15461](https://openrsi.foundation/openrsi-physics/commons/p/PC-015461/). Related threads include [#14441](https://github.com/OpenRSI-Foundation/physics-commons/issues/14441).

## Statement

I use the macroscopic tightness and uniform window moment bounds of [Huai-Ming Yu, #14441, Theorems 1 and 3 and §10](https://github.com/hmyuuu/OP/blob/a989da464635fce6ffd5724c73931908c1b0b774/problems/pc-015461-nondegenerate-scaling-limit-3d-strict-self-avoiding-walk/proof.md) for the uniform strict three-dimensional walk. These substantial inputs from a recent submission are not rederived. Its straightness conclusion uses a random dyadic scale. The following refinement keeps only the root random and couples scales.

Let $Y_n=X^{(n)}\log n/n$ in the notation of the question. Take $U$ uniform on $[0,1]$ independently of the walk. Use the zoom
$$
 Q_{n,h}(t)=[Y_n(U+th/n)-Y_n(U)]/(h/n),\qquad 0\le t\le1,
$$
extending constantly past the endpoint. From **every** subsequence we can extract a single subsequence and a countable exceptional set in $(0,1)$ with the following property. For any finite list $1>r_1>\cdots>r_j>0$ outside that set, and **any** deterministic lengths $h_i=n^{r_i+o(1)}$, we have joint weak convergence in uniform path topologies,
$$
 (Y_n,U,(Q_{n,h_i})_i)\ \Longrightarrow\ (Y,U,(t\mapsto t V_{r_i})_i).
$$
Here $Y$ is Lipschitz, independent of $U$, and $V$ obeys
$$
 E[V_r\mid Y,U]=Y'(U),\qquad
 E[V_{r_i}\mid Y,U,V_{r_1},\ldots,V_{r_{i-1}}]=V_{r_{i-1}}\quad(i\ge2).
$$
The consistent velocities therefore form an $L^2$ martingale in order of **decreasing** exponent with initial value $Y'(U)$, bounded in $L^2$ on exponent ranges away from zero. With normalization $\log h/h$ the limiting slopes become $rV_r$. This gives no positive lower bound on the motion.

## Energy extraction

For each $k\ge0$ let $M_{n,k}$ be the slope of $Y_n$ across the dyadic cell of depth $k$ containing $U$, ignoring null boundary ambiguities. This is the conditional expectation of $Y_n'(U)$ given the full walk and the cell index. It is an exact martingale in $k$. Write $e_{n,k}=E|M_{n,k}|^2$, so the squared $L^2$ distance between depths is the difference in energies.

For $k=\lfloor(1-r+o(1))\log_2 n\rfloor$ with $0<r<1$, the slopes have bounded fourth moments, uniformly on compact exponent intervals. Here is the transfer from §10 of #14441 to aligned cells. Write $a=2^{-k}$ and $H=\lceil 4na\rceil$. Except within $O(a+1/n)$ of either endpoint, the cell lies in the $H$-step window starting at $\lfloor nU\rfloor-\lceil na\rceil-1$. The subprobability of each valid start on this event is at most $1/n$. Thus the fourth moment there is bounded by the uniform window supremum moment times $(2H\log n/(na\log H))^4$. On the exceptional event the bound $\log n$ on the Lipschitz constant suffices. This argument needs no stationarity of the steps.

Extract convergence of the nonincreasing functions $e_{n,\lfloor(1-r)\log_2 n\rfloor}$ on a countable dense set in $(0,1)$. By monotonicity the limiting left and right envelopes agree off a countable set. At every such good $r$, **all** sequences of depths with $k/\log_2 n\to1-r$ have the same energy limit $e(r)$ by squeezing. This gives mean-square agreement of their slopes. Take a further subsequence with joint convergence of $Y_n,U$ and the slopes at a countable dense set of good exponents by tightness. For each additional good exponent, approximation from this set has vanishing limiting mean-square error by the energy difference formula and continuity there. Hence the joint limits extend to all finite lists, independent of the particular approximating depths. Equivalently, construct the remaining slopes by $L^2$ completion in the countable joint limit, using fourth moments for convergence of second moments. Monotonicity bounds all energies for $r$ bounded away from zero by a single finer good exponent.

## From a cell to the moving window

Fix a good exponent and let $\delta=h/n$. Choose a fixed $D\ge2$ and a coarser depth $k$ with $D\delta\le 2^{-k}<2D\delta$. With probability at least $1-1/D$ the window from $U$ is inside that one cell $J$. Also put $l=k+\lceil 2\log_2(\log n)\rceil$. The piecewise linear interpolant of $Y_n$ on the depth-$l$ mesh differs from $Y_n$ by at most $2^{-l}\log n$ uniformly. For its zoom inside $J$, the uniform error from the line of slope $M_{n,k}$ is bounded by
$$
 \delta^{-1}\int_J |M_{n,l}(v)-M_{n,k}(v)|\,dv,
$$
where $v$ replaces $U$. Its squared expectation, without even restricting to windows inside the cell, is at most $4D^2(e_{n,l}-e_{n,k})$ by Jensen and the uniform choice of cell. This tends to zero for fixed $D$. The interpolation error divided by $\delta$ vanishes too. First let $n$ tend to infinity, then $D$ to infinity. By mean-square agreement of the coarser and canonical slopes this proves the zoom claim, simultaneously for any fixed finite list by a union bound. Rounding $nU$ down to an integer costs at most $2\log n/h$. For one window conditioning the rounded root to admit all $h$ steps changes its law by $O(h/n)$, recovering the usual uniform starting index.

## Conditional identities

For two consecutive chosen depths, test the exact martingale identity by bounded continuous functions of the walk, earlier slopes through the coarser depth, and the left endpoint of the coarser cell in place of $U$. This endpoint tends uniformly to $U$. Passing to the joint limit by uniform integrability gives the second displayed conditional identity. For the first use a fixed depth $d$ and tests of $Y_n$ and that cell index. At fixed $d$ slopes converge as continuous endpoint evaluations except at null dyadic boundaries of $U$. The identity gives $E[V_r\mid Y,\text{depth-}d\text{ cell}]$ equal to the slope of $Y$ on that cell. Let $d\to\infty$ by martingale convergence and differentiability of a Lipschitz path at an independent uniform point. This proves the first identity. No assertion of convergence of the entire original sequence or of a nonconstant $Y$ follows.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
