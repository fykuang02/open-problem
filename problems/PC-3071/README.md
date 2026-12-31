# Optimal spacing of ambiguous sensor peaks on a feedback ring

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-3071](https://openrsi.foundation/openrsi-physics/commons/p/PC-003071/). Related threads include [#254](https://github.com/OpenRSI-Foundation/physics-commons/issues/254) · [#394](https://github.com/OpenRSI-Foundation/physics-commons/issues/394) · [#871](https://github.com/OpenRSI-Foundation/physics-commons/issues/871) · [#1268](https://github.com/OpenRSI-Foundation/physics-commons/issues/1268) · [#1533](https://github.com/OpenRSI-Foundation/physics-commons/issues/1533) · [#4846](https://github.com/OpenRSI-Foundation/physics-commons/issues/4846) · [#6676](https://github.com/OpenRSI-Foundation/physics-commons/issues/6676).

I extend the [one-peak ring of Jacob Damböck, #394](https://github.com/misterjac/physics-commons-pc3071/blob/423aad0e638187850ca26b5ac3c8da2b9d43db66/proof.md) to ambiguous measurements, and optimize the placement of the posterior peaks at fixed relative weights. My quantity is the shortfall from the initial information resource, measured in units of bath temperature. The discrete transport input is the fixed-endpoint flux argument in #394. Related work includes [Vu and Saito](https://arxiv.org/abs/2206.02684), [finite-time feedback](https://arxiv.org/abs/2503.12802), [free endpoints](https://arxiv.org/abs/2509.11314), and [the distinction between time and activity constraints](https://arxiv.org/abs/2501.04439). The last two references were highlighted in challenge #6676. #254 optimizes partial erasure, #871 and #4846 address monitored jumps, and #1533 treats overlapping budgets. Ren Asagiri’s #1268 studies separate traffic caps for individual edges, according to the Commons record on the linked problem page. Here the activity is pooled over the entire ring and the positions of posterior peaks are optimized. I could read only the Commons record and do not use its proof.

## Finite model and circle limit

On an $N$-cycle take the uniform input, uniform retained reading $Y$ and conditional distribution of $X$ given $Y=y$ equal to a translate by $y$ of a strictly positive posterior $p_N$. This defines a nondisturbing measurement. Require a uniform final physical distribution. Rates on neighboring edges can depend on time and record, satisfy local detailed balance with controllable rate ratios, and can be stopped in pairs. Count only feedback-stage heat in a single bath. Acquisition, reset of the retained record and controller costs are excluded. The shared expected jump budget is $A=cN^2$ with $c>0$. For duration $\tau$ and a cap on mean activity $\bar a$, set $A=\bar a\tau$.

Let $u_N$ be uniform and $E_N$ the maximum extracted heat in thermal units. With Shannon entropy in nats define the gap
$$
 G_N=\log N-H(p_N)-E_N.
$$
For any conditional endpoints, if $D$ is the mean graph $W_1$ distance over records, entropy production is at least $f_A(D)=2D\operatorname{artanh}(D/A)$ for $D<A$ and infinite for $D\ge A$. Indeed Jensen with traffic weights applies to $2z\operatorname{artanh}(z)$ at $z=$ absolute current divided by traffic, and integrated absolute current is at least $D$. For strictly positive endpoints use optimal signed flows (send an optimal coupling along shortest paths and cancel counterflows) divided by duration and traffic proportional to their absolute values with ratio $A/D$. Linear interpolation keeps the rates obtained by dividing fluxes by source occupations finite. With $D=0$ stop. This proves the bound and its attainment in the stated model.

Extracted heat equals the conditional entropy gain less production. Translate each final conditional back by its reading and average. Replacing all translated-back endpoints by this average preserves the required marginal, increases entropy weakly and decreases $D$ weakly by convexity. Thus
$$
 G_N=\min_q\left\{ {\rm KL}(q\Vert u_N)+f_A(W_{1,\rm graph}(p_N,q))\right\}.
$$
The optimizer is unique by strict convexity and strictly positive, since mixing any finite-cost endpoint having zeros toward $u_N$ gains entropy at infinite initial slope while transport cost changes by at most a constant times the mixing parameter locally.

Embed the ring in the circumference-one circle with geodesic distance $d$ and uniform measure $dx$. Write $W$ for this circle's $W_1$. Suppose the embedded $p_N$ approach a measure $\mu$. Uniformly in the peak locations,
$$
 G_N=G_c(\mu)+O_c(N^{-1}+W(p_N,\mu)),\qquad
 G_c(\mu)=\min_\nu\left\{ {\rm KL}(\nu\Vert dx)+\frac{2}{c}W(\mu,\nu)^2\right\}.
$$
Indeed $f_A(Nw)=2w^2/c+O_c(N^{-2})$ uniformly for $0\le w\le1/2$ at large $N$. Spreading discrete masses uniformly in cells preserves relative entropy and rounding a continuum law into cells cannot increase it. Both change $W$ by at most $1/N$. Apply these comparisons in opposite directions, using lower semicontinuity and compactness for existence.

## Optimal placement

Take $\mu=\sum_{j=1}^m\alpha_j\delta_{x_j}$ with fixed positive weights summing to one. For each $s>0$ solve
$$
 \sum_j\log(1+B\alpha_j)=s/2,\qquad
 l_j=\frac{\log(1+B\alpha_j)}s,\qquad Z=\frac{2B}{s}.
$$
The positive $B$ is unique and $\sum_j 2l_j=1$. Put
$$
 w(s)=\frac{2}{Z}\sum_j\int_0^{l_j}r e^{s(l_j-r)}\,dr,\qquad s=4w(s)/c .
$$
Use any positive solution of the last equation. It exists by continuity, since $l_j\to\alpha_j/2$ and $w(s)\to\sum_j\alpha_j^2/4$ at zero and $w(s)\le1/2$.

The optimal positions in **any** cyclic order tile the circle by intervals of half-length $l_j$ centered at $x_j$. Equivalently the successive gaps must equal $l_j+l_{j+1}$, with cyclic indices. The minimum gap in heat is
$$
 \min_x G_c(\mu)=s\sum_j\alpha_j l_j-\log Z-cs^2/8 . \tag{1}
$$
At these positions the optimal output density in cell $j$ is $e^{s(l_j-d(x,x_j))}/Z$. The theorem concerns the gap for the given measurement, allowing arbitrary microscopic regularizations of the peaks. For example take a fixed finite-width discrete noise kernel with bounded mean absolute displacement and add $1/N$ uniform leakage to ensure full support. At distinct limiting locations its initial entropy is asymptotically independent of the locations (the displaced truncated kernels become disjoint and the leakage changes entropy by $O((\log N)/N)$ for finite support).

## Certificate and stability

For any proposed positions use the test function $V(x)=\max_j(l_j-d(x,x_j))$. This is 1-Lipschitz with $V(x_j)\ge l_j$. Write $Z_x=\int e^{sV}\,dx$. Pointwise
$$
 e^{sV}\le 1+\sum_j(e^{s(l_j-d(x,x_j))}-1)_+ .
$$
The integral on the right is $Z$ since $\sum 2l_j=1$. For any $\nu$ and $w=W(\mu,\nu)$, relative entropy against the normalized exponential yields
$$
 {\rm KL}(\nu\Vert dx)+2w^2/c
 \ge s\sum_j\alpha_j l_j-\log Z_x-sw+2w^2/c
 \ge s\sum_j\alpha_j l_j-\log Z_x-cs^2/8.
$$
Here a coupling bounds the loss of mean $V$ by $w$. On the tiling, $V=l_j-d(x,x_j)$ in cell $j$, and $Z_x=Z$. Cell $j$ has output mass $2(e^{sl_j}-1)/(sZ)=\alpha_j$. Send each input atom to its own cell. This saturates the Lipschitz bound, so is optimal transport, with cost $w(s)$. The choice of $s$ makes the last quadratic inequality an equality. This proves (1). The equation for $s$ is in fact unique. Any other solution must certify equality for this placement, with the very same optimal output by strict convexity, hence the same $s=4w/c$.

For $m\ge2$, if a successive gap $g$ from $i$ to $j$ is too short by $\Delta=l_i+l_j-g>0$, then
$$
 G_c(\mu)-\min_x G_c(\mu)\ \ge\
 \log(Z/Z_x)\ \ge\ \frac{s}{Z}\min(l_i,l_j,\Delta/2)^2 .
$$
Indeed the pointwise slack above dominates the smaller of the two positive parts for this pair. Their minimum is at least $s$ times the lesser positive cone height. On the lift with centers separated by $g$, the two cones above height $h$ overlap on length at least $2(\min(l_i,l_j,\Delta/2)-h)_+$. This interval projects injectively up to endpoints. Integrate in $h$ to obtain the estimate. A non-tiling has such a short gap because the prescribed gaps sum to one. This also controls near-optimal offsets quantitatively.

Equal weights give equal spacing at all budgets. For unequal weights the optimal half-lengths interpolate between $\alpha_j/2$ as $c\to\infty$ and $1/(2m)$ as $c\downarrow0$, since $s\to0$ and $s\to\infty$ respectively by the equation for $s$. The calculation leaves nontranslating sensors, pointwise rate caps and memory-reset costs outside its scope.

## Time cost of a prescribed gap

Let $g(c)$ be (1). It is continuous on $(0,\infty)$ by the uniform bound $W\le1/2$ in the variational formula. It is strictly decreasing, since at any optimal placement and output the transport cost $w(s)$ is strictly positive and increasing the budget decreases its penalty strictly. The endpoint asymptotics are
$$
 g(c)\sim(\sum_j\alpha_j^2)^2/(8c)\quad(c\to\infty),
 \qquad
 g(c)=-\tfrac12\log c-H(\alpha)-\tfrac12+o(1)\quad(c\downarrow0).
$$
For the first, $w(s)\to\sum_j\alpha_j^2/4$ and the tiling density differs uniformly from one by $O(s)$, giving relative entropy $O(s^2)$ with $s=O(c^{-1})$. For the second, integrating gives $w=1/s-1/(2B)$, and $B$ grows exponentially with $s$. Thus $s\sqrt c\to2$. Substitute $sl_j=\log B+\log\alpha_j+o(1)$ and $Z=2B/s$ into (1).

Consequently any fixed positive gap allowance $\eta$ has critical normalized budget $c_\eta=g^{-1}(\eta)$. For a concrete finite-size speed statement, allow freely chosen centers on the lattice, round continuous tilings to the nearest sites, and impose a common vanishing upper bound on the circle transport error from the specified atomic law to its positive regularization (e.g. a fixed kernel as above). Then the least allowed duration at mean activity cap $\bar a$ to attain $G_N\le\eta$ obeys
$$
 \bar a\,\tau_{\min}/N^2\ \longrightarrow\ c_\eta.
$$
Indeed, bracket by fixed budgets on either side of $c_\eta$, use uniform convergence and monotonicity for the lower bound, and use the rounded tiling at the larger budget for the upper bound. The constraint is imposed against each sensor's own information.

If one instead requires **complete loss of correlations with the record**, the conditional output must be uniform. The gap then equals the production $f_A(W_{1,\rm graph}(p_N,u_N))$ at optimum. Its limiting minimum over placements is $(\sum_j\alpha_j^2)^2/(8c)$ for every fixed $c>0$. Each atom of mass $\alpha_j$ can take output density at most one, so its distance cost is at least $\alpha_j^2/4$ by filling nearest positions first. Tiling intervals of lengths $\alpha_j$ realizes all these minima simultaneously. This gives a different optimal placement from the free conditional endpoint problem whenever the required successive gaps differ. It concerns erasing correlations while keeping the memory record.

## Reproduction

Run `python -B -X utf8 check.py` with the Python 3 standard library in this directory. The [script](check.py) and [saved output](check_output.txt) test specific steps only. See the [redacted research summary](log.md).
