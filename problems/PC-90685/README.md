# Complex stability and summable response at a larger hard-hexagon activity

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90685](https://openrsi.foundation/openrsi-physics/commons/p/PC-090685/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with derivations, comparisons, writing and checks. Partial result for independent review.

For Yue Ma's [#5328](https://github.com/OpenRSI-Foundation/physics-commons/issues/5328) let $Z=91/25,\ \theta=9999/10000$. For every $1<c<1/\theta$ the following hold.

1. Arbitrary site activities in $[0,cZ]$ have strong spatial mixing on the triangular lattice, with exponential factor $c\theta$. In particular the homogeneous critical activity satisfies $a_c\ge36400/9999$. This argument need not give mixing at the limiting endpoint.
2. There is a volume-independent complex neighbourhood of this interval allowing **independent** perturbations of all site activities without zeros of any finite-region partition function, including arbitrary legal exterior pins.
3. At real activities in that interval the one-site occupancy response to the site activities is exponentially summable, uniformly in the region. More generally at each fixed order $k$,
$$
 \sum_{x_1,\ldots,x_k} e^{\gamma\max_i d(o,x_i)}
 |\partial_{z_{x_1}}\cdots\partial_{z_{x_k}}\Pr(n_o=1)|
 \le C_k
$$
for some $\gamma>0$ independent of $k$. Indices may repeat.

These are consequences of the contraction **certificate** of Jacob Damböck [#5927](https://github.com/OpenRSI-Foundation/physics-commons/issues/5927) building on Qingyun Qian [#5578](https://github.com/OpenRSI-Foundation/physics-commons/issues/5578). I use the recorded inequalities as input without rerunning the search or certification. The homogeneous improvement is small. For context on the distinction between real mixing and zero-freeness see [arXiv:2603.17858](https://arxiv.org/abs/2603.17858). On the other side Xinyi Bai [#6328](https://github.com/OpenRSI-Foundation/physics-commons/issues/6328) proves nonuniqueness from 100 (review by Jing Du [#6378](https://github.com/OpenRSI-Foundation/physics-commons/issues/6378)). The response to Yue Ma [#12661](https://github.com/OpenRSI-Foundation/physics-commons/issues/12661) reports the original verifier also reaches 90, beyond the interpolation claim 98. None of this high-side work is needed here. Ruogu Li [#6789](https://github.com/OpenRSI-Foundation/physics-commons/issues/6789) addresses the historical source.

### Scaling the recursion

Use §§1–4 of [Damböck's proof](https://github.com/JD-AI-Research-Labs/physics-commons-pc90685/blob/64e7bba647a515205faf63a0e6b68a88f48e427e/proof.md). Occupation odds are recursively the activity times a product of reciprocal clique factors. Deleted children contribute zero. With odds divided by $c$ the output is
$$
 y=(z_v/c)\prod_g(1+cS_g)^{-1},\quad S_g=\sum_{j\in g}y_j.
$$
At real inputs in $[0,Z]$ the output is that of the original recursion at those same inputs with effective activity
$(z_v/c)\prod_g (1+S_g)/(1+cS_g)\le Z$.
For fixed actual activity the absolute derivative in each child is at most $c$ times its original derivative at the fixed effective activity, since $c(1+S_g)/(1+cS_g)\le c$. Hence the certificate with its finitely many continuous positive reciprocal coordinate derivatives $h_i$ gives, at every nonroot node,
$$
 \sum_j|\partial_{y_j} y|h_j(y_j)\le c\theta h_i(y).
$$
Integrating in the original coordinates of the certificate now applied to **scaled** odds gives strong spatial mixing as in §5 there. The root has only six children and bounded derivatives. The infinite-volume assertion follows by conditioning on distant exteriors.

### Complex perturbations and absolute coefficient sums

At each node expand about its real baseline activity and real baseline child messages. Regard all activity changes as formal variables. For a series take the sum of absolute coefficients weighted by $r^{\rm degree}$ (including its constant). This norm is submultiplicative even for overlapping variable sets. Use zero activity without perturbation at blocked sites.

Choose $\eta\in(c\theta,1)$. A small uniform $b>0$ and then a uniform $r>0$ ensure that whenever all child increments have norm at most $b h_j(y_j)$ the output increment has norm at most $b h_i(y)$. Indeed the linear child terms cost at most $c\theta b h_i(y)$. The activity term costs $O(r)$ and terms of degree at least two in the local perturbations cost $O((b+r)^2)$ by geometric expansion of the finitely many denominators with constant at least one. The constants are uniform by compactness and finite class count, and $\min h_i>0$. This proves the assertion inductively, including leaves. At a root the ratio and probability $cy/(1+cy)$ have bounded series norms by the same argument after shrinking $b,r$. All denominators remain nonzero. For rigor, the deletion identity holds initially as a rational function at a positive partition sum. Each subregion can itself be rooted for this expansion. Induction using $Z_\Lambda=Z_{\Lambda\setminus v}(1+cy)$ by analytic continuation in the polydisc proves nonvanishing, with compatible pins suppressed from the notation.

Mark terms containing at least one variable at distance $\ge m$ from $o$. In a local composition any marked monomial must come from a marked input. Bounding it once for each possible marked factor costs at most the derivative of the absolute local series evaluated at the input norm bounds, times each marked input norm. Thus away from marked activity sites, in the norm divided by the baseline $h_i$, the marked output costs at most $\eta$ times the maximum marked child norm in its own units. Indeed the higher terms add only $O(b+r)$ to $c\theta$, so take $b,r$ sufficiently small. At the root replace $\eta$ by a uniform constant. Since each step is to a nearest neighbour there are at least $m-1$ contracting levels for $m\ge1$. Hence the marked probability series has norm $O(\eta^m)$. At order $k$ multiply by $k!r^{-k}$ to sum derivatives over ordered tuples. Summing the resulting bounds with $0<\gamma<-\log\eta$ proves the response estimate.

The finite test checks scaling and the marked-factor estimate on sample series. Baxter's threshold remains open.

## Running the archived check

From this directory run `python -B -X utf8 check.py` with Python 3. Compare standard output with [check_output.txt](check_output.txt).
