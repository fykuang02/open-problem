# PC-12913 · Every subsequential passage-time law has a density and the same small-time exponent

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012913/) · [Chatterjee and Dey, Theorem 1.6 and Section 7](https://arxiv.org/pdf/1309.5757) · [Product-measure BK inequality recalled by van den Berg and Jonasson](https://arxiv.org/abs/1105.3862)

**Partial result.** Write $\sigma=\alpha-2d\in(0,1)$ and $D=\|x\|_\infty$ for $x\ne0$. The family $T(0,x)/D^\sigma$ is tight, with densities bounded uniformly on every bounded interval. Moreover for $1\le t\le D^\sigma$,
$$
 c(t/D^\sigma)^{\alpha/\sigma}\le \Pr(T(0,x)\le t)
 \le C(t/D^\sigma)^{\alpha/\sigma}.
$$
Consequently for each fixed direction in the question there are subsequential limits, **all absolutely continuous and nondegenerate**, with distribution functions comparable to $s^{\alpha/\sigma}$ at small $s>0$. This settles nondegeneracy conditional on convergence. I do not prove that different subsequences have the same limit.

All constants below may depend on $d,\alpha$. Use sup distances for geometry only, with the original $\ell_1$ rates. Section 7 of the source already gives a strong upper tail for the time. The main steps here concern fast travel and regularity of the law.

## 1. Witnesses and fast crossings

Only simple paths need be considered. The expected count of simple paths starting at zero of time at most $t$ is at most $e^{\Lambda t}$, where $\Lambda=\sum_{x\ne0}\|x\|_1^{-\alpha}$. Indeed the joint density for a path of $j$ distinct edges is at most the product of rates, the time simplex has volume $t^j/j!$, and the sum of rate products is at most $\Lambda^j$. Thus geodesics exist almost surely and $g(t)=\sum_x\Pr(T(0,x)\le t)$ is finite.

We use the BK inequality for increasing events witnessed by disjoint sets of edges. For clarity, generate each time as $-\log U$ divided by its rate, with $U$ uniform from independent bits. Smaller times are increasing events in the bits. Truncate to finite boxes and finitely many bits from below for $U$ and apply the binary product inequality. Distinct-edge witnesses use disjoint bits. Taking increasing limits is valid since each fixed nonempty path has a continuous cost distribution and there are countably many paths. More than two witnesses follow by iteration.

Let $Q(t,R)$ be the supremum over centers in real space of the probability that a path inside a sup ball of radius $3R$ has displacement at least $R$ and cost at most $t$. Then
$$
 Q(t,R)\le C t/R^\sigma.
$$
Here is a scale induction proving this claim. Take an integer $M\ge2$ and $r=R/(4M)$. For $R\ge1$ the probability of any edge in the ball of sup length greater than $r$ costing at most $t$ is at most $C_M t R^{2d-\alpha}$ by counting pairs. Without such edges, take a simple crossing and mark successive first displacements at least $r$ from the previous mark. Each completed piece moves at most $2r$, so there are at least $2M$ pieces. Of the first $2M$, at least $M$ cost at most $t/M$ each.

Round the start of each piece to a grid of spacing $r$. Each piece lies in the sup ball of radius $3r$ about its rounded start, and successive centers have at most $7^d$ choices given the preceding one. The first has at most $C_d M^d$ choices, or just one when the path starts at a fixed point. A union bound over these lists and the choices of $M$ cheap pieces, using BK for their edge-disjoint witnesses, gives
$$
 Q(t,R)\le C_M\delta+C_d M^d [C_d Q(t/M,r)]^M,\qquad \delta=t/R^\sigma .
$$
Fix $M$ so large that $(4M)^\sigma/M<1$. For $R<1$ any path counted must use a nonzero edge in a ball with boundedly many vertices, giving $Q\le C\delta$. For larger $R$ the smaller-scale ratio is at most $\delta$. Choose $A$ at least twice the initial and first-term constants, and then $\delta_0>0$ so small that $C_d M^d(C_d A\delta)^M\le A\delta/2$ for $\delta\le\delta_0$. Induction on successive factors $4M$ in $R$ gives $Q\le A\delta$ there. For $\delta>\delta_0$ use the trivial bound one. This fixes the crossing constant independently of any **subsequent** choice of $M$.

The fixed-start argument also yields, for every $M\ge2$,
$$
 \Pr(\text{some path from zero reaches distance }R
 \text{ by }t\text{ using only steps }\le R/(4M))
 \le [C(t/R^\sigma) M^{\sigma-1}]^M. \tag{1}
$$
Here reaching means attaining or exceeding $R$. Stop on first exit. The grid counting constant inside the power is independent of $M$ because the initial center is fixed. If $r<1$ the event is empty.

## 2. Point probabilities and expected volume

Put $p_t(x)=\Pr(T(0,x)\le t)$. Fix $M>\alpha/\sigma$. For a path to $x$ with some step longer than $D/(4M)$, split at that edge. For each ordered pair of endpoints $y,z$ the probability is bounded by
$$
 C_M t D^{-\alpha}p_t(y)p_t(x-z)
$$
using the edge probability and disjoint witnesses for the two remaining parts. Summing and applying (1) to paths without that step gives
$$
 p_t(x)\le C_M (t/D^\sigma)^M+C_M t D^{-\alpha}g(t)^2 .
$$
For $t\ge1$ sum outside radius $R\ge t^{1/\sigma}$ and count the interior trivially. Since $M\sigma>d$ this gives
$$
 g(t)\le C R^d+C t R^{-d-\sigma}g(t)^2.
$$
Take $R=\max(t^{1/\sigma},(2Ct g(t))^{1/(d+\sigma)})$ with the second-term constant. Absorb $g(t)/2$. Either choice in the maximum yields $g(t)\le C' t^{d/\sigma}$. Substituting back and using $1+2d/\sigma=\alpha/\sigma$ proves the upper bound.

## 3. Matching lower tail

Here is a self-contained mean bound with an edge-length restriction. For pairs at distance $D$, the expected time using only steps of sup length at most $2D$ is at most $C_0D^\sigma$. Fix $b<1/8$ so that $2b^\sigma<1$. Choose the cheapest edge between the two endpoint balls of radius $bD$. It costs at most $C_b D^\sigma$ in expectation since the balls give at least $c_bD^{2d}$ pairs. Conditional on this choice, join the selected ends to the targets by the induction hypothesis at smaller distances, using steps of length at most $2bD$. These edge variables were not examined when selecting the connector, whose candidates all have length at least $(1-2b)D$. Thus the mean is at most $(C_b+2b^\sigma C_0)D^\sigma$. Take $C_0$ sufficiently large, with zero cost for equal sites. This also proves tightness by Markov's inequality.

For the lower probability estimate instead use endpoint radii $b' t^{1/\sigma}$ with $b'<1/8$ so small that $2C_0(b')^\sigma\le1/4$. The minimum connector has rate at least $c t^{2d/\sigma}D^{-\alpha}$ for $t\ge1$. With probability at least $c'(t/D^\sigma)^{\alpha/\sigma}$ it costs at most $t/2$. Conditional on the choice and cost, the other two parts together have expected cost at most $t/4$ by the restricted induction. This proves the lower bound with another constant.

## 4. Uniform local density bound

Fix $S\ge1$ and $t=SD^\sigma$. Consider an interval of **unscaled** times of width $w$ in $[0,t]$. For a geodesic using the oriented edge $y,z$, condition on all times except this edge's. The minimum cost among simple paths using that oriented edge is the edge time plus a fixed offset (possibly infinite). Thus the interval costs probability at most $w\|y-z\|_1^{-\alpha}$, times the probability of any necessary witnesses off the edge. For a geodesic all of whose steps have length at most $k$, these witnesses include paths from $0$ to $y$ and from $x$ to $z$ of cost at most $t$ and step lengths at most $k$, edge-disjoint and avoiding the selected edge. Hence their probability is bounded by the product of the corresponding restricted probabilities $p_t^{(k)}(y)p_t^{(k)}(x-z)$ by BK.

For a longest step of length above $D/4$, summing gives $Cw D^{-\alpha}g(t)^2\le C_S w/D^\sigma$. For the rest classify longest steps in $(k/2,k]$ with $k=D/2^j$, $j\ge2$. At least one of $y,x-z$ has sup norm at least $D/3$. For all sufficiently large $j$, take $M_j=\lfloor 2^j/12\rfloor$ in (1) with $R=D/3$. Here $k=D/2^j\le R/(4M_j)$, so the restriction used in (1) includes every path being counted. Then for such distant arguments $v$,
$$
 p_t^{(k)}(v)\le b_j=\min(1,[C_S M_j^{\sigma-1}]^{M_j}).
$$
For smaller $j$ set $b_j=1$. Interpolation with $p_t(v)$ shows that the restricted sum over distant arguments is at most
$$
 b_j^{1/2}\sum_v p_t(v)^{1/2}\le C_S b_j^{1/2}D^d,
$$
using Section 2 and $\alpha/2>d$ for the summable tail beyond $t^{1/\sigma}$. The unrestricted sum is at most $C_S D^d$. Hence this class contributes at most $C_S (w/D^\sigma) 2^{j\alpha}\sqrt{b_j}$. The series converges, proving an interval bound $C_S w/D^\sigma$.

After rescaling, every weak limit inherits the bound on open intervals, hence has a locally bounded density. The small-time estimates pass to each limit by continuity. For $x=\lfloor n v\rfloor$ with $v\ne0$ fixed, $D/n\to\|v\|_\infty>0$, so the conclusions also hold for the normalization in the question.

Run `python -I -B -X utf8 check.py` for checks of the induction exponents and a small finite-graph test of the conditioning argument. These tests do not establish convergence.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
