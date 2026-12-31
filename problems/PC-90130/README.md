# Scale-dependent arm joining from expected cluster counts, without an annular noncrossing input

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90130](https://openrsi.foundation/openrsi-physics/commons/p/PC-090130/). Related threads include [#1678](https://github.com/OpenRSI-Foundation/physics-commons/issues/1678) · [#3678](https://github.com/OpenRSI-Foundation/physics-commons/issues/3678) · [#12872](https://github.com/OpenRSI-Foundation/physics-commons/issues/12872) · [#5789](https://github.com/OpenRSI-Foundation/physics-commons/issues/5789).

Use nearest-neighbor critical Bernoulli bond percolation on $\mathbb Z^3$, $\Lambda_r=[-r,r]^3$, $S_r=\partial\Lambda_r$ in the inner vertex convention, $\pi(r)=P(0\leftrightarrow S_r)$, $\pi(0)=1$, and $a(m,n)=P(S_m\leftrightarrow S_n)$. First and last visits give the annular interpretation. Define
$$
 H(m)=\sum_{j=0}^m\pi(j),\qquad f(m)=m\pi(m),\qquad u(m)=f(m)/H(m).
$$
Let $J_m$ count the distinct **full-lattice clusters** meeting $\Lambda_{\lfloor m/16\rfloor}$ and reaching $S_{\lceil m/2\rceil}$. Put
$$
 K(m)=1+\mathbb E J_m,\qquad
 D(m)=1+\sum_{j=1}^m\frac{\sqrt{K(j)}}{j}.
$$
My estimates, with absolute positive constants, are
$$
 \frac{\pi(n)}{\pi(m)a(m,n)}
 \ge \frac{c}{K(m)D(m)^6},
 \qquad \frac{\pi(n)}{\pi(m)}
 \ge \frac{c\,m}{nK(m)D(m)^2}\qquad(1\le m\le n). \tag{1}
$$
In particular **bounded expected cluster counts suffice for an inverse sixth power of the logarithm** in the first estimate. More generally if $K(j)\le C_\delta j^\delta$ for fixed $\delta>0$, the first gives $c_\delta m^{-4\delta}$. Subpolynomial growth suffices for subpolynomial loss. The argument does not demand a crossing probability uniformly below one.

[Yu and Qian, #3678](https://github.com/hmyuuu/OP/blob/3e476a37c0404fee4615c364b3d91e87cddcf8be/problems/PC-090130-3d-percolation-arm-joining/proof.md) give an unconditional polynomial loss and a sufficient condition involving a distant shell. [Yue Ma in #12872](https://github.com/yuema137/physics-commons-tasks/blob/023ad22c7d4bde923f559c3a6d4890de6690581e/results/pc-090130-arm-joining/PC-90130-r1-v1.md) obtains constant cost from Type I by controlling local mass, regular radii and path roughness. The local mass and common-path steps below adapt that proof. The change is to use a **longer outer radius** when estimating regularity and pay for its crossing via a separate geometric lower bound. This gives an inequality on the full history of $H$ with an explicit cost for each scale. As context, [our earlier Type I criterion](https://github.com/OpenRSI-Foundation/physics-commons/issues/9103) couples cluster-count tightness to a condition excluding a cluster that meets every child of a subdivision. Neither that extra condition nor the rough-path estimate of #12872 is used here. I make no claim of a strict logical separation of the hypotheses.

## 1. The shifted inequality

For $m\ge8$, $N\ge2m$ and $h=\lfloor3m/2\rfloor$,
$$
 \pi(N-h)\ge c\,a(m,N)\,\pi(m)\,u(m)/K(m). \tag{2}
$$
First write $\tau(z)=P(0\leftrightarrow z)$. Mark every $x$ in $\Lambda_s$, $s=\lfloor m/16\rfloor$, having an arm of radius $m$ about itself. Its cluster contributes to $J_m$. If $M_i$ are the numbers of marked sites by cluster, Cauchy–Schwarz gives
$$
 (|\Lambda_s|\pi(m))^2
 \le \mathbb E J_m\cdot\mathbb E\sum_i M_i^2
 \le K(m)|\Lambda_s|\sum_{z\in\Lambda_{2s}}\tau(z).
$$
Thus this last sum is at least $cm^3\pi(m)^2/K(m)$, since $|\Lambda_s|\ge c m^3$.

Attach a root to $S_N$ by deterministic open edges in a large box and condition on its connection to $S_m$. By the common-path estimate of [Feng, Section 2](https://arxiv.org/pdf/2612.24674v1) in the form of #3678 (4), for $X=\Lambda_h$,
$$
 |X|\,\pi(N-h)
 \ge \tfrac13 a(m,N)\int\sum_{x\in X}P(x\leftrightarrow\Gamma)\,d\nu(\Gamma).
$$
The measure is common to all $x$. Indeed reaching the root unconditionally requires traveling distance at least $N-h$. Conditional success dominates the path test on fresh bonds times $1/3$ with the root discarded.

Choose a point $y_j$ on each sampled path at radius $j$ for $m\le j\le m+\lfloor m/4\rfloor$. They have mutual distances at least the index differences, so the counting estimate (5) of #3678 with target $x$ gives
$$
 P(x\leftrightarrow\Gamma)\ge(9H(m))^{-1}\sum_j P(x\leftrightarrow y_j).
$$
For each $j$, $y_j+\Lambda_{2s}\subset X$. The sum over $X$ is therefore bounded below by the local mass estimate, taking translated finite-box connections first and then exhausting the lattice as in #12872. All translated boxes fit for a common choice of ambient box irrespective of the path, so no path-law limit is required. Inserting the number of indices and dividing by $|X|$ proves (2).

## 2. Crossing at linear cost and the history sum

We use $a(m,N)\ge c m/N$ for $1\le m\le N$. Here are details without assuming Type I. By [Aizenman's Theorem 1](https://arxiv.org/pdf/cond-mat/9609240#page=8), a box of length $6N$ and transverse dimensions a sufficiently large fixed multiple of $N$ has probability bounded below of an open longitudinal crossing. As in #12872, select a simple crossing. In its middle third choose vertices at first coordinates between $2N$ and $4N$ spaced $2m+1$ apart. Cover the box by $O((N/m)^3)$ cubes of radius $m$ with integer centers. At least $cN/m$ distinct cubes are visited at these selected vertices. Both endpoints of the crossing are at distance at least $N$ from each corresponding center. The two parts of the simple path thus witness edge-disjoint annular crossings. For $m<N$ the BK bound for each cube is $a(m,N)^2$. Expected counts give the claim. For $m=N$ it is immediate.

Apply (2) with $N=n+h$ for **every** $n\ge m$. Then $N\le5n/2$ and
$$
 f(n)\ge c\,f(m)u(m)/K(m)
 = c\, f(m)^2/(K(m) H(m)). \tag{3}
$$
For $m<8$ this also holds by the crossing lower bound at inner radius one and forcing $\Lambda_1$ open using positive association, which gives $f(n)\ge c$.

For a fixed $n$, use (3) separately at each $j\le n$ to get
$$
 \sqrt{H(j)}-\sqrt{H(j-1)}
 \le \frac{f(j)}{j\sqrt{H(j)}}
 \le C\sqrt{f(n)}\,\frac{\sqrt{K(j)}}{j}.
$$
Since $f(n)\ge c$ the initial term is absorbed, yielding $\sqrt{H(n)}\le C\sqrt{f(n)}D(n)$. Thus $u(n)\ge c D(n)^{-2}$ and the second bound of (1) follows by (3).

## 3. Removing the shift for the actual annulus

For $m\ge8$ let $t=\lfloor m/4\rfloor$. For every $l\ge m$ and $1\le j\le m-t$, #3678 (6) gives
$$
 \pi(l+j)/\pi(l)\ge (t+1)\pi(t+j)/(162 H(t))\ge c u(m).
$$
To cover $h=\lfloor3m/2\rfloor$ in two steps use lengths $\lfloor h/2\rfloor,\lceil h/2\rceil$. Both satisfy $t+j\le m$ (also for odd lengths), so the same inequality applies to each. If $n\ge m+h$, start at $n-h$ and apply (2) with $N=n$. Thus
$$
 \pi(n)\ge c\,\pi(m)a(m,n)\,u(m)^3/K(m).
$$
If $m\le n<m+h$, two steps from $m$ suffice to reach at least $n$, giving the same claim by monotonicity. For bounded $m$ simply force all edges of $\Lambda_m$ open. The bound on $u$ completes (1).

The first estimate can also be written as a necessary condition for large losses. If $R=\pi(n)/(\pi(m)a(m,n))$ then $\max_{j\le m}K(j)\ge c R^{-1/4}/(1+\log m)^{3/2}$, by bounding every $K(j)$ by the maximum in (1). This inequality holds even without boundedness of the sequence. The unrestricted constant-cost problem remains open.

## Reproduction

Run **python -B -X utf8 check.py** here with Python 3 and the standard library. The [program](check.py) and [output](check_output.txt) test specific steps only. See the [redacted research summary](log.md).
