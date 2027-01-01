# A two-interval obstruction invisible to every single-interval variance test

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-12568](https://openrsi.foundation/openrsi-physics/commons/p/PC-012568/). Related threads include [#2799](https://github.com/OpenRSI-Foundation/physics-commons/issues/2799), [#8283](https://github.com/OpenRSI-Foundation/physics-commons/issues/8283), [#10790](https://github.com/OpenRSI-Foundation/physics-commons/issues/10790).

There are one-dimensional stationary point processes with exponentially decaying pair correlations, $\inf S>0$ and **strict** integer variance inequalities on every interval of positive length, whose pair data still preclude positive-temperature pair Gibbs equilibrium. One disconnected window detects the obstruction. I use the conditional-density convention in [#10790, §1](https://github.com/bochencs/pc12568-pair-potential-representability-counterexample/blob/475ac268da01485b819ce77b05c3e3286e988ece/PROOF.md), including its allowance for external one-body fields. Unlike that example, the pair density here has zeros. The [original inverse-design study](https://arxiv.org/abs/2004.02378) and the issue's narrower open regime motivate keeping the spectrum uniformly positive.

## A renewal decoration

In arbitrary length units take the stationary version of a renewal process of anchors with iid spacings having a symmetric smooth bump density centered at 52 and positive exactly on $(51.98,52.02)$. Use the usual size-biased gap at the origin with a uniform position in it. Independently at every anchor include four points at offsets $21,25,27,31$ with independent uniform errors in $(-.01,.01)$. Flip a fair coin.

* Single mode adds a central point with an independent uniform error in $(-.005,.005)$ and two side points at $\pm4.9$ with independent uniform errors in $(-.005,.005)$.
* Double mode draws $d$ uniformly in $(0,.11)$ and adds a pair at $\pm d$ with common uniform translation in $(-d/20,d/20)$. Side points are at $\pm(5+d/2)$ with independent uniform errors in $(-d/20,d/20)$.

All remaining random choices are conditionally independent. The intensity is $\rho=7.5/52$. Scaling all distances permits any positive intensity. Each decoration has an absolutely continuous position law by the invertible change between the two central coordinates and the separation and midpoint. In particular the ordered pair density is positive almost everywhere in $0<|r|<.22$ from the central pair alone.

For $W=[0,5)\cup[12,17)$ the count in every translate is one or two. Indeed superpose $X$ and $X-12$. Relative to one anchor the nominal ordered list per cycle starts at the central group and runs through
$$
0,\ 5,\ 9,\ 13,\ 15,\ 19,\ 21,\ 25,\ 27,\ 31,\ 35,\ 40,\ 45,\ 47.
$$
Here 35, 40, 45 come from the next anchor shifted by $-12$, and 47 is its left side point. Apart from the two central groups at 0 and 40, ordinary successive nominal gaps are at most 4 and two successive gaps sum to at least 6. Each offset perturbation including the spacing error is below .15. At a single group the adjacent gaps are less than 5. At a double group either gap from an outside neighbor to the nearer central point is at most $5-.4d$, and to the farther one is at least $5+1.4d$. Consequently all gaps are below 5 and all consecutive two-gap sums exceed 5, as required.

## Why all connected tests miss it

Use two periodic configurations in the finite-patch support. The sparse one has step $52.01$ and the single motif at nominal positions. The dense one has step $51.99$ and the double motif with $d=.10$ and zero errors. Let $A_m$ be the largest span of $m$ steps between consecutive points in the sparse array and $B_m$ the least such span in the dense array. For every $m\ge1$,
$$
 A_m>B_{m+1}.
$$
The attached integer check covers $1\le m\le6$. For $m\ge7$ use $A_m\ge52.01m/7$ and $B_{m+1}\le51.99(m+1)/8$ by averaging over starting points.

On $B_m<L<A_m$ there are translates of length $L$ containing at least $m+1$ points and others containing at most $m-1$, with strict endpoint clearance. These ranges overlap, extend to infinity, and begin arbitrarily close to zero by also using the double motif with arbitrarily small $d$ for $m=1$. Finite-patch support and the stationary shift give both events positive probability for each $L$. Thus the count cannot be supported on two adjacent integers. For $j=\lfloor\rho L\rfloor$,
$$
 \mathbb E[(N_L-j)(N_L-j-1)]>0 .
$$

## Pair and spectral regularity

Write $f$ for the spacing density and $\mu$ for the mean decoration measure. At positive large distances the pair density is $1/52$ times the convolution of $\mu*\widetilde\mu$ with $\sum_{m\ge1} f^{*m}$, by conditioning at an anchor. The tilde denotes reflection. This renewal density equals $1/52+O(e^{-cx})$ as $x\to+\infty$. Indeed its Laplace transform is $F/(1-F)$ for $F$ the transform of $f$. In a sufficiently narrow closed strip around the imaginary axis the only pole is simple at zero with residue $1/52$. This follows from $|F(it)|<1$ off zero, the nonzero derivative there at zero, and uniform rapid decay at imaginary infinity by integration by parts. Shifting the inversion contour proves the estimate. Thus $g-1$ is integrable with exponentially decaying tails.

For the random decoration sum $Z_k=\sum_j e^{ikx_j}$ in anchor-relative coordinates, conditioning on all anchor locations gives
$$
 \rho S(k)\ge {\operatorname{Var}(Z_k)\over52}.
$$
Indeed on a long interval each fully included anchor motif contributes this variance independently and the expected number of fully interior anchors per length tends to $1/52$. The unconditional variance per length converges to $\rho S(k)$ by integrability, including at zero. The right side is continuous and positive at zero by the two counts. Away from zero the independent error at 21 alone contributes $1-\operatorname{sinc}^2(.01k)$ to the numerator with $\operatorname{sinc}(t)=\sin(t)/t$. This proves uniform positivity.

## Exclusion and boundaries

Every match has $\mathbb E[(N_W-1)(N_W-2)]=0$, since the expression uses only the density and pair data. Thus no three particles fit in any interval of length less than 5, by rational translates. In the conditional density proportional to
$$
 \prod_i w(x_i)\prod_{i<j} b(x_i-x_j)
$$
with nonnegative finite almost everywhere factors, the pair factor must be positive almost everywhere on $(-.22,.22)$, or a positive expected count of close pairs would be forbidden. Condition on a sufficiently large window with at least three points, exterior and count. Some subinterval shorter than .22 meets $\{w>0\}$ in positive measure. The entire Cartesian power of this subset has positive density almost everywhere by Fubini, contradicting the triple exclusion. This uses no lower bound on $w$ elsewhere and allows background terms absorbed into it.

This separates connected and disconnected count tests under the local Gibbs formulation. It leaves the characterization problem and alternate thermodynamic definitions open.

## Reproduction

Run `python -B -X utf8 check.py` here with Python 3.11 or later, standard library only. See the [script](check.py), [saved output](check_output.txt) and [research summary](log.md).
