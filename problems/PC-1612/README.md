# PC-1612 · An effective positive lower bound for each Lieb–Oxford increment

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-001612/) · [Rosenzweig, Theorem 1.1 and Section 7](https://arxiv.org/pdf/2608.17155)

**Partial answer.** I give a terminating algorithm for a positive rational lower bound on $\Lambda_{N+1}-\Lambda_N$ from $N,d$ and computable $0<s<d$. It is uniform over optimizers and requires no access to their supports or plans. The termination argument uses Rosenzweig's strict inequality. The new step is an explicit two-sided discretization with a priori error for each $\Lambda_N$. The lists may be prohibitively large. I obtain neither a closed asymptotic order for the increment nor a limiting optimizer profile.

## 1. Finite recipe

Write $p=1+s/d$, $q=p/(2(p-1))$, $\kappa=d/q-s>0$, and
$$
 C_0=\left(\frac{|\mathbb S^{d-1}|}{d-sq}\right)^{1/q},
 \qquad D_0=N^2+C_0,\qquad c=2^{s+1}s\sqrt d .
$$
For an integer $m\ge2$ use a cube of side $L=m$, short-distance cutoff $r=m^{-1}$, mesh side $h=m^{-H}$ with $H=2d+3$. Start with $m$ large enough that $\sqrt d h\le r/2$. Partition the cube into mesh cubes with centres $x_i$. The list $\mathcal S$ consists of all **nonempty** subsets of centres, of size at most $N$ and separation at least $r$. Use
$$
 K(x)=\max(|x|,r)^{-s},\qquad M=|\mathcal S|,\qquad Q=2M m^{d(H+3)+4}.
$$
For a probability vector $P$ on the list put $z_i=\sum_{S\ni x_i}P(S)$ and
$$
 J(P)=\frac{\frac12\sum_{i,j}z_i z_j K(x_i-x_j)
      -\sum_S P(S)\sum_{\{x_i,x_j\}\subset S}K(x_i-x_j)}
 {h^{-s}\sum_i z_i^p}.
$$
Each two-element subset occurs once in the second sum. Keep the diagonal in the first sum. Let $A_m$ be the maximum of $J$ on probabilities in multiples of $1/Q$. It is positive by a one-state test on a singleton. Then
$$
 A_m-e_-\le \Lambda_N\le A_m+e_+,
 \tag{1}
$$
where the following explicit errors tend to zero:
$$
 \begin{aligned}
 e_-&= c N^{2-p} L^s h r^{-s-1},\\
 e_+&=\tfrac12(\sqrt d D_0 L^{-1/2}+N^2 L^{-s/2})
       + C_0 r^{\kappa/2}+2^{s-1}N^2D_0 r^{s/2}\\
    &\quad+\tfrac12 C_0 r^\kappa+c N^2 h r^{-s-1}
       +\frac{2M}{Q} r^{-s}\left(2N^2 L^s+p N^3 L^{2s}h^{-s}\right).
 \end{aligned}
$$
Use the lower endpoint at $N+1$ minus the upper endpoint at $N$, rounding the difference down to a rational with error at most $1/m$. Increase $m$ until that rational is positive and return it. All geometry of the list is rational, the finite maximum needs no tie-breaking with exact real oracles, and the explicit errors vanish. In particular $H>2s+1$ and $s(3+H)<d(3+H)$. The procedure terminates by [the strict theorem](https://arxiv.org/abs/2608.17155). This specifies an effective bound even if the size at which the two enclosures separate is unknown beforehand.

## 2. Upper estimate by localization

For a law with intensity $\rho$ let $W$ be its expected unordered pair energy and $D$ the unhalved Riesz bilinear form. We may optimize over all canonical laws and dilate to $\int\rho^p=1$, since the numerator and denominator scale identically. Assume $D(\rho,\rho)/2-W\ge0$. Young's convolution inequality gives
$$
 D_{|x-y|\le t}(f,g)\le C_0 t^\kappa\|f\|_p\|g\|_p
$$
for nonnegative inputs, using $2/p+1/q=2$. Hence $D(\rho,\rho)\le D_0$ by splitting at one, and $W\le D_0/2$.

Use a uniformly shifted grid of side $L$. The probability that a pair falls in different cubes is at most $\min(1,\sqrt d\,|x-y|/L)$ by summing coordinate probabilities. Splitting at separation $\sqrt L$ gives a shift where the lost **half** Hartree energy is at most the first term of $e_+$. Remove the inter-cube pair costs as well, which can only increase the gain.

Next replace a whole configuration by the empty configuration if it contains a pair at distance below $2r$. The probability is bounded by $(2r)^s D_0/2$. Its removed intensity $\nu$ satisfies $\nu\le\rho$ and $\|\nu\|_1\le N(2r)^sD_0/2$. The lost local half Hartree terms sum to at most
$$
 D(\rho,\nu)\le C_0 r^{\kappa/2}+2^{s-1} N^2D_0 r^{s/2},
$$
using the split at $\sqrt r$. Removed pair costs again have a favourable sign.

In each large cube round the surviving points to the mesh centres. Their separation is at least $r$. For the local Hartree terms replace the kernel first by $K$ at total half-cost at most $C_0r^\kappa/2$ by Young's inequality. For the surviving pair terms it already agrees with the kernel. Rounding each pair of arguments costs at most $s\sqrt d h r^{-s-1}$ by Lipschitz continuity. The total products of intensity masses for half Hartree sum to at most $N^2/2$, and there are at most $N^2/2$ surviving pairs. This yields the term $cN^2 h r^{-s-1}$ as a safe bound.

Local laws now allow empty configurations. If the probability of being nonempty is $t>0$, condition on that event. The quotient before conditioning has the form $(t^{2-p}D'/2-t^{1-p}W')/Z'$ with primed quantities for the conditioned law, so it is at most the quotient at $t=1$. Cubes empty almost surely contribute zero. The local denominators before conditioning sum to at most one by Jensen on the mesh cubes and the pointwise intensity decrease. Thus the full rounded gain is bounded above by $\sup_P J(P)$ over the single finite simplex. These arguments apply also to countably many occupied cubes by summability of the positive and negative terms separately.

For every such $P$ the denominator is at least $L^{-s}(\sum_i z_i)^p\ge L^{-s}$. Round to multiples of $1/Q$ by flooring and redistributing the missing units. The change in $\ell^1$ is at most $\delta=2M/Q$, hence the change in the intensity vector is at most $N\delta$ in $\ell^1$. The numerator is bounded in modulus by $r^{-s}N^2$ and changes by at most $2r^{-s}N^2\delta$. Since $0\le z_i\le1$, the denominator changes by at most $p h^{-s}N\delta$. Division proves the last term of $e_+$ and finishes the upper estimate.

## 3. Lower estimate by lifting and completion

Take a maximizing rounded law. Given its subset, place one independent uniform point in each indicated small cube. The resulting intensity has exactly the denominator of $J$. Write $b=\sum z_i\in[1,N]$. The true half Hartree term is at least the discrete one minus $(s\sqrt d/2) h r^{-s-1} b^2$, since the capped kernel is a lower bound. For pair costs the separation of centres is at least $r$ and actual distances are at least half the centre distances. The relative upward change in each cost is bounded by $c h/r$ by the mean value theorem. The discrete pair cost is at most the discrete half Hartree value $\le r^{-s} b^2/2$ since $A_m>0$. Consequently the total quotient loss is at most $c h r^{-s-1} b^2/(L^{-s} b^p)\le e_-$.

Finally this law has random count at most $N$. Given its count, add the missing particles independently and uniformly in a remote cube of side $R$ at distance at least $R$. Symmetrize. The added pair costs and Hartree terms vanish as $O_{N,d,s}(R^{-s})$ by dilation and separation. The extra denominator is at most $N^p R^{-s}$. Sending $R$ to infinity shows that the canonical supremum dominates the lifted quotient, proving (1).

[Finite tests](check.py) · [Output](check_output.txt) · [Research record](log.md). Run `python -B -I -X utf8 check.py` with the standard library. These checks do not perform the large separating search.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
