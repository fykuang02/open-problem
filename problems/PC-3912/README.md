# A logarithmic persistence scale for predicting the first irreversible cluster from local shear

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-3912](https://openrsi.foundation/openrsi-physics/commons/p/PC-003912/).

## A threshold model with fixed spatial correlations

Tile a two-dimensional sample by $N$ susceptible zones of equal area, with disjoint candidate cluster footprints. Assume that the spatial dependence graph has uniformly bounded degree as $N$ grows, as on a grid with fixed spacing and a fixed dependence radius. In a given loading trial the first irreversible cluster is nucleated by the zone with largest integrated excess
$$
 T^{-1}\int_0^T X_i(s)\,ds - A_i.
$$
This prescription represents a common response window followed by an increase of a uniform scalar load to first instability. Take independent preparation barriers $A_i$ uniform on $[0,1]$, independent of the drive. The smooth-in-space coarse shear scores are modeled on the zone grid by stationary centered Gaussian processes with covariance
$$
 E X_i(s) X_j(t)=C_{ij} e^{-|s-t|/\tau},\qquad C_{ii}=1.
$$
Assume a fixed finite dependence range and $|C_{ij}|\le r<1$ for $i\ne j$. The predicted cluster maximizes the frozen score $X_i(0)-A_i$. For these footprints, normalized intersection area is the indicator that the two maximizers agree.

Set $x=T/\tau$ and assume $0\le x\le C$ for an arbitrary finite constant (including frozen $x=0$). If $x\log N\to\ell\in[0,\infty]$, the expected overlap tends to $p(2\ell/3)$, where $p(0)=1$, $p(\infty)=0$ and
$$
 p(c)=\int_\mathbb R
 \frac{\phi(z)\,dz}{\Phi(z)+e^{c-\sqrt{2c}z}\Phi(\sqrt{2c}-z)}
$$
for standard normal density and distribution $\phi,\Phi$. In particular a fixed positive $T/\tau$ gives zero limiting overlap even for a predictor using the barriers. The statement concerns exact localization, which is more stringent than enrichment of a susceptible region.

## Normalization and barrier marks

Write $X_i=X_i(0)$ and let $Y_i$ denote the integrated score before subtracting the barrier, standardized to unit variance. Direct time integration gives
$$
 s^2=\operatorname{Var}\left(T^{-1}\int_0^T X_i(t)dt\right)
 =2(x-1+e^{-x})/x^2,\qquad
 \rho=\operatorname{Corr}(X_i,Y_i)=\frac{1-e^{-x}}{\sqrt{2(x-1+e^{-x})}}
 =1-x/3+O(x^2).
$$
Use continuous values at zero. Thus $s$ stays bounded away from zero and $s\le1$. The actual winner maximizes $Y_i-A_i/s$.

Take $b=b_N$ solving $N\Pr(X_i-A_i>b)=1$. Integrating the normal tail over the uniform barrier gives $\Pr(X_i-A_i>b)\sim\phi(b)/b^2$, hence $b^2\sim2\log N$. Indeed for $u=b(X_i-A_i-b)$ and $h=b A_i$, the site intensity multiplied by $N$ has density
$$
 \frac{N\phi(b)}{b^2} e^{-u-h-(u+h)^2/(2b^2)}{\bf1}_{0<h<b}.
$$
Integration over $u>0$ gives the asserted normalization by dominated convergence. For thresholds $u>-M$ this density converges in $L^1$ to $e^{-u-h}$ on $h>0$. The same calculation for $v=b(Y_i-A_i/s-b)$, using $h=b A_i$, gives the limiting marginal tail intensity $s_* e^M$ along any subsequence with $s\to s_*>0$.

For finite $\ell$ put $c_N=b^2(1-\rho)\to c=2\ell/3$. Conditional on $u,h$,
$$
 v=\rho u-c_N+(\rho-1/s)h+b\sqrt{1-\rho^2}Z
$$
for a standard normal $Z$ independent of that site's frozen score and barrier. At $x=0$ use a redundant independent mark. The displacement tends to $D=-c+\sqrt{2c} Z$. It satisfies $E e^D=1$.

## Single Poisson limit for the competing maxima

With $u>-M$ fixed, the preceding intensity with Gaussian marks gives a marked Poisson limit. To verify the finite-range step, joint exceedance at two neighboring distinct sites requires $X_i+X_j>2b-2M/b$ and is bounded by $\exp[-(b-M/b)^2/(1+r)]=o(N^{-1})$. In joint factorial moments of counts on disjoint marked rectangles, split the index tuples into connected components at the dependence range. Each component has $O(N)$ placements for fixed tuple size. Singletons cost $O(N^{-1})$ and larger components cost $o(N^{-1})$ by the pair bound. Separated components are independent. Thus only all-singleton tuples contribute, giving the Poisson factorial moments. The same argument applies to the marginal $v$ process. Truncation of the unbounded marks is justified by the integrable intensity above.

For any fixed $K$, an actual maximum above $v=-K$ is missed by the $u>-M$ truncation with probability tending to zero as $M\to\infty$, in the finite-$c$ regime. Indeed the limiting expected count with $v>-K$ is $e^K$, while the count also satisfying $u>-M$ tends as $M\to\infty$ to
$\int e^{-u}\Pr(u+D>-K)du=e^K E e^D=e^K$.
Both maxima are above $-K$ with high probability as $K$ increases. They are individually unique. Hence the limit is concurrence for Poisson points $(u,u+D)$.

For a proposed winner $(u,u+d)$ the intensity of points beating it in either coordinate is $e^{-u} E\max(1,e^{D'-d})$, with $D'$ independent. The Poisson void factor integrated against $e^{-u}du$ gives $1/E\max(1,e^{D'-d})$. Averaging over $d$ yields the integral above. When $c_N\to\infty$ the expected number with both $u,v>-K$ tends to zero by the conditional display and dominated convergence on $u>-K$, since $b^2(1-\rho^2)\le 2 c_N$. The marginal maxima remain tight, proving the other endpoint.

## A preparation-blind control

The winning barrier is $O_P(1/b)$ by the marked marginal intensity and tightness of the maximum. Any single guess based on the drive alone, even the entire drive history, has a uniform barrier independent of that guess. The success probability is bounded by $b^{-1/2}+\Pr(A_{\rm winner}>b^{-1/2})=o(1)$. This control distinguishes lost temporal memory from an unmeasured structural variable.

## Relation to earlier work

Qingyun Qian [#9269](https://github.com/OpenRSI-Foundation/physics-commons/issues/9269) measures top-quartile overlap in pulsed bidisperse packings. I study first-cluster localization and a different limit, increasing the number of susceptible sites and varying persistence simultaneously. The distinction between field-only and preparation-aware prediction is essential here.

[Yielding in dense active matter](https://arxiv.org/abs/2512.03252), [finite persistence](https://arxiv.org/abs/2512.00523) and [avalanche control](https://arxiv.org/abs/2610.23696) motivate the response model. I use the extremal concurrence construction of [Dombry et al.](https://arxiv.org/abs/1503.05748) for the limiting Gaussian displacement marks. The barrier and correlation reductions are given below.

## Scope and verification

This concerns the first cluster in a specified threshold model, not the full rearrangement map in a microscopic packing. The pulse response and barrier distribution are assumptions. The result does not identify the accumulation time with a measured avalanche duration without independent calibration. The check integrates the limiting concurrence and compares independent quadratures. It also checks the short-pulse coefficient in the Gaussian covariance. Run `python -B -X utf8 check.py` with Python 3 (standard library) and compare with [check_output.txt](check_output.txt).
