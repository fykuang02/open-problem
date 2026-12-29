# When fixed edge kinetics make information flow profitable

Partial result for [PC-10387](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10387)

Feng-Yuan Kuang, Huazhong University of Science and Technology

For an autonomous four-state square with independently specified positive geometric means $g_i$ of the edge rates, a strict power advantage occurs **exactly when both pairs of opposite edges are unequal**. If $B$ is best output power and $Z$ is best output at zero signed information current, then

$$
1\le B/Z<\frac{8}{3\sqrt 6}=1.0886621\ldots .
$$

This upper endpoint is sharp for every fixed positive cycle affinity. No optimization over kinetic prefactors is allowed within a machine.

[Leighton and Sivak](https://arxiv.org/abs/2406.10355) pose the power comparison. See also [Grelier et al.](https://arxiv.org/abs/2304.06690), [Horowitz and Esposito](https://arxiv.org/abs/1402.3276) on signed currents and [Brown and Sivak](https://pmc.ncbi.nlm.nih.gov/articles/PMC5651756/) on allocating dissipation to maximize throughput. [#3018](https://github.com/OpenRSI-Foundation/physics-commons/issues/3018) gives a general comparison and exact results for adjustable barriers with escape caps. [#3059](https://github.com/OpenRSI-Foundation/physics-commons/issues/3059) sharpens that class and analyzes rate floors. Fixing both-rate products leads here to a different advantage criterion and constant.

## 1. The design variables

Label the square in forward order $1,2,3,4=(0,0),(1,0),(1,1),(0,1)$, with cyclic indices. Use energy units of $k_BT$. Fix external work increments $w_i$ on forward edges $i\to i+1$, with $w_1+w_3$ the input and $W=-w_2-w_4>0$ the output per turn. Fix $\mathcal A=\sum w_i>0$. Both directions on each edge have positive rates

$$
k_i^\pm=g_i\exp[\pm(w_i+E_i-E_{i+1})/2].
$$

The two single-component biases and the interaction may vary, equivalently all four state energies modulo a constant. This design space is essential.

At stationarity with probabilities $p_i$, write $J$ for the common forward current on each edge. The product of the forward and reverse fluxes on edge $i$ is $g_i^2p_i p_{i+1}$. Hence

$$
F(J,p)=\sum_{i=1}^4 2\operatorname{asinh}
\left(\frac{J}{2g_i\sqrt{p_i p_{i+1}}}\right)=\mathcal A.
\tag{1}
$$

For each positive normalized $p$ this determines exactly one $J>0$. Conversely setting $E_i-E_{i+1}$ equal to the corresponding summand minus $w_i+\log(p_i/p_{i+1})$ gives consistent energies by (1). The flux ratio and product then realize current $J$ on every edge. The power is $WJ$. The $X$ contribution to mutual-information change is

$$
\dot I_X=J\log\frac{p_2p_4}{p_1p_3},
$$

by summing the two $X$-edge changes of the logarithm of the conditional probability of $Y$ given $X$. The marginal terms telescope. Thus $Z$ imposes $p_1p_3=p_2p_4$. Both optima exist in the interior since $J$ is continuous and tends to zero if any $p_i\to0$ by (1), and the uniform distribution is feasible for both.

## 2. Exact equality test

At any given $J>0$, $F(J,p)$ is strictly convex in $p$. Indeed each term is a strictly increasing convex function of $-\log p_i-\log p_{i+1}$, itself strictly convex in the two variables. At the maximizing current the stationary probabilities uniquely minimize $F$, since a smaller value would permit increasing $J$. Put

$$
s_i=\frac{J}{\sqrt{J^2+4g_i^2p_i p_{i+1}}}.
$$

Stationarity of the constrained minimum gives $p_i=(s_{i-1}+s_i)/(2\sum_j s_j)$ by differentiating (1). Thus $p_1+p_3=p_2+p_4=1/2$.

If the maximizer has zero information current, the two opposite pairs have equal sum and product. They are the same unordered pair. If $p_1=p_2$ and $p_3=p_4$ then $s_4=s_2$, hence $g_4=g_2$. If $p_1=p_4$ and $p_2=p_3$ then $s_1=s_3$, hence $g_1=g_3$. Conversely if either equality of geometric means holds, (1) is invariant under the corresponding reflection of the square. Uniqueness forces the pairwise equalities of the probabilities. The drive need not be reflection-symmetric since it enters (1) only through the total affinity. Compact attainment now proves the strict advantage criterion.

## 3. Sharp factor

By relabeling the products in (1), arrange $x=\sqrt{p_1/p_3}\ge y=\sqrt{p_2/p_4}\ge1$ at the unrestricted optimum. Such rotations and reflections preserve the comparison of the two products up to exchange. Write $X=x+x^{-1}$ and $Y=y+y^{-1}$. Then

$$
p=(x/(2X),y/(2Y),1/(2xX),1/(2yY)).
$$

For $1\le u\le x$, a zero-information competitor has probabilities proportional to $(u,y,1/u,1/y)$ with sum before normalization $u+1/u+Y$. Each edge current scale $\sqrt{p_i p_{i+1}}$ decreases by a factor at most

$$
R(u)=\frac{u+1/u+Y}{2\sqrt{XY}}\sqrt{x/u}.
$$

Indeed the largest old-to-new ratio is attained on an edge at site 1. Reducing the target current by this factor makes every summand of (1) no larger, giving $B/Z\le R(u)$.

Take $x_0=(Y+\sqrt{Y^2+12})/2$ and $u=\min(x,x_0)$. We have $x_0>y$. For $x\ge x_0$, use $x/X<1$ to get

$$
R(u)<\frac{x_0+1/x_0+Y}{2\sqrt{x_0Y}}.
$$

For $x\le x_0$, $R(x)=(X+Y)/(2\sqrt{XY})$ is nondecreasing in $X\ge Y$, so its value at $x_0$ has the same strict upper bound. Using $Y=x_0-3/x_0$ and $z=x_0^2\ge9$, the square of this upper bound is $(z-1)^2/[z(z-3)]$, decreasing for $z\ge9$ by differentiation. At nine it equals $32/27$.

### Approaching equality

Let $g_1=g_4=1$, $g_2=g_3=G\to\infty$. Dropping the two fast terms relaxes (1). In this relaxation at fixed $p_1,p_3$, equal $p_2,p_4$ minimize the cost by convexity. The best unconstrained edge scale is thus $\sqrt{p_1p_2}\to1/(2\sqrt2)$ at $p_1\to1/2$, $p_3\to0$. In the zero-information problem parametrize by $(x,y,1/x,1/y)$ normalized by $X+Y$, now with arbitrary positive $x,y$. At fixed $x$ the cost is minimal at $y=1$. Indeed the two slow terms have arguments proportional to $(X+Y)y^{\pm1/2}$ and the convexity of $t\mapsto\operatorname{asinh}(e^t)$ together with $Y\ge2$ gives the minimum. The maximum edge scale $\sqrt x/(x+1/x+2)$ occurs at $x=3$ and is $3\sqrt3/16$. Both reduced optimal currents are the respective scales times $2\sinh(\mathcal A/4)$. These bounds are approached in the actual models by first fixing interior probabilities arbitrarily close to each reduced optimum, then increasing $G$ in (1). Their ratio gives the asserted sharp constant.

[check.py](check.py) illustrates the approach at $\mathcal A=4$ using the two one-dimensional optimizations (the $y=1$ argument works at finite $G$ too). See [output](check_output.txt) and [record](log.md). The proof concerns this four-state, single-temperature design set. A fixed interaction with only one tunable energy or a general multicycle graph is a different optimization.

## Reproduce the checks

From this folder run `python -B -X utf8 check.py` using Python 3 with scipy. Compare with [check_output.txt](check_output.txt).
