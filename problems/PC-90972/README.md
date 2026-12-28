# A local tail ratio and the conditional row profile for blocked Gaussian free field winding

Partial result for [PC-90972](https://github.com/OpenRSI-Foundation/physics-commons/issues/8680). Keep the lattice, precision $Q=I-P$, occupied interval $[-h,h]$, and winding convention of the question. Write $E_h$ for blockage, $q_L(h)=\Pr(E_h)$, and
$$
 M_y=L^{-1}\sum_x\phi(x,y),\qquad
 g(y)=v_L-\frac{y(4L-y)}{2L^2},\qquad
 v_L=\frac43-\frac1{12L^2},\qquad f_j(x,y)=g(y-j)/v_L
$$
with arguments reduced modulo $4L$. In particular $\mathbb E[\phi(x,y) M_j]=g(y-j)$. Distances in the vertical direction will often be in units of $L$ on the circle of circumference four.

**Results.** As $h\to\infty$:

* Uniformly for $L\ge h^2$, conditional on $E_h$, the row averages $M_y/h$ approach a uniformly translated, equally signed copy of $f_0$. More precisely, the probability that their sup distance from the set of profiles $\{\pm f_j\}$ exceeds any fixed tolerance is at most $\exp(-c h^2)$ conditionally, for $c>0$ depending on that tolerance. The limit law after periodic linear interpolation is the uniform mixture of the translates and signs of $1-3y(4-y)/8$.
* For each fixed real $t$, uniformly in $h^2\le L\le \exp(h^2/32)$,
$$
 \boxed{\displaystyle \frac{q_L(h+t/h)}{q_L(h)}\ \longrightarrow\ e^{-3t/4}.} \tag{1}
$$
On the same range, for fixed real $s$,
$$
 \frac{\log q_L(h+s)-\log q_L(h)}h\ \longrightarrow\ -3s/4. \tag{2}
$$
The conclusions control increments of the logarithm. They do **not** settle the linear correction in the question: a term proportional to $h$ would be invisible to both limits.

The [Zhang–Cui proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8680) and their [subsequent uniform bound, #9552](https://github.com/OpenRSI-Foundation/physics-commons/issues/9552) are essential inputs. Their estimate $\log q_L(h)=-3h^2/8+O(h)$ alone gives neither (1) nor (2). The main steps here are to identify all near-extremal tilts, obtain occupied paths away from the crest even after conditioning, and shift with a partition of unity so that the local ratio loses no multiplicative constant.

## 1. Inputs and the desired good configurations

We use [Zhang and Cui's proof of #9552](https://github.com/DelicateNorman/pc-90972/blob/026ef744f04466f5d6f0e75fbbb9fde4647a9f2b/submission/proof.md), particularly (2)–(6), its rectangle gluing convention and lower bound. This includes the bulk tightness input of [Fang and Xu](https://arxiv.org/abs/2611.20051) and the rectangle comparison of [Köhler-Schindler and Tassion](https://arxiv.org/abs/2011.04618), as transferred in the [earlier note](https://github.com/DelicateNorman/torus-wrap/blob/556cd7978a579cccef09577dde07384197e652d0/proof.md). The physical event is discussed in [Wei et al.](https://arxiv.org/abs/2612.30316).

We recall three consequences in the normalization above.

1. The lower bound $q_L(h)\ge\exp[-h^2/(2v_L)-O(h)]$ applies also for $L\ge h^2/2$. In the strip proof one still has $k\asymp h$, $r\asymp L/k\to\infty$, the same bounded aspect ratios, $r/L=O(1/h)$ and $h^2/L^2=o(1)$. No unit constant in $L\ge h^2$ is needed.
2. For disjoint boxes of radius $8r$ with no joining edges, $\phi=B+\eta-Z$ where $\eta$ is independent Dirichlet noise in the boxes, $Z$ its spatial mean on the whole torus, and $B$ is independent of $\eta$ and harmonic in the boxes. A long-way crossing of a concentric $2r$ by $6r$ rectangle has minimum maximum absolute Dirichlet value $Y$ with $\Pr(Y>u)\le C e^{-cu^2}$. If $r$ is any sufficiently small **fixed** fraction of $L$ up to rounding, such a crossing for the full unshifted field with $|\phi|\le b h$ fails with probability at most $C_b e^{-c_b h^2}$ for every fixed $b>0$. Indeed the center variance of $B$ is then bounded, its oscillation has bounded mean by (5) of the cited proof and bounded pointwise difference variances, and $Z$ has bounded variance. Use Gaussian concentration. The constants here can depend on the fraction.
3. The torus covariance $G(d,y)$ obeys $|G(d,y)|\le G(d,0)$, $G(d,y)=(2/\pi)\log(L/(1+d+|y|))+O(1)$ in cyclic distances. The proof of (4) in #9552 also gives $G(d,0)+G(d,y)\ge c_0>0$ uniformly for large $L$ by folding the vertical cycle.

Fix a small number $\rho>0$. We will obtain, outside an event of probability at most $\exp[-h^2/(2v_L)-c_\rho h^2]$ within $E_h$, a sign $\tau$ and row $j$ such that:

* $\max_y|M_y/h-\tau f_j(y)|<\rho/8$.
* There is a primal closed walk of winding $(0,1)$ entirely in $\{\tau\phi\ge-h\}$.
* In the occupied graph there are two horizontal circuits of winding $(1,0)$, one in each of the bands at signed distances $(\rho/3,\rho/2)$ and $(-\rho/2,-\rho/3)$ from $j$, and a path joining them through the exterior, staying at distances greater than $\rho/4$.

All three assertions apply for $L\ge h^2/2$ without an upper size bound. The reference row can be chosen uniformly on the circle in the limit by symmetry, as made precise below.

## 2. A finite family of Gaussian tilts

Take a large integer $k$, fixed as $h$ grows. Use $k$ vertical routes centered at $\lfloor iL/k\rfloor$, $r=\lfloor L/(32k)\rfloor$, with both rectangle orientations every one to two radii around each route as in #9552. If all tests on one route succeed, overlapping crossings connect to a winding $(0,1)$. Thus on $E_h$ select one failed test per route. There are at most $(Ck)^k$ selections. For each selection take the independent-box decomposition above. For some signs $\sigma_i$,
$$
 h\le \frac1k\sum_i\max_{z\in R_i}\sigma_i B(z)+\frac1k\sum_iY_i+|Z|. \tag{3}
$$
This follows by using the Dirichlet minimizing paths. For any fixed small $\epsilon>0$, the probability that the last two terms exceed $\epsilon h/2$ is at most $\exp(-c k\epsilon^2 h^2+O(k))$, since the $Y_i$ are independent with Gaussian tails and $\operatorname{Var} Z=O(k^{-3})$.

For clarity one may take a fixed finite net in each test rectangle, independent of $L$ in cardinality. The expected squared maximum of adjacent differences of $B$ throughout the inner box of radius $3r+2$ satisfies $\mathbb E\max|\nabla B|^2\le C/r^2$. Indeed the discrete gradient of a harmonic function is harmonic away from the boundary. Apply the interior mean-value bound used for (5) in #9552 to each gradient component, then the energy bound
$$
 \sum_{B_{4r}}|\nabla B|^2\le C r^{-2}\sum_{B_{5r}} |B-B(z_0)|^2 .
$$
This follows by testing the harmonic equation against a squared cutoff times the centered function and absorbing the cross term by $2ab\le a^2/2+2b^2$. The expected sum on the right before multiplication by $r^{-2}$ is $O(r^2)$ by the difference variance estimate there. Gaussian concentration for the maximum therefore gives a tail $Ce^{-cu^2}$ for $r\max|\nabla B|>u$. With net spacing $\lambda r$ the replacement errors exceed $\epsilon h/2$ with probability at most $Ck\exp(-c\epsilon^2 h^2/\lambda^2)$.

Choose $k$ sufficiently large and $\lambda$ sufficiently small so the error probabilities, even after the fixed finite unions, are at most $e^{-h^2}$ for large $h$. We have reduced $E_h$ to a union, with cardinality bounded independently of $L,h$, of inequalities
$$
 X=\frac1k\sum_i\sigma_i B(z_i)\ge(1-\epsilon)h,
$$
where each $z_i$ is a net point in a selected test. Put $s_X^2=\operatorname{Var}X$ and $C_X(z)=\operatorname{Cov}(\phi(z),X)$.

## 3. Stability of the maximizing covariance

Uniformly over these choices,
$$
 s_X^2\le v_L+C/k.
$$
This is (6) in #9552 with the nonpositive part dropped. We need the following stability assertion. For every $\nu>0$, if $k$ is sufficiently large and $s_X^2\ge v_L-\delta$ for sufficiently small $\delta>0$, there are $\tau,j$ such that
$$
 \sup_z |C_X(z)/v_L-\tau f_j(z)|<\nu . \tag{4}
$$

Here are details. At nonidentical boxes the harmonic covariance differs from the full one by $O(k^{-2})$. In the common-row majorant of (6), each opposite-sign ordered pair loses at least $c_0$ by the folding bound. Each like-sign pair loses at least $c\,{\rm dist}(y_i,y_l)^2/L^2$ by the first vertical frequency alone. Indeed expanding in vertical modes, the coefficient at mode $m\ne0$ for horizontal distance $d$ is
$$
 \frac{2}{4L\sinh\theta_m}
 \frac{e^{-d\theta_m}+e^{-(L-d)\theta_m}}{1-e^{-L\theta_m}},
 \qquad \theta_m=2\operatorname{arsinh}|\sin(\pi m/(4L))|.
$$
All coefficients are positive and the first is bounded below. The zero mode cancels in the difference. Therefore the minority fraction is $O(\delta+1/k)$, and for a majority row $j$ chosen among the $y_i$ the majority mean squared cyclic distance to $j$ in units of $L$ is $O(\delta+1/k)$ by averaging.

To pass from pair averages to (4), fix a small horizontal cutoff $b>0$. At horizontal distance at least $b L$ the same expansion bounds $G$ and its first differences in either coordinate by $C_b$ and $C_b/L$ respectively. For the vertical zero mode use the explicit quadratic cycle Green function, and for other modes sum the exponentially decaying terms. Take $k\gg1/b$. Away from the selected box $C_X$ uses $G(z-z_i)$ up to $O(k^{-2})$ per summand from $Z$, including when $z$ lies in another box. Replacing far signs and heights by $\tau,j$ thus costs at most $C_b\sqrt{\delta+1/k}$. Quadrature in the horizontal coordinate with mesh $1/k$ and point displacements $O(1/k)$ costs $O_b(1/k)$ on the far portion.

The omitted horizontal portion contributes in absolute value at most
$$
 C b(1+|\log b|)+C\log(k)/k
$$
to the net sum, and $C b(1+|\log b|)+O(\log L/L)$ to the uniform row average. Indeed separated abscissae give the logarithmic sum by the Green bound. For a point near the abscissa in its own box use harmonicity of $\operatorname{Cov}(B(z),B(z_i))$ in $z$ and the maximum principle from the box exterior, where the distance to $z_i$ is at least $4r$. This gives $C\log k$ even at coincident points. The uniform horizontal average of $G$ is exactly $g$. Taking $b$ small first proves (4).

## 4. Conditional paths

Under the Gaussian law tilted by $\exp[(h/v_L)X-h^2s_X^2/(2v_L^2)]$, the field has its original covariance and mean $h C_X/v_L$. Fix $\rho$ and then choose $\nu$ sufficiently small in (4). Outside distance $\rho/4$ from $j$, the absolute value of the mean is at most $(1-c\rho)h$. Everywhere the signed mean is at least $-0.6h$ for large $L$ by the explicit profile. Hence all the paths specified in Section 1 exist under the tilted law except with probability $C_\rho e^{-c_\rho h^2}$. To see this, glue a fixed number (depending on $\rho$) of rectangles of radius $\lfloor\rho L/1000\rfloor$ along the desired bands, using both orientations at successive centers. Use a vertical route for the one-sided walk. For the exterior connection run a vertical chain through the long complementary interval starting just inside each horizontal circuit's nominal center towards the crest, extending past both circuits while remaining beyond distance $\rho/4$. Planar intersection gives the connection. It suffices that the centered field admits the rectangle crossings at bound $c'\rho h$, by Section 1.

Use (4) with $\nu<\rho/16$. Then for the very same $(\tau,j)$ used to place the paths, the row averages divided by $h$ have sup error below $\rho/8$ except with probability $C_\rho e^{-c_\rho h^2}$. The centered differences of the unscaled row averages have variances bounded by $C\,{\rm dist}(y,y')/L$ from $g$. Thus the expected absolute supremum is bounded independently of $L$: on dyadic grids of the circle rounded to rows, each level adds at most $C\sqrt{(l+1)2^{-l}}$ by the Gaussian maximum bound up to the first level resolving all rows. Apply Gaussian concentration.

On $X\ge(1-\epsilon)h$, undoing the tilt costs a factor at most
$$
 \exp[-h^2/(2v_L)+(\epsilon/v_L+C/k)h^2].
$$
If $s_X^2<v_L-\delta$, the bound instead gains $\delta h^2/(2v_L^2)$ relative to the same expression. Choose $\delta$ for (4), then $\epsilon$ sufficiently small and $k$ sufficiently large compared with all fixed error margins above. In particular the tilted path error exponent depends on $\rho$, not on $k$. The net size is fixed before sending $h$ to infinity. This proves Section 1's three claims, using the lower bound to condition. For the limit law, the interpolated profiles approach a compact orbit of continuous functions. Conditional laws concentrate on this orbit, and translations by lattice rows and sign reversal preserve each law. In the limit the translations are dense, giving the stated unique invariant mixture.

## 5. From paths to a one-sign barrier

In this section take $L\le\exp(h^2/24)$, leaving room for bounded changes of threshold in (1)–(2). With conditional probability $1-O(e^{-c h^2})$ no face contains two vertices on opposite sides of the closed band. Indeed every such increment has variance at most four: with edge resistances four, the two length-two paths in parallel bound diagonal effective resistance by four, and a single edge suffices on a side. Effective resistance equals the Gaussian increment variance by inversion of $Q$. The union bound is $CL^2 e^{-h^2/2}$ before conditioning, which suffices.

Call a primal edge open if both ends are occupied. On $E_h$ there is a closed dual walk of nonzero horizontal winding crossing only non-open edges. For a direct argument, all open cycles have the same homology slope if noncontractible. Otherwise two independent cycles must intersect by algebraic intersection, so they belong to the same component and an integer combination gives a forbidden purely vertical walk. Thus for some real $\alpha$ the cochain $dy-\alpha\,dx$ has zero periods on the open graph. Subtract the differential of a vertex function agreeing with its primitive there. The remaining cochain is closed, supported on non-open edges, with nonzero vertical period. Its dual is a divergence-free flow with nonzero horizontal flux, so a cycle of the stated type exists by finite flow decomposition.

Select an unoccupied endpoint on each crossed edge. The no-opposite-face condition makes all their signs identical since consecutive edges bound a common face. The sign must be $\tau$: a negative relative sign would contradict intersection with the one-sided vertical walk of Section 1. The two occupied horizontal circuits confine any such dual walk to the strip between them containing the crest or to the exterior annulus. Decompose each closed walk in its band into simple cycles and retain a horizontal cycle of nonzero winding. Such a cycle exists by additivity and is primitive since it is simple. If an end of the exterior connection lay on a discarded detour, extend it along that original band walk up to the retained cycle. In the resulting path take the segment from its last visit to the first retained cycle before reaching the second, through its first arrival at the second. Its interior lies in the exterior annulus, since the path avoids the entire strip within $\rho/4$ of the crest. A dual path cannot cross an open edge of either. In the exterior annulus a nonzero horizontal cycle must intersect the occupied connecting path between the circuits, which is also impossible. Hence all chosen endpoints have vertical distance at most $\rho L$ from $j$ for large $L$. We have proved existence of a barrier made of same-sign high endpoints in a narrow strip. Keeping these endpoints outside the band suffices to keep the blockage, by intersection on the torus.

## 6. Shifting without a counting factor

Write $H$ for a starting threshold, $H'=H+\Delta$ for a target with $|\Delta|$ bounded. Assume both are in the size range of Section 5 with the lower requirement $L\ge H^2/2$ and its analogue. On the good configurations, any pair $(\sigma,i)$ satisfying $\sigma M_i/H>1-\rho$ has $\sigma=\tau$ and cyclic distance $O(\rho L)$ to $j$, by the explicit cusp of $f_j$. Here the row closeness has tolerance $\rho/8$ by Section 4. On the chosen barrier $1-C\rho\le f_i\le1$. Therefore the translation by $\sigma b f_i$, with
$$
 b=\begin{cases}
 \Delta/(1-C\rho)&\Delta\ge0,\\
 \Delta&\Delta<0,
 \end{cases}
$$
carries these configurations into $E_{H'}$. Take $\rho$ small enough that $C\rho<1/2$.

To avoid a union factor choose a fixed finite grid of rows with mesh below $\rho L/20$ and both signs. Put $a_{\sigma i}=(\sigma M_i/H-1+\rho)_+$ and weights
$$
 w_{\sigma i}=\frac{a_{\sigma i}}{\max(\rho/4,\sum a_{\sigma i})}.
$$
They sum to one on good configurations and to at most one everywhere. Translating each argument by a possibly different vector of sup norm at most $|b|$ changes the sum by at most $C_\rho |b|/H$, since the number of grid rows is bounded at fixed $\rho$. The Gaussian density ratio at a translated point relative to the preimage is
$$
 \exp[-b\sigma M_i/v_L-b^2/(2v_L)]
$$
because $f_i$ is the covariance representer of $M_i/v_L$. On good configurations with positive weight, $|\sigma M_i/H-1|\le\rho$. Integrating each weighted good set under its translation, then bounding the sum of the weights evaluated at the different preimages, gives
$$
(1+C_\rho |b|/H)\,q_L(H')
\ \ge\ q_L(H)(1-O_\rho(e^{-c_\rho H^2}))
 \exp[-\Delta H/v_L-O(\rho|\Delta|H+\Delta^2)] .
$$
The constant in the exponent is independent of $\rho$. Apply this in both directions. For $\Delta=t/h$ let $h$ tend to infinity and then $\rho$ to zero to get (1). For $\Delta=s$ divide the logarithm by $h$ and pass to the same limits for (2). The advertised upper size cutoff fits both directions.

## Reproduction and limits

Run `python -B -I -X utf8 check.py` with the standard library. The [finite checks](check.py) enumerate primal and dual winding on small tori, check the mean-zero profile and its energy exactly and compare covariance formulas numerically. [Output](check_output.txt) · [Work log](log.md). The proof for all sizes of the row-profile assertion does not require the sign-jump union bound. The ratio theorem does use it. No claim is made about the ratio at still larger sizes or about differentiability of the limiting cost.
