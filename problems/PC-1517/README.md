# Recovering three-dimensional speeds, finite-volume flips and a chord-to-cavity length test

[Scalliet, Guiselin and Berthier](https://arxiv.org/abs/2207.00491) motivate the bond-retention protocol in PC-1517. See also the [RFOT review](https://arxiv.org/abs/2208.05866). I derive a conditional criterion for dynamic length outgrowth in three dimensions. It uses **moving two-point probes** to recover the unsigned speed distribution of the threshold surface and the rate at which finite regions flip in one step. No front nucleation law or spatial isotropy of the sample is needed.

## Geometry and assumptions

Use the initial particle frame, fixing a spatial interpolation or cell partition before comparing different lags $t$. Let $X(x,t)\in\{0,1\}$ indicate locally relaxed material by the prescribed bond threshold. Work with averages over a periodic volume and equilibrium reference trajectories or their stationary spatial limit. Write $\phi(t)=\mathbb E X$. The time $t_h$ is defined by the **mean bond retention** falling to $1/2$. No equality $\phi(t_h)=1/2$ is assumed.

Suppose that locally in space-time the indicator has piecewise smooth phase boundaries of locally finite mean three-area (in space-time) with negligible lower-dimensional seams. Take finite smooth pieces on compact sets for simplicity. Outside the horizontal jump faces defined below, assume that the space-time unit normal has nonzero spatial component almost everywhere in surface measure. This excludes an additional singular part invisible to the spatial slice areas. Use times of differentiation of their mean measures and of the spatial means, or take small time-window averages as specified below. A sufficient condition for evaluation at the exact $t_h$ is continuity there of the averaged coefficients below and of spatial specific area, using the limit of shrinking time windows. Spatial interfaces have specific area $S$ (area per volume). Let $v$ be outward normal speed of the relaxed region, with distribution given by interface area and $Y=|v|$ integrable. Additional events can have horizontal space-time faces, i.e. positive spatial volume changes at one instant. Let $J_+,J_-$ be mean gained and lost volumes per volume per unit time on these faces and put $J=J_++J_-$. Assume finite densities at the observation time. A fixed partition with jumps of the cell labels is included. A Brownian threshold field with infinite temporal variation need not satisfy these assumptions.

Pool relaxed intervals on uniformly oriented test lines with equal weight per interval, as in [Torquato, Random Heterogeneous Materials, §2.5](https://www.math.utah.edu/~golden/resources/rylie/Random_Heterogeneous_Materials_Torquato.pdf). Assume both phases have positive fractions, $0<S<\infty$ and no positive-measure family of lines staying forever in a single phase. The standard stereological identity is
$$
 \xi_{\rm dyn}=4\phi/S.
$$
Indeed a surface element contributes projected area with mean cosine modulus $1/2$. The number of relaxed intervals per unit test length is half the crossing intensity, $S/4$. This is a ratio of pooled length to count, not an average over chords containing a random point.

## An invertible short-lag measurement

For $r\ge0$ and $u$ uniform on the sphere, independent of the sample, measure
$$
 A(r)=\lim_{\delta\downarrow0}\frac{1}{\delta}
 \mathbb E |X(x+r\delta u,t+\delta)-X(x,t)|.
$$
Precisely, average first over $t$ on a small interval, take the limit in $\delta$, then shrink the interval. In three dimensions
$$
 A(r)=J+S\mathbb E_{\rm area} K(r,Y),\qquad
 K(r,y)=
 \begin{cases}
 y,&r\le y,\\
 (r^2+y^2)/(2r),&r>y .
 \end{cases} \tag{1}
$$
To see this, slice space-time along the displacement $(ru,1)$. For each slice the integral of the absolute indicator difference divided by $\delta$ tends to the number of jumps inside the window by summing the disjoint intervals of width $\delta$ at these jumps. It is bounded by the number on an enlarged window. Integration over the other coordinates counts projected area, with factor $|(ru,1)\cdot N|$ for space-time unit normal $N$. This follows by change of variables on each transverse smooth patch. Tangent projections and seams have zero projected measure. Finite expected area justifies the limit away from boundary atoms. Horizontal faces contribute $J$. For the other faces the space-time element and normal are $\sqrt{1+v^2}\,dS\,dt$ and $(n,-v)/\sqrt{1+v^2}$ with $n$ the spatial outward normal. Averaging $|r u\cdot n-v|$ with $u\cdot n$ uniform on $[-1,1]$ gives (1). Signed increments separately yield
$$
 \dot\phi=J_+-J_-+S\mathbb E_{\rm area}v.
$$
Thus $A(0)\ge|\dot\phi|$, with equality for one-way changes.

Both $S$ and $J$ can be recovered by moving-probe limits:
$$
 S=2\lim_{r\to\infty} A(r)/r,\qquad J=\lim_{r\to\infty}\{A(r)-Sr/2\}.
$$
Indeed $0\le K-r/2\le y$ and this difference vanishes at each fixed $y$. If a second moment is available then $0\le A(r)-Sr/2-J\le S\mathbb E_{\rm area}Y^2/(2r)$ for $r>0$. More importantly the **whole speed law** follows from
$$
 G(z)=\frac{2z}{S} A'(\sqrt z)=\mathbb E_{\rm area}(z-Y^2)_+,\qquad
 G'_+(z)=\Pr_{\rm area}\{Y^2\le z\}. \tag{2}
$$
Set $G(0)=0$. The first derivative at positive $r$ exists even for atoms in $Y$, by the matching derivatives in (1). In particular the static fraction is $2A'(0+)/S$. This separates stationary cell boundaries plus bulk jumps from fronts having the same net volume growth. Directional signs are not fully recovered.

There is a finite-resolution version for limiting $A$ values known within errors. At each $r>0$, bracket $A'(r)$ by backward and forward secants since $A$ is convex. Propagate the brackets to $G$ using a positive interval for $S$. For $0<h<z$,
$$
 [G(z)-G(z-h)]/h\le\Pr(Y^2\le z)\le[G(z+h)-G(z)]/h .
$$
Use opposite error endpoints at each subtraction and clip to $[0,1]$. Finite lag and window biases must be budgeted before applying this prescription. Failure of the resulting monotonicity or positivity tests rejects the assumed measurement model at the stated errors.

## Length comparison

At $t_h$ set $a=t_h A(0)/\phi$ and $U=\mathbb E_{\rm area}Y+J/S$. For $a>0$,
$$
 \frac{\xi_{\rm dyn}}{\xi_{\rm PTS}}=\frac{4 t_h U}{a\,\xi_{\rm PTS}}. \tag{3}
$$
Here $\xi_{\rm PTS}$ is measured independently with a frozen equilibrium exterior at the same state. With few jump faces the area-weighted normal speed is the relevant velocity, even with simultaneous growth and shrinkage. With a fixed cell partition the same formula generally uses $J/S$, and interpreting that as a speed of propagating fronts is unjustified. Equal-time stereology alone cannot make that distinction.

A sufficient growth test needing neither $S$ nor high-$r$ extrapolation follows from (1). For any fixed probe speed $r>0$ put $D_r=A(r)-A(0)$. Then $2D_r/r\le S$, and whenever at least fraction $b>0$ of interface area moves at speeds at most $r/2$, $S\le8D_r/(br)$ since $K-y=(r-y)_+^2/(2r)$. Hence for state points 1 (warmer) and 2 (colder) with positive increments,
$$
 \frac{(\xi_{\rm dyn}/\xi_{\rm PTS})_2}{(\xi_{\rm dyn}/\xi_{\rm PTS})_1}
 \ge\frac{b_2}{4}\frac{\phi_2}{\phi_1}
 \frac{D_{r,1}}{D_{r,2}}\frac{\xi_{{\rm PTS},1}}{\xi_{{\rm PTS},2}}.
$$
The same probe speed in physical units is needed. An independent speed bound can supply $b_2$. Alternatively (2) calibrates the speed distribution with multiscale probes. If $a$ stays between two positive constants in a cooling sequence, (3) says that unbounded relative growth requires and suffices that $t_h U/\xi_{\rm PTS}$ diverge. This does not follow from a relaxation time alone.

The calculation gives a three-dimensional test and a separation of two physical contributions, without any molecular trajectories. Whether the bounds certify outgrowth in an equilibrated liquid below its crossover, and how threshold choice and finite temporal resolution affect it, are open.

## Research record

[PC-1517](https://openrsi.foundation/openrsi-physics/commons/p/PC-001517/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Checks speed-law recovery, directional secants, finite-probe area bounds and separation of two matched zero-speed tests using rational arithmetic.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
