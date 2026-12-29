# A narrow incommensurate spin-peak interval without charge stripes in the hot square Hubbard model

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-2489](https://openrsi.foundation/openrsi-physics/commons/p/PC-002489/).

## Claim

Use $t=1$, $r=t'/t$, hopping Hamiltonian with minus sign, on-site repulsion $U$ fixed and grand canonical density $1-\delta$, $0<\delta<1$. Consider

$$
 S(k)=\sum_z e^{ik\cdot z}\langle S^z_0 S^z_z\rangle,\qquad
 S^z_i=(n_{i\uparrow}-n_{i\downarrow})/2 .
$$

For each $r_0=\pm1/\sqrt2$, in a fixed sufficiently small neighborhood and at small enough positive $\beta$, there are two thresholds enclosing an interval of width

$$
 \frac{\delta^2}{4|r_0|}\beta^2+O(\beta^3).
$$

Both thresholds are $r_0+O(\beta^2)$, with no linear displacement. Going from smaller to larger $|r|$, the global maximum changes from $(\pi,\pi)$ through $(\pi,\pm q)$ and symmetry equivalents, $0<q<\pi$, to $(\pi,0)$ and its rotated image. Inside the interval $\cos q$ moves continuously and strictly from $-1$ to $1$. In this entire regime the thermodynamic state has exponentially decaying connected charge and pair correlations.

## Analytic control

Put $\nu=\beta\mu$ and start at the product state with single-spin occupation $p=(1-\delta)/2$, i.e. $\nu=\log[p/(1-p)]$. Near that point and $\beta=0$, local expectations and the pressure admit convergent linked expansions uniform in volume and $r$ in a compact neighborhood. Here are the ingredients for applying the hard-core polymer criterion.

Expand the exponential of the hopping and on-site terms in the normalized product trace with weight $e^{\nu N}$. This is allowed by number conservation. Group ordered lists by connected components of intersecting supports. Even CAR terms on disjoint sets commute and the trace factors. Shuffles cancel the cross-component factorials. At order $l$, a connected list touching a fixed site has at most $C^l(l+1)^l$ choices by rooting a labeled spanning tree of the list together with that site and bounding choices for an overlapping child. Norms and the local normalized complex trace cost at most $C'^l$ on at most $2l$ sites. With the factorial, the sum of absolute activities touching a site, even weighted by $e^{2|\mathrm{support}|+l}$, tends to zero. This gives the Kotecký–Preiss smallness criterion with room for exponential decay. Fixed even insertions are marked supports from factors $(1+sO)$ appended in order to the trace. The connected expectation is the mixed log derivative and requires a cluster joining the supports, with total order growing at least linearly in their separation. These estimates apply to spin and density and to a pair and its adjoint. The density is analytic and $\partial_\nu n=2p(1-p)>0$ at zero temperature parameter $\beta=0$, so $\nu$ adjusts analytically at fixed density.

Reflection symmetry in each coordinate makes $S$ a function of $x=\cos k_x,y=\cos k_y$ via Chebyshev polynomials. Exponential decay allows fixed numbers of derivatives on the closed square, since their norms grow polynomially in the index there. The following remainders hold in particular in $C^2$ and with one $r$ derivative.

## Splitting of the peaks

Write $a=p(1-p)$ and let $h_z$ be 1 on axial steps, $r$ on diagonal steps and zero otherwise. Minimize
$F=-(S-\langle(S^z_0)^2\rangle)/(a^2\beta^2)$.
Up to terms constant in $x,y$,

$$
 F=(1+b\beta)(x+y+2r^2xy)
    +4\beta\delta r(x+y+xy)+O(\beta^2)
$$

for a bounded analytic coefficient $b$ independent of the bond direction at fixed parameters.

Indeed, sitewise charge balance in the product trace forces the directed hopping graph to be balanced. For two spin insertions at distinct sites the contributing hopping component must visit both. Two hops must traverse their bond forth and back. With one additional on-site insertion, including the correction to $\nu$, the result therefore has the same spatial factor $h_z^2$. The three-hop term is the free one at fixed $\nu$. For free spins the offsite correlation is $-\frac12|g_z|^2$ with

$$
 g_z=a\beta h_z+\tfrac12 a\delta\beta^2 (h*h)_z+O(\beta^3).
$$

The two-step convolution is $4r$ on axial bonds and $2$ on diagonals. In the cross term it is multiplied by $h_z$, so the product is $4r$ on axial bonds and $2r$ on diagonals. Including both signs of each direction and the factor $1/2$ gives $4r(x+y+xy)$.

The Hessian determinant of $F$ stays strictly negative throughout the square by its leading mixed term. Thus minima lie on edges. On the edge $x=1$ the derivative in $y$ is strictly positive, and symmetry reduces the problem to $x=-1$. On this edge write

$$
 F(-1,y)=C+D(\beta,r)y+\beta^2 B(r)y^2+O(\beta^3),
$$

where $D=\partial_y F(-1,0)$, $C=F(-1,0)$, and
$D=(1+b\beta)(1-2r^2)+O(\beta^2)$. Indeed the entire third-order free correction is constant on $x=-1$, since $x+y+xy=-1$ there.

The critical curvature term is free even at nonzero fixed $U$. A connected balanced walk reaching displacement $(j,2)$ needs at least four hopping factors, so no on-site insertion enters at order four. The free formula then gives

$$
 B(r)=\frac{\delta^2}{2}\sum_{j=-2}^2(-1)^j (h*h)_{(j,2)}^2
 =\frac{\delta^2}{2}\big[(1+2r^2)^2-8r^2+2r^4\big].
$$

Here $\cos(2k_y)=2y^2-1$ and both vertical signs contribute. Higher vertical harmonics require at least six hops. In particular $B(r_0)=\delta^2/4>0$, giving strict convexity on this edge. The two endpoint derivatives cross zero at simple roots in $r$ since $\partial_r D=-4r_0+o(1)$ near the limiting threshold. At either root, subtracting the two endpoint derivatives at the same value of $r$ gives $4\beta^2 B(r_0)+O(\beta^3)$. Dividing by the absolute slope gives the width, and the absence of a linear term in $D(\beta,r_0)$ excludes an order-$\beta$ shift of either endpoint. Inside, monotonicity of the derivative in $|r|$ and convexity give the claimed motion. This isolates a thermal peak-splitting mechanism with no charge-order singularity.

## Comparison and scope

[The audit #6496](https://github.com/OpenRSI-Foundation/physics-commons/issues/6496) and [the DQMC/FLEX study #4178](https://github.com/OpenRSI-Foundation/physics-commons/issues/4178) address finite clusters or approximations. I obtain a different analytic regime, including the short interval over which the peak moves continuously.

See [the Hubbard review](https://arxiv.org/abs/2104.00064), [Xiao et al.](https://arxiv.org/abs/2202.11741), [Hubbard high-temperature series](https://doi.org/10.1103/PhysRevB.46.6313) and [Ueltschi on polymer expansions and correlations](https://arxiv.org/abs/math-ph/0304003).

The peak splitting occurs around frustrated diagonal hopping in a high-temperature normal region. I do not locate low-temperature stripe melting or superconductivity, or show this mechanism at small diagonal hopping.

## Verification

The script enumerates the two-step paths, extracts the curvature coefficient and directly sums the edge slopes from the two- and three-hop contributions using exact arithmetic in Q(√2). The analytic argument controls the omitted terms. From this directory run `python -B -X utf8 check.py` using Python 3 (standard library). Compare with [check_output.txt](check_output.txt).
