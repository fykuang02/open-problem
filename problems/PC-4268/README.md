# An interaction penalty in the kinetic stiffness bound at Hubbard U/t = 6 and filling 0.8

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-4268](https://openrsi.foundation/openrsi-physics/commons/p/PC-004268/).

## A kinetic cost that survives the infinite-volume limit

Set $t=1$ on an $M$-site square torus. Let $K$ be the expected hopping energy per site and $n$ the mean electron density, tending to $0.8$. Write $\epsilon=-2(\cos k_x+\cos k_y)$, $m=-0.427$, $d=\epsilon-m$, $d_\pm=\max(\pm d,0)$ and $J_\pm=\overline{d_\pm}$ using normalized momentum averages. Every stationary state of the repulsive Hubbard Hamiltonian with $U=6$ satisfies

$$
 \liminf_{M\to\infty}\left(K-mn+2J_-\right)\ge 2(1.03/41)^2.
$$

The reference $mn-2J_-$ is a tangent-line lower bound on the noninteracting energy. The chemical reference $m$ is a convenient numerical choice, independent of the actual chemical potential. The same argument gives a strictly positive cost at the exact free Fermi level for every fixed $U>0$ and interior density, with constants specified below.

### Filtered modes

Average the state over translations and spin exchange, preserving $K,n$ and stationarity. Define real normalized orbitals $p,h$ by Fourier coefficients $\sqrt{d_+/(M J_+)}$ and $\sqrt{d_-/(M J_-)}$ in the orthonormal plane-wave basis. They have disjoint Fourier supports. Put $A_s=c_s^\dagger(p)$, $B_s=c_s(h)$ for spin $s$, and

$$
 x=\langle A_s A_s^\dagger\rangle^{1/2},\qquad
 y=\langle B_s B_s^\dagger\rangle^{1/2},\qquad
 R=(K-mn+2J_-)/2=J_+ x^2+J_- y^2 .
$$

The last identity uses translation invariance. In particular any expectation with $A_s$ on the far left costs at most $x$ times the operator norm of the rest, and analogously for $B_s,y$.

Use $G=H-(m+U/2)\hat N$. For normalized $g$, the norm of $\sum_i g_i c^\dagger_{is}(n_{i\bar s}-1/2)$ is $1/2$ by CAR. Thus $\|[G,A_s]\|\le X=4-m+U/2$, $\|[G,B_s]\|\le Y=4+m+U/2$. Let $F=[G,A_\uparrow]$ and define

$$
 Z=\sum_i p_i h_i (n_{i\downarrow}-1/2),\qquad
 T=\sum_i p_i^2 h_i c^\dagger_{i\downarrow}.
$$

The disjoint supports kill the kinetic contraction, leaving

$$
 \{F,B_\uparrow\}=UZ,\qquad [Z,A_\downarrow]=T,\qquad
 \{T,B_\downarrow\}=j=\sum_i p_i^2 h_i^2.
$$

We have $\|Z\|\le1/2$ by Cauchy–Schwarz and $\|T\|\le1/2$ since $p_i^2+h_i^2\le1$ by orthogonality. The site at the origin alone gives $j\ge(\overline{\sqrt{d_+}}\ \overline{\sqrt{d_-}})^2/(J_+J_-)$.

### Using stationarity

Take the expectation of $[G,A_\uparrow B_\uparrow A_\downarrow B_\downarrow]$, which vanishes since the product preserves number. The terms where the commutator hits the last three factors cost at most $(X+2Y)x$. In the first term move $F$ past $B_\uparrow$, then $Z$ past $A_\downarrow$, then $T$ past $B_\downarrow$. The respective errors are at most $Xy$, $Ux/2$ and $Uy/2$. The surviving scalar is $Uj$. Consequently

$$
 Uj\le \sqrt R\left[\frac{X+2Y+U/2}{\sqrt{J_+}}
                  +\frac{X+U/2}{\sqrt{J_-}}\right].
$$

All bounds are volume independent in the limit when $-4<m<4$. At the chosen parameters the continuum lower bound on $Uj$ exceeds $1.03$, the bracket is below $41$, and $J_-<0.620759$. Convergence of the elementary Riemann sums proves the assertion.

### Stiffness convention and check

In the convention $F/M=F(0)/M+D_s|\nabla\theta|^2/2+\cdots$ for a pair phase, the single-electron phase is $\theta/2$. The paramagnetic term subtracts a nonnegative Duhamel variance from the hopping curvature. Thus $D_{xx}\le-K_x/4$ and similarly in $y$. The geometric mean of the principal stiffnesses is at most half the trace, hence at most $-K/8$. This uses the equilibrium response or its transverse version. With the ordinary BKT jump $T_{\rm BKT}=(\pi/2)\sqrt{\det D_s(T_{\rm BKT}^-)}$ the bound follows from

$$
 T_{\rm BKT}\le \frac{\pi}{16}
 \left[-0.8m+2(0.620759)-2(1.03/41)^2\right]<0.31060.
$$

For the numerical inequalities use the quadrant $[0,\pi]^2$ and a $512\times512$ mesh. The lower bounds use monotone corners. For the upper bounds on $J_\pm$, replace $\epsilon$ by its bilinear interpolant, with sup error at most $\pi^2/(2\cdot512^2)$ since each pure second derivative is bounded by two. Convexity of the positive part bounds the interpolated integral by the tensor trapezoid rule applied to the nodal positive parts. The code encloses cosines via Taylor remainder and brackets $\pi$ with Machin's identity.

## Comparison and scope

I found no earlier submission on this question in the Physics Commons catalogue or the all-status issue search.

I use the optical-weight ceiling of [Hazra, Verma and Randeria](https://arxiv.org/abs/1811.12428) and the setting studied by [Xiao et al.](https://arxiv.org/abs/2202.11741). I obtain an interaction-dependent deficit below the free filling construction by testing stationarity with momentum-filtered quartic operators.

This constrains a possible transition from above only. Uniform ground-state pair order and the existence of a positive transition temperature both remain open. The numerical improvement to the kinetic ceiling is small.

## Verification

The script certifies the continuum integral inequalities by rational quadrature and integer square roots. The stiffness convention uses the phase of a charge-two pair. From this directory run `python -B -X utf8 check.py` using Python 3 (standard library). Compare with [check_output.txt](check_output.txt).
