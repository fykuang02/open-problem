# The finite-order coefficients of the current model

Use all conventions and the smooth cutoffs of [the comparison lemma](matching.md). Fix the highest order $n$, take $0<\epsilon<\min(1/3,1/(2n))$ and let $R=L^{1-\epsilon}$. We prove that for $1\le j\le n$
$$
     [t^j]\,\mathcal D_L P(tV_R)=O_n(L^{-2-\eta_n})
                                                               \tag{J1}
$$
for some $\eta_n>0$. The same $R$ must be used on both sides. We compare two finite circumferences directly. In particular we never bound an individual massless high-order loop in the plane by its absolute integral near coincident momenta.

## The current cumulants

Take $B=L$ or $2L$ and use the measure
$$
 \int_B F(k)=\frac1B\sum_{k_1\in(2\mathbb Z+1)\pi/B}
                    \int_\mathbb R F(k_1,k_2)\frac{dk_2}{2\pi}.
$$
The short momentum charts can be extended by zero outside their supports. Each current has two legs of the same chirality $s=\pm1$. The two covariances for that chirality are opposite, so multiplying one of the Majoranas by $i$ makes them equal up to a common convention for the overall sign. Ignoring fixed phases, their common covariance is
$$
 G_s(k)=\frac{w(k)}{2i(\sin k_1+i s\sin k_2)},\qquad w=\chi^2 .
$$
Here $\chi$ occurs on both legs. All the rephasings contribute only constant factors independent of $B$. The shifts by $\pi$ preserve the transverse grid because $B$ is even. The four species are independent Gaussians.

Expand the logarithm into connected diagrams with $j$ interaction edges, each joining a plus current to a minus current with Fourier multiplier $\phi(Rq)$ and **periodic** transfer $q_1\in 2\pi\mathbb Z/B$. A vertex is a connected cumulant of currents of one chirality. This organization follows by partitioning the current insertions into cumulants separately for each sign. Taking the logarithm retains precisely the partitions connected by the interaction edges. Only even valences occur, by changing the sign of one Majorana. Each vertex of degree $m$ is, apart from a constant, the sum over all oriented cyclic orders of the $m$ labeled transfers of the integral of the $m$ propagators around that cycle. Indeed, for two equal Majoranas $u,v$, put $\zeta=(u+i v)/\sqrt2$ and $\bar\zeta=(u-i v)/\sqrt2$. Then $\bar\zeta\zeta=iuv$. Wick's determinant for the bilinears gives single cycles in the cumulant and the same permutation sign $(-1)^{m-1}$ for every cycle. This argument symmetrizes the legs even when some momenta coincide.

Each transfer is of size at most $R^{-1}$. Partial sums have size at most $n/R$, so for large $L$ momentum conservation lifts from the torus to ordinary conservation in these charts. If the graph has $v$ vertices, a spanning tree leaves $h=j-v+1$ independent edge transfers. Solving for the tree momenta introduces no Jacobian or multiplicity. Each free transfer has measure bounded by $C_n R^{-2}$ since $B/R\to\infty$. The overall translation factor has been divided out in the pressure. All vertices have even degree at least two, so there is no bridge. A transfer being exactly zero thus defines a null set in the continuous longitudinal variables.

## Two-point loops

Put $d_s(k)=k_1+i s k_2$, $D_s(k)=2i d_s(k)$ and $g_s=w/D_s$. Write $C_s(q)=\int_B G_s(k)G_s(k+q)$. We claim
$$
 C_s(q)=\frac{1}{16\pi}\frac{d_{-s}(q)}{d_s(q)}
                    +O(|q|+B^{-1}),\qquad 0<|q|\le n/R.        \tag{J2}
$$
The displayed sign uses the product in the definition of $C_s$, before the fixed Wick and field phases.

For the linearized product use
$$
 D_s(q)\int_B g_s(k)g_s(k+q)
 =\int_B \frac{w(k)}{D_s(k)}\big(w(k+q)-w(k-q)\big).
$$
This is partial fractions followed by an allowed grid shift. The integrand on the right is supported on a fixed nonsingular annulus. The error in replacing the sum by the plane integral is $O_N(|q|B^{-N})$ for every $N$ by Poisson summation and differentiation in $k_1$. Expand the difference as $2q\cdot\nabla w(k)+O(|q|^3)$. In polar coordinates $\int_0^\infty w w'\,dr=-1/2$ and $\int_0^{2\pi}(q\cdot e_\theta)e^{-i s\theta}\,d\theta=\pi d_{-s}(q)$, with $e_\theta=(\cos\theta,\sin\theta)$. Dividing by $D_s(q)$ gives the claimed leading term.

The compactly supported function $\Delta_s=G_s-g_s$ is $O(|k|)$ and Lipschitz, by the cubic sine remainder. Write the difference of the two products after integration as
$$
 \int_B \big(G_s(k)\Delta_s(k+q)+g_s(k)\Delta_s(k-q)\big).
$$
Its variation from zero transfer is $O(|q|)$ by uniform integrability of the simple pole. At zero transfer the integrand $G_s^2-g_s^2$ is bounded with gradient $O(1/|k|)$ near zero. The midpoint quadrature error is $O(B^{-1})$ by integrating the absolute horizontal derivative over the plane. Its plane integral vanishes, since a quarter turn reverses the sign of the squared propagators. This proves (J2). The pole estimates used here follow by decomposing into dyadic shells of radii $r\gtrsim B^{-1}$ of measure at most $C r^2$, using the antiperiodic gap.

## Higher loops

For $m\ge4$ the sum of linearized cycles **without** the cutoff is exactly zero on this cylinder. Write $F(k)=1/D_s(k)$. Fix one transfer $q$ and an order of the other $m-1$ transfers with partial sums $P_1,\ldots,P_{m-1}=-q$. Insert $q$ in each of the $m-1$ gaps. Define
$$
 H_j(k)=\prod_{a\le j} F(k+P_a)\prod_{a>j} F(k+P_a+q),
 \qquad 0\le j\le m-1
$$
where the indices run from $1$ to $m-1$. For $1\le j\le m-1$ the integrand for insertion after $j$ is $H_j(k)F(k+P_j+q)$. Multiplication by $D_s(q)$ turns this into $H_j(k)-H_{j-1}(k)$. Summation leaves the difference of translates $H_{m-1}(k)-H_{m-1}(k+q)$, with equal integrals. These are absolutely integrable at infinity since $m-1>2$ and the transverse antiperiodic grid avoids all poles. Summing over cyclic orders of the other transfers proves the cancellation for $q\ne0$. Continuity at fixed $B$ also allows zero transfer by varying longitudinal components while preserving total momentum.

Restoring $w$ changes each integral by at most $C_m$. The difference is supported away from the poles and integrable at infinity. Replacing $g_s$ by $G_s$ one factor at a time leaves one bounded $\Delta_s$ and $m-1$ factors each bounded in $L^{m-1}(\int_B)$ by $C_m B^{1-2/(m-1)}$ by the same shell estimate. Hölder therefore bounds the full symmetrized vertex by
$$
 C_m B^{m-3}.                                                   \tag{J3}
$$

## Sum over graphs

If there are $H\ge1$ vertices of degree at least four, then $\sum_{m_i\ge4}(m_i-3)=2h-2-H$. Equations (J2) and (J3) bound each such graph by
$$
 C_n R^{-2h}L^{2h-2-H}=C_n L^{-2+2\epsilon h-H}.
$$
This has a strict gain over $L^{-2}$ since $h\le n$.

Otherwise the connected graph is an alternating cycle, including the double-edge case, and all transfers equal $\pm q$. There are equally many vertices of both chiralities. The ratios in (J2) multiply to one. Replacing all vertices by their leading terms costs $O_n(R^{-3}+R^{-2}L^{-1})$ after transfer integration. The remaining sum is a constant independent of the circumference times the periodic sum-integral of $\phi(Rq)^j$. The discrepancy from the same plane integral is $O_{n,N}(R^{-2}(R/B)^N)$ for every $N$, by Poisson summation. This proves (J1). All constants can depend on the fixed order.

By [the comparison lemma](matching.md), the kinetic coefficient can be removed by scaling the Gaussian, leaving $t=g/(1+c)^2$ and a pressure independent of circumference from the scaling itself. Coefficients of this substitution through degree $n$ grow at most as a power of $\log L$. Thus for every fixed $n\ge1$ and some $\eta'_n>0$
$$
       [\lambda^n]\,\mathcal D_L P(V(\lambda))
                            = O_n(L^{-2-\eta'_n}).
                                                               \tag{J4}
$$
Uniform holomorphy will be needed separately to pass from (J4) to fixed coupling.
