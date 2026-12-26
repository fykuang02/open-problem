# A thermal bound from a Fourier slice

Consider the zero-field nearest-neighbour ferromagnet on $\mathbb Z^3$ with coupling $K_i=\beta J_i$ per undirected bond along axis $i$. All $J_i>0$. The results below are uniform when $J$ varies over a compact subset of the positive octant. We work on the disordered side and write
$$
t=\beta_c(J)-\beta,\quad G(x)=\langle\sigma_0\sigma_x\rangle,\quad
F(p)=\sum_x G(x)e^{ip\cdot x},\quad
\chi=F(0),\quad B_i=\sum_{x_i=0}G(x),\quad
\mathcal B=\sum_x G(x)^2 .
$$
The plane sums $B_i$ and the bubble $\mathcal B$ are different quantities. Let $\xi_i$ denote the exponential length along axis $i$, and $Z=\max_i\xi_i$. All Fourier integrals use normalized Haar measure. Constants may change between lines.

## 1. Bubble versus the smallest plane sum

For sufficiently small $t>0$,
$$
\boxed{\quad \mathcal B\le C\min_i B_i\le C\chi/Z .\quad} \tag{1}
$$

For the first inequality we need the Fourier bound
$$
0\le F(p)\le \min\{\chi,C/|p|^2\},\quad -\pi\le p_j\le\pi ,
$$
where at zero only the $\chi$ bound is used. This follows from the infrared argument in [Planes §5](planes.md). After the quadratic-form inequality there, apply it to a plane wave on a growing cube, using real and imaginary parts and dividing by volume. The Laplacian eigenvalue is $2\sum_i K_i(1-\cos p_i)$, the boundary contribution vanishes by summability, and the resulting Fourier bound is its reciprocal. The $K_i$ stay bounded and bounded away from zero, by comparison to isotropic models at the extremal couplings. See also [Aizenman, Duminil-Copin and Sidoravicius §3.3](https://arxiv.org/pdf/1311.1937).

At any fixed transverse frequency the Fourier transform in the two transverse coordinates of the correlation between layers $n$ apart is **real and nonnegative**. Indeed this is the limit of the reflected squared norm of a plane wave supported on a square in one layer, divided by its area, reflecting at the midway site or bond plane. Summability justifies the limit. The absolute values of the coefficients are summable over $n$. Thus setting the remaining frequency to zero only increases the full Fourier transform, by the cosine expansion. Applying this to the two coordinates other than $i$ in succession gives
$$
 F(q e_i+p_\perp)\le F(qe_i).
$$
For $a=F(qe_i)$ integrate the square in the **two** transverse variables. Extending the integral of the majorant to $\mathbb R^2$ gives
$$
 \int_{\mathbb T^2} F(q e_i+p_\perp)^2\,dp_\perp
 \le C_1 \int_0^\infty \min(a^2,C_2 r^{-4})r\,dr
 \le C_3 a .
$$
The zero case is immediate. Integrate in $q$, use Parseval on the left and Fourier inversion at layer zero on the right. This proves $\mathcal B\le C B_i$ separately for each $i$. The second inequality in (1) uses the [plane profile theorem](planes.md), specifically $B_i\xi_i\le\chi$. Neither step permutes unequal couplings.

## 2. Thermal length

The susceptibility differential inequality of Aizenman and Graham in the form recorded by [Aizenman and Fernández, (5.31)](https://webspace.science.uu.nl/~ferna107/papers/_86_Aiz_Fern_highd.pdf#page=42) and [Appendix A, (A.4), pp. 441–442](https://webspace.science.uu.nl/~ferna107/papers/_86_Aiz_Fern_highd.pdf#page=49) gives
$$
 \chi'(\beta)\ge c\,\frac{\chi^2}{1+\mathcal B}.
$$
Here the hypotheses are translation invariance, ferromagnetic Ising spins at zero field and finite total coupling. In their notation $|J|=2\sum_i J_i$ and the denominator for Ising spins is $1+2\beta |J| B_0$, with $B_0=\mathcal B$ by their (1.4) at the given inverse temperature. The resulting constants can be uniform on the stated compact sets. For the related upper differential inequality $\chi'\le 2(\sum_i J_i)\chi^2$ see [Currents §4](current.md).

One can also pass the differential bound from periodic boxes by integration. On a compact subcritical interval take a fixed radius $l$ with $\Phi_l\le q<1$ at its upper endpoint by exponential decay, hence throughout. In a torus of side larger than $2l+2$ use [Currents (2)](current.md) with this cube. Summing gives $\chi_T\le\chi_l/(1-q)$. For the torus sum $T_T(n)$ over distances at least $n$ in the periodic sup norm, it gives $T_T(n)\le q T_T(n-l-1)$ for $n>l$ by the triangle inequality. Thus local convergence by uniqueness implies convergence of the full susceptibilities and bubbles, with uniform tail bounds. Integrate the torus inequality over any such interval and pass to the limit by domination. The resulting infinite-volume integrands are continuous by the same bounds, and differentiability follows from [Currents §4](current.md).

For completeness $\mathcal B\le C\sqrt\chi$ follows from integrating $\min(\chi^2,C |p|^{-4})$ in three dimensions. Integrating the two differential inequalities to the divergent susceptibility at criticality gives
$$
 c/t\le\chi(\beta)\le C/t^2. \tag{2}
$$
This is the $s=3/2$ case of [Aizenman and Fernández, Lemma A.1](https://webspace.science.uu.nl/~ferna107/papers/_86_Aiz_Fern_highd.pdf#page=50) for the upper bound. In particular all lengths diverge uniformly by the one-frequency estimate in [Planes §5](planes.md).

By (1) and $\mathcal B\ge1$ we have
$$
 \frac{d\log\chi}{d\beta}\ge c Z(\beta).
$$
Integrate between $\beta$ and $\beta+t/2$. The lengths are nondecreasing by Griffiths. Equation (2) at the two endpoints gives
$$
 \boxed{\quad c\sqrt\chi\le \xi_i\le Z
 \le \frac C t\log\frac{\chi(\beta+t/2)}{\chi(\beta)}
 \le \frac {C'}t\log(C'/t).\quad} \tag{3}
$$
In particular for every nonzero integer direction $b$ the disordered length powers obey
$$
 \tfrac12\underline\gamma\le\underline\nu_b\le
 \min(1,\tfrac{25}{26}\underline\gamma),\qquad
 \tfrac12\overline\gamma\le\overline\nu_b\le
 \min(1,\tfrac{25}{26}\overline\gamma).
$$
For the additional factors $25/26$ and the extension to $b$, see [Planes §§4–5](planes.md). For example if $\underline\gamma=2$ at a given shape then every directional length exponent exists there and equals one. We make no assertion that this premise holds for any shape.

## 3. Locating the transition without a critical input

For the free cube $\Lambda_R=[-R,R]^3\cap\mathbb Z^3$ set
$$
 \Phi_R(\beta,J)=\sum_{x\in\Lambda_R,\ y\notin\Lambda_R,\ x\sim y}
 \tanh(\beta J_{xy}) G_{\Lambda_R}(0,x).
$$
This is the finite-set function in [Duminil-Copin and Tassion §2](https://arxiv.org/pdf/1502.03050). It increases strictly from zero to the number of crossing edges. Let $\alpha_R(J)$ be the unique root $\Phi_R=1$. The cut inequality $\chi-\chi_R\le\Phi_R\chi$ below gives $\Phi_R(\beta_c,J)\ge1$ by taking $\beta\uparrow\beta_c$ at fixed $R$, since $\chi_R$ is bounded and $\chi$ diverges. Thus $\alpha_R\le\beta_c$. From reflection and subadditivity as in [Planes §2](planes.md), $G(x)\le e^{-\|x\|_\infty/Z}$, so
$$
 \Phi_R(\beta,J)\le C R^2 e^{-R/Z(\beta)}.
$$
Set $t=A\log^2(R)/R$. For a sufficiently large fixed $A$, (3) gives $R/Z(\beta_c-t)>4\log R$ for all large $R$. Thus
$$
 0\le\beta_c(J)-\alpha_R(J)\le C\frac{\log^2 R}{R}. \tag{4}
$$
One can even use the threshold $1/2$, or any fixed threshold in $(0,1]$. No rate of approach of the directional derivatives to a normal of the critical surface has been assumed.

For the centered finite susceptibility $\chi_R$ and plane sum $B_{i,R}$ the cut inequality in [Currents §2](current.md) gives
$$
0\le \chi-\chi_R\le\Phi_R\chi,\qquad
0\le B_i-B_{i,R}\le\Phi_R B_i.
$$
For the second bound the sum of exterior-source correlations into the specified plane is at most $B_i$, by the upper plane profile. Consequently for $t=2^{-n}$ and $R=\lceil n^3/t\rceil$, at any subcritical distance between $t/2$ and $2t$ both relative errors are $O(e^{-c n^2})$. The same cube locates the critical point to within $O(t/n)$ by (4). This error control is used in the [comparison of two fixed shapes](comparison.md).
