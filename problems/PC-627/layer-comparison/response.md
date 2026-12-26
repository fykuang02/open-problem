# The field derivative of the covariance matrix

Here is a second consequence of the same signed-field argument. It gives a probability measure on frequencies for the response at a fixed magnetization and a lower bound on changes of local bond energies. We use a transitive periodic nearest-neighbour ferromagnet with sides at least three with spins $\pm1$ and uniform field $h>0$. Let $m=m(h)$, $\chi_h=m'(h)$ and let $C_h$ be the **connected** spin covariance matrix. Write $N_T$ for the number of sites.

## 1. Order of connected covariances

In the order of positive semidefinite matrices,
$$
 -\partial_h C_h\succeq0.                                      \tag{1}
$$
This is already a direct consequence of [Ding, Song and Sun, Theorem 1.1, (1.3)](https://arxiv.org/pdf/2107.09243#page=2) for a finite ferromagnet with arbitrary nonnegative site fields $H$. Write $m_x(H)$ for the mean and $C(H)$ for the covariance. Spin flip and their inequality give $m_x(H+tv)+m_x(H-tv)\le 2m_x(H)$ for every real $v$. Differentiating twice at zero and commuting pressure derivatives gives $Q_x=-\partial_{H_x}C(H)\succeq0$. Summing in $x$ proves (1) for a uniform field.

One can retain a rank-one lower bound. The $x$ column of $Q_x$ equals $2m_x C e_x$ by differentiating $C_{xx}=1-m_x^2$ and commuting derivatives, where $e_x$ denotes the coordinate vector at a site. Cauchy–Schwarz for this positive form gives
$$
 Q_x\succeq\frac{2m_x}{1-m_x^2}C e_x e_x^\top C .
$$
For $m_x=0$ use positivity alone. All fields are finite. In particular on a transitive graph in uniform field $-\partial_h C_h\succeq 2m C_h^2/(1-m^2)$.

Alternatively, to see (1) using just the ghost argument, on the subspace perpendicular to the constant vector take $W=v\cdot\sigma$. With the ghost of [the comparison proof](order.md), $\langle W\sigma_g\rangle=0$ by transitivity. Differentiating the ghost bonds in unison and applying (3) there gives
$$
 \partial_h(v^\top C_h v)
 =\sum_x\operatorname{Cov}(W^2,\sigma_x\sigma_g)\le0.
$$
The constant vector is an eigenvector of $C_h$ with eigenvalue $\chi_h$, which decreases by GHS. Its orthogonal complement is invariant for every $h$, proving (1). The assertion on the complement uses the maximum of each covariance under signed field tilts in the enlarged graph, as in [Ding, Song and Sun](https://arxiv.org/pdf/2107.09243#page=2). It does not follow from the entrywise GHS inequalities alone.

Define
$$
 f_h=-\frac{\partial_h C_h}{2m\chi_h}.
$$
It has diagonal one since $C_h(x,x)=1-m^2$, it is positive semidefinite, and its entries are nonnegative by GHS. On a translation-invariant torus $f_h(0,x)=\sum_k\mu_h(k)\cos(k\cdot x)$, where the Fourier eigenvalues divided by $N_T$ give a probability measure $\mu_h$. For the raw correlation $G_h(0,x)$,
$$
 \partial_h G_h(0,x)=2m\chi_h(1-f_h(0,x)).
$$
At fixed magnetization $v\in(0,1)$ let $h_K(v)$ be its unique field as a function of the edge couplings $K$. Each positive direction contributes one bond per site, so differentiating $m$ in $K_i$ is the same as differentiating $G_h(0,e_i)$ in $h$ by equality of mixed pressure derivatives. Therefore
$$
 \boxed{\quad\partial_{K_i}\frac{h_K(v)}v
   =-2(1-f_h(0,e_i))=-2\sum_k(1-\cos k_i)\mu_h(k).\quad}        \tag{2}
$$
The finite-volume limit as $v\downarrow0$ on the left is the directional derivative of $1/\chi_0$ by analytic inversion at zero field. Thus (2) extends the zero-field inverse-susceptibility response to every magnetization level.

On an arbitrary differentiable path of positive nearest-neighbour couplings, (2) integrates with respect to the signed coefficients $\dot K_i$. Uniform scaling gives a one-sided estimate. At two normalized critical shapes the signs generally differ. A bound on each $1-f_h(0,e_i)$ separately does not control the cancellation in the integral.

## 2. A quantitative restriction from critical correlations

By integrating (1), the kernel
$$
 F_h=(C_0-C_h)/m^2
$$
is positive semidefinite with diagonal one. At every fixed field the conclusion passes to the infinite nearest-neighbour model at a critical shape by local uniqueness at zero and positive field. In the following $G$ is the critical zero-field correlation, $m=M(h)$ and $G_h$ is the raw critical correlation in field $h$. Let
$$
 a(x)=1-F_h(0,x)=\frac{G_h(0,x)-G(x)}{m^2},\qquad a_i=a(e_i).
$$
These numbers lie between zero and one by GKS and GHS. On finite tori coordinate sign flips preserve $F_h$, so averaging its Fourier representation over all coordinate flips replaces each cosine by $\prod_i\cos(k_i x_i)$. Since $1-\prod z_i\le\sum(1-z_i)$ on $[-1,1]$ and $1-\cos(nu)\le n^2(1-\cos u)$, passage to the limit gives
$$
 a(x)\le\sum_i x_i^2 a_i .                                     \tag{3}
$$
Each $a_i$ is strictly positive. Otherwise (3) would force $G(ne_i)=G_h(0,ne_i)\ge m^2$ at all distances by FKG, contrary to the finiteness of the critical superlevel counts in [Field counts (6)](field-counts.md).

The box $|x_i|\le1/\sqrt{6a_i}$ lies in $\{G\ge m^2/2\}$ by (3) and $G_h(0,x)\ge m^2$. Each coordinate interval contains at least $1/\sqrt{6a_i}$ integers. Consequently for $N(s)=\#\{x:G(x)\ge s\}$,
$$
 \boxed{\qquad \prod_i [G_h(0,e_i)-G(e_i)]\ge
        \frac{m^6}{216\,N(m^2/2)^2}.\qquad}                     \tag{4}
$$
This joint constraint uses no permutation of the three couplings. For example the weak cubic bound on $N$ yields a lower bound of order $m^{18}$ on the product. If the isotherm exponent exists with $\delta>3$, [Field counts (1)](field-counts.md) gives $N(m^2/2)=m^{-(\delta+1)+o(1)}$, giving a count-based lower bound of $m^{8+2\delta+o(1)}$ when $\delta<5$. The estimate is one-sided and does not force a common power across shapes.

A complementary estimate at positive field comes directly from the endpoint terms. GKS gives
$$
 \partial_h G_h(0,e_i)\ge 2m(h)(1-G_h(0,e_i))
$$
on a transitive torus, by retaining just the two endpoint spins in the derivative. For bounded couplings and $h\le1$ the last parenthesis is bounded below by a positive constant, by conditioning on all spins except one endpoint. Concavity gives $m(u)\ge u m(h)/h$ on $[0,h]$. Integrate and take the critical limit to obtain $G_h(0,e_i)-G(e_i)\ge c_J hm(h)$ separately for each axis. When $\delta<5$ exists, the product of these three elementary bounds is stronger in powers of $m$ than (4). The geometric content of (3)–(4) is their dependence on zero-field correlation counts.
