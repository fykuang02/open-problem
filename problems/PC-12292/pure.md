# Normalization of the reference fields

Use the critical nearest-neighbor model in the same discretized rectangle with the same boundary condition. Write $X_i$ for a product of neighboring spins at a bond tending to $x_i$, with either orientation. For orientations differing along a sequence, the limit below is the same on every subsequence of fixed orientations.

We use [Chelkak, Hongler and Izyurov, *Correlations of primary fields in the critical Ising model*, Theorems 1.2–1.3 and (1.8)–(1.9)](https://arxiv.org/pdf/2103.10263#page=8), abbreviated CHI. The rectangle is a simply connected domain in their sense. Lattice rectangles with sides converging to the four prescribed sides converge in the Carathéodory sense. There is one boundary component, with the same homogeneous free or fixed prescription. In [CHI Section 2.1](https://arxiv.org/pdf/2103.10263#page=12) the boundary consists of the dual edges crossing the bonds between variable and exterior vertices. The same crossing bonds are deleted on free arcs and retained at a fixed exterior. We use the specified sign prescription in Theorem 1.3, conditioning on that sign where necessary. These approximations have the required matching of boundary components and arcs in [CHI, Definitions 3.1–3.2](https://arxiv.org/pdf/2103.10263#page=25). The same argument works for the usual approximations of finitely many nondegenerate plus, minus and free arcs with convergent endpoints and no additional switches. The lattice can be rotated rigidly to their embedding. A corner is permitted, and all insertions remain in the interior at positive mutual distances.

In their notation $\delta$ is half a face diagonal, hence $\delta=a/\sqrt2$ for side length $a$. Their [lattice energy on p. 6](https://arxiv.org/pdf/2103.10263#page=6) is $\sqrt2(X_i-1/\sqrt2)$, and their matching constant is $C_\epsilon=2/\pi$. Therefore for all subsets $S$ of energy points, using the continuum normalization of CHI,
$$
 \lim_{a\to0}a^{-|S|}\mathbb E_0\prod_{i\in S}(X_i-1/\sqrt2)
    =\pi^{-|S|}\left\langle\prod_{i\in S}\epsilon(x_i)
                                      \right\rangle_{\Omega,B}.
 \tag{P1}
$$
An empty product has value one. Here $B$ denotes the boundary prescription. The coefficient per insertion is $(\delta/a) C_\epsilon/\sqrt2=1/\pi$.

The expectation subtracted in the question is the actual domain expectation. Expand each difference as $(X_i-1/\sqrt2)-\mathbb E_0(X_i-1/\sqrt2)$ and apply (P1) to every subset and every removed factor. The pure answer is
$$
 \mathcal E_{\Omega,B}(x_1,\ldots,x_m)
 =\pi^{-m}
 \left\langle
 \prod_{i=1}^m\left(\epsilon(x_i)-
                \langle\epsilon(x_i)\rangle_{\Omega,B}\right)
 \right\rangle_{\Omega,B}.                                      \tag{P2}
$$
The expansion still contains products of lower correlations. This is a centered product and in general differs from a connected cumulant. Each term has conformal factor $\prod_i |f'(x_i)|$ by the covariance of the CHI field ([Definitions 5.24 and 5.26](https://arxiv.org/pdf/2103.10263#page=59)), with the boundary data transported by the conformal bijection $f$. No derivative at a corner is involved.

If uncentered spins $\sigma_z$ are included at additional distinct bulk points, the same subset expansion applies with a factor $2^{-1/16}C_\sigma$ for each lattice spin divided by $a^{1/8}$ and with conformal exponent $1/8$ at its position. As above, only the bond products are individually centered.
