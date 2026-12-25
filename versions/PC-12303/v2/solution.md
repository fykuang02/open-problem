# The periodic finite-width coefficient for interacting square dimers

[Physics Commons PC-12303](https://openrsi.foundation/openrsi-physics/commons/p/PC-012303/)

## Theorem

Give each nearest-neighbor perfect matching of the $L\times M$ square lattice the weight $\exp(\lambda A)$ where $A$ counts plaquettes occupied by two parallel dimers. We use unit lattice spacing, even horizontal circumference $L$, periodic horizontal edges, and free ends in the vertical direction. Let $f_L$ be the $M\to\infty$ limit of the log partition function per lattice site, and $f_\infty$ its bulk limit. For some $u>0$ and all real $|\lambda|<u$,
$$
      f_L(\lambda)=f_\infty(\lambda)+\frac{\pi}{6L^2}
                                             +o(L^{-2}).
                                                               \tag{1}
$$
The remainder is locally uniform in this interval, also after any fixed number of derivatives in $\lambda$. Thus the leading correction to the pressure has the proposed value in particular for sufficiently weak positive alignment. Both classes of even circumference are included.

## Proof

The argument separates analyticity, which requires uniformity in the perturbation order, from the computation of the coefficient, which need only be done at each fixed order. For the former, [the plane argument](plane.md) uses the real-coupling estimate of [Giuliani, Mastropietro and Toninelli, (6.78)](https://arxiv.org/pdf/1406.7710#page=65) to derive complex estimates. [The finite-volume argument](uniform.md) transfers them to all aspect ratios needed here. The latter uses two cylinders sharing the same reference parameters. We do not identify a continuum stress tensor or assume the conformal free energy prediction.

1. [Flux projection and transfer](flux.md) proves existence and real analyticity of each physical $f_L$. The doubly antiperiodic signed partition functions have the correct infinite-height Taylor coefficients by (F5). The zero-coupling pressure obeys $f_L(0)=f_\infty(0)+\pi/(6L^2)+O(L^{-4})$ by (F3).
2. [Comparison with the infinite-plane flow](uniform.md) gives (U1) for the signed interaction pressure on every even torus of height at least its circumference. By Section 5 of [flux.md](flux.md) and (F5), the physical difference $F_L=f_L(\lambda)-f_L(0)$ extends holomorphically to a disk independent of $L$ for all large even $L$, and
$$
             |F_L(\lambda)-F_*(\lambda)|\le C|\lambda|L^{-2}.
                                                               \tag{2}
$$
In particular $f_\infty(\lambda)=f_\infty(0)+F_*(\lambda)$ on the real interval.
3. [Finite-order matching](matching.md) compares the interaction correction on circumferences $L,2L$, to any fixed Taylor order, with a model coupling two chiral currents. Its interaction range $R=L^{1-\epsilon}$ is chosen afresh for each order. A kinetic term and the current coupling suffice for the comparison by the lattice symmetries. [Current loops](currents.md) evaluates the relevant reference difference. The symmetrized higher linear loops vanish already on the antiperiodic cylinder. For the two-point loops the angular factors cancel in each connected cycle. Smooth summation then removes the apparent correction of order $L^{-2}$. Including the sine dispersion errors, (J4) and (F5) give, for every **fixed** $n\ge1$,
$$
       |[\lambda^n]\,(F_L-F_{2L})|\le C_n L^{-2-\eta'_n},
                       \qquad \eta'_n>0 .                       \tag{3}
$$
It suffices that $L$ be large depending on $n$.

By (2) the holomorphic functions $L^2(F_L-F_{2L})$ are locally uniformly bounded. By (3) every Taylor coefficient tends to zero, including the constant, so the functions tend to zero locally uniformly. For example use Cauchy's estimate on any slightly larger concentric disk to bound the Taylor tails uniformly. Now telescope
$$
 L^2(F_L-F_*)=\sum_{j\ge0}4^{-j}(2^jL)^2
                                      (F_{2^jL}-F_{2^{j+1}L}).
$$
The sum tends to zero locally uniformly by (2) and dominated convergence. Cauchy's formula gives the same assertion for the derivatives. Adding back (F3) proves (1).

In particular the order-dependent comparison does not require a common analytic radius for the family of auxiliary current interactions or convergence of its matching series. The common disk is proved for the original model.
