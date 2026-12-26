# PC-13504 · Charge spreading and a bound on simultaneous droplet resonances at every order

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013504/) · [Code](check.py) · [Output](check_output.txt) · [Research log](log.md)

In a specified diffusive Gaussian model the Coulomb and gated cases have different hopping tails. For Coulomb spreading a simultaneous rearrangement cannot cancel its entire long-distance cost by moving many droplets in concert. I prove a bound in terms of the **best matching** of lost and gained sites, then sum direct resonances touching a given site over **all** numbers of moved droplets for an explicit class of connected amplitudes. The estimate works from the randomly selected classical ground configuration. It controls one stage of a localization argument. Sequences of virtual transitions and a conducting or localized quantum ground state are separate questions.

## 1. A neutral-source specialization

[Spivak and Kivelson, Eqs. (34)–(36) and Appendix B](https://arxiv.org/pdf/cond-mat/0510422#page=46) use an instantaneous energy estimate and point to the spreading-action method of [Levitov and Shytov, Eq. (9)](https://arxiv.org/pdf/cond-mat/9501130#page=6). I specialize the latter kernel to an instantaneous **spatially neutral** transfer, rather than the temporally separated source used in their bias calculation. This is a model assumption on the space and time structure of the event. It retains charge diffusion and the field energy. I do not multiply the resulting amplitude by another hydrodynamic power law.

Use hard-core bosons at half filling in finite even boxes of $\mathbb Z^2$ with spacing of order $L_B$, independent uniform site energies in $[-W,W]$, and diagonal pair repulsion $V_0/|x-y|^3$, $V_0>0$. The resonance bound permits any deterministic diagonal interaction. A move removes the occupied set $X$ and fills the empty set $Y$, $|X|=|Y|=p\ge1$, with signed unit measure $\nu=\sum_{x\in X}\delta_x-\sum_{y\in Y}\delta_y$. Let $Q=\Delta n L_B^2$ count elementary charges. Define the dimensionless coupling $\lambda=c_0(\rho e^2/h)Q^2>0$ with a fixed normalization factor $c_0$.

Take constant sheet conductivity $\sigma$, diffusion coefficient $D$ and an ultraviolet completion by the Brillouin square $\mathcal B=[-\pi,\pi]^2$. Put $q=|\mathbf q|$, $\widehat\nu(\mathbf q)=\sum_x\nu_x e^{i\mathbf q\cdot x}$. With the instantaneous source the positive-frequency integral of the quadratic kernel is

$$
\int_0^\infty \frac{U(q)\,d\omega}
{(\omega+Dq^2)(\omega+Dq^2+\sigma q^2 U(q))}
=\frac{\log(1+\sigma U(q)/D)}{\sigma q^2}.
$$

Use this as a zero-temperature dressing prescription. With factors absorbed into $\lambda$, the amplitude multiplier is $e^{-S(\nu)}$, where

$$
S(\nu)=\lambda\int_{\mathcal B}
 |\widehat\nu(\mathbf q)|^2\frac{L(q)}{q^2}\frac{d^2\mathbf q}{(2\pi)^2},
\quad L(q)=\log(1+\sigma U(q)/D).
$$

Neutrality makes this finite. The Coulomb model has $L(q)=\log(1+\kappa/q)$, fixed $\kappa>0$, while a short-range screened model has $L(q)=L_0+O(q)$ with $L_0>0$ and bounded positive kernel away from zero. A different frequency cutoff bounded away from zero changes the integrated kernel near zero by at most $O(U(q))$, preserving the following leading single-hop terms.

For a single hop of length $R\gg1$, angular integration in the inscribed disk gives $(\lambda/\pi)\int_0^\pi (1-J_0(qR))L(q)dq/q$ up to a bounded multiple of $\lambda$. Use $1-J_0(z)=O(z^2)$ at zero and $J_0(z)=O(z^{-1/2})$ above one. Replacing the parenthesis by $\mathbf 1_{q>1/R}$ costs $O(1+\log R)$ inside the integral for Coulomb and $O(1)$ for screened interactions. Thus

$$
S_1(R)=
\begin{cases}
(\lambda/2\pi)\log^2 R+O(\lambda\log R),&\text{Coulomb},\\
(\lambda L_0/\pi)\log R+O(\lambda),&\text{screened}.
\end{cases}
$$

In the screened model the direct amplitude sum for a constant bare hop diverges for $\lambda L_0/\pi\le2$, including the marginal logarithm, while in the Coulomb model it converges for every positive $\lambda$. The former summability boundary scales as $Q^{-2}$ at fixed $L_0$. This is not a phase boundary.

## 2. A many-site lower bound without independent-hop factorization

For the Coulomb kernel there exists $c_\kappa>0$ such that

$$
S(\nu)\ge c_\kappa\lambda\min_{\pi:X\to Y}
\sum_{x\in X}\log^2(1+|x-\pi(x)|),
\tag{1}
$$

where the minimum is over bijections. The constant is independent of $p$ and geometry. Using an assigned trajectory of labelled particles in place of this minimum would miss cancellation.

**Multiscale counting.** Rotate a nested grid of squares of sides $\ell_j=2^{j-1}$ for $j\ge0$ by a uniform angle and give it a translation uniform modulo each scale. One construction starts with a uniform shift modulo $\ell_0$ and at each doubling adds independent fair bits times the preceding side to each shift coordinate in the grid frame. Coarse lines remain fine lines. The probability that any two fixed sites are separated at scale $j$ tends to zero, so almost surely a finite set ultimately shares a square.

Cancel opposite signs within each square, passing the surplus to its parent. The finest squares contain at most one point. If $U_j$ is the number of unmatched positive sites after level $j$, then $2U_j=\sum_C|\nu(C)|\le\sum_C\nu(C)^2$, using integrality. A pair first matched at level $k\ge1$ costs at most $C k^2$ in (1). Charge this to the earlier levels via $\sum_{j<k}(j+1)\ge k^2/2$. Averaging over grids gives an upper bound on the minimum in (1) by

$$
C\sum_{j\ge0}(j+1)\mathbb E\sum_C\nu(C)^2 .
\tag{2}
$$

**Spectral comparison.** Translation averaging at side $\ell$ amounts to integrating the squared mass in a translated square divided by $\ell^2$. By Plancherel the multiplier on $\mathbb R^2$ is $\ell^2\prod_{i=1}^2\mathrm{sinc}^2(\ell q_i/2)$ in the grid frame, with $\mathrm{sinc}(u)=\sin(u)/u$. Rotation averaging bounds this by $C\ell^2/(1+\ell q)^3$. Indeed on the angular sector $[0,\pi/4]$ and $\ell q\ge1$ the first factor costs $C/(\ell q)^2$, while the second has integral at most $C/(\ell q)$ by splitting at angle $1/(\ell q)$. The remaining sectors follow by symmetry.

Summing these bounds with weights $j+1$, splitting at $\ell_j q=1$, gives $C(1+\log(1/q))/q^2$ for $q\le1$ and $C/q^3$ above one. Fold the integral onto $\mathcal B$ by periodicity of $\widehat\nu$. All translated copies other than the central square add a bounded multiplier by summability of $|k|^{-3}$ on the two-dimensional lattice. Hence (2) is bounded by $C_\kappa S/\lambda$, proving (1).

## 3. An all-order direct resonance bound

Specify bare simultaneous amplitudes, before the above dressing, by the bound

$$
|T_0(X,Y)|\le W b^p[{\cal T}(X)+{\cal T}(Y)],
\qquad {\cal T}(X)=\sum_{\text{trees }T\text{ on }X}
\prod_{(i,j)\in T}K(i-j),\quad K(z)=(1+|z|)^{-3}.
$$

Here $b$ is a dimensionless local tunneling scale and a singleton has tree sum one. For example one may take real negative matrix elements saturating this bound. It permits arbitrary source-to-target range and imposes summable connections within one side of a higher-order event. This is an additional connected-amplitude hypothesis, not an estimate on the full perturbation series of the original Hamiltonian. Define

$$
H_\lambda=\sum_{z\in\mathbb Z^2}e^{-c_\kappa\lambda\log^2(1+|z|)},
\qquad K_1=\sum_z K(z).
$$

For $b e K_1 H_\lambda<1$, the expected total number of resonant direct moves involving a specified site is bounded uniformly in the box. A move is resonant if its increase of diagonal energy from the fixed-number classical ground configuration is at most $|T_0|e^{-S}$.

To check disorder dependence fix $X,Y$ first and condition on all site energies except one in $X$. Among configurations occupying that site the minimizing configuration is fixed almost surely, since the last random variable adds the same constant to all of them. If the move is possible from the actual minimum, it starts in this branch. Its energy change has slope $-1$ in the last variable. Thus the probability is bounded by the deterministic amplitude bound after dressing divided by $W$, even discarding the branch-selection restriction. This avoids treating the selected ground configuration as independent of its disorder.

By (1) the dressing is at most the sum over bijections of products of the single-distance weights defining $H_\lambda$. Anchor a removed site. For the tree on $X$, order the $p-1$ remaining sources and divide by $(p-1)!$. Summing the matched targets independently costs $H_\lambda^p$. Summing the source coordinates from leaves to root costs $K_1^{p-1}$ per labelled tree. For the tree on $Y$ first sum the target matched to the anchor, grow the target tree, and then sum the other sources against their matched targets. The bound is identical. Dropping exclusions only enlarges either sum. Anchoring an added site gives the same count. By the labelled-tree formula the final upper bound is

$$
4\sum_{p\ge1}\frac{p^{p-2}}{(p-1)!} b^p H_\lambda^p K_1^{p-1},
$$

with singleton factor one. The root test proves the claim. Moreover every fixed polynomial moment of the minimum possible **maximum** matching distance is summable under the same strict condition. Insert the sum of the corresponding powers of matched distances in the bijection bound. One $H_\lambda$ becomes its finite moment, at a cost of a factor $p$. This controls transport of net droplet occupation, not spatial separation between widely separated local rearrangements.

Shell counting and completing the square give $\log H_\lambda=O_\kappa(1/\lambda)$ at small $\lambda$. Thus for exponentially small $b$ a sufficient regime is $\lambda>C_\kappa/\log(1/b)$ with a sufficiently large constant. It is a scale for suppression of direct resonances, not a prediction of the critical resistance. Even a finite expected number per site allows percolation. Neither multi-time coherent paths nor a self-consistent bath response in the full microemulsion have been controlled.

## 4. A zero-temperature many-body stiffness bound

For a periodic version of the Coulomb model the same estimates control a response of the **full quantum ground state**, including virtual mixing. The energy curvature with respect to a dimensionless flux is at most order $W b^2(1+|\log b|)$ after disorder averaging at fixed $\lambda$ and small $b$, uniformly in size. This still permits a positive stiffness.

Use an even square torus of side $L$, shortest periodic distances in $K$, and define the action by the infimum of the planar neutral-source action over lifts of all event sites to $\mathbb Z^2$. This choice permits arbitrarily favorable images. Inequality (1) persists with shortest distances since it holds for every lift. Take negative real hopping terms at zero flux, with deterministic nonzero singleton amplitudes connecting the configuration graph. For an unordered event write its term as

$$
-a_e(e^{i\phi R_e/L}U_e+e^{-i\phi R_e/L}U_e^\dagger),
$$

where $U_e$ is the hard-core partial isometry from $X$ to $Y$, and $a_e\ge0$ satisfies the dressed bound above and is independent of site energies. To specify the winding convention, use a matching minimizing the largest shortest distance, and take $R_e$ to be the sum of signed horizontal displacements along those shortest paths, reversing signs for the reverse transfer. This is compatible with large gauge transformations since $R_e$ modulo $L$ is the change of total horizontal coordinate. Denote the minimax distance by $d_e$, so $|R_e|\le p d_e$.

For any fixed $b_0$ strictly inside the convergence range of Section 3 and $0<b\le b_0$, the same counting proof with the deterministic amplitude bounds gives

$$
\sup_i\sum_{e\ni i} a_e(1+R_e^2)\le C_\lambda W b.
$$

Indeed the torus kernels have no larger summed norms or second moments than the lattice ones. The extra polynomial factors in $p$ preserve convergence. Constants can depend on $b_0$. In particular the total norm of all terms changing occupation at a specified site is at most $v=C_\lambda W b$.

Condition on the other random energies and split the Hamiltonian at zero flux into the sectors of occupation of site $i$. The two diagonal block minima are $E_0$ and $E_1+\epsilon_i$, with $E_0,E_1$ independent of $\epsilon_i$. The true minimum lies below or at the lesser block minimum. In the ground-state eigenvalue equation the block of larger minimum is therefore invertible after subtracting the true energy, with inverse norm at most $1/|E_1+\epsilon_i-E_0|$ except at a single tie point. The norm of the ground-state component in this block is at most

$$
\min\{1,v/|E_1+\epsilon_i-E_0|\}.
$$

For every event changing $i$, $|\langle U_e\rangle|$ is bounded by this quantity, because it maps between the two blocks with norm one. The uniform integral is largest for a centered tie and is bounded by $(v/W)[1+\log(W/v)]$ for $v<W$. This estimate uses the exact interacting ground state of each block.

Let $F_L(\phi)$ be the ground energy. At zero flux the ground state can be taken positive and is simple by connectivity. Taking absolute values of amplitudes gives the lower bound below, and the zero-flux trial state gives the upper bound:

$$
0\le F_L(\phi)-F_L(0)
\le 2\sum_e a_e\langle U_e\rangle[1-\cos(\phi R_e/L)]
\le \frac{\phi^2}{L^2}\sum_e a_e|\langle U_e\rangle|R_e^2 .
$$

Taking the curvature at zero in finite volume, averaging and summing the incidence bound over $L^2$ sites proves

$$
0\le\mathbb E\, F_L''(0)\le C'_\lambda W b^2(1+|\log b|).
$$

The result controls twist sensitivity for this explicit periodic prescription. It neither identifies a finite-disorder threshold nor equates the stiffness with the dissipative sheet conductance.

## Verification

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The script integrates the spreading kernel independently, tests the two single-hop logarithmic powers with a circular cutoff, verifies sign cancellation on neutral rearrangements, exhaustively compares the tree and matching count on a small lattice, and checks the block and flux inequalities in a finite hard-core example.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
