# PC-4267 · Sharpening a transverse spin exponent bound for Hubbard stripe tests

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-004267/)

[Xiao et al., discussion on page 11](https://arxiv.org/pdf/2202.11741#page=11) describe the alternatives of commensurate charge order and an intermediate algebraic phase, and ask whether spin correlations might also be algebraic. Here is a necessary condition on the latter scenario. It applies to the unpinned periodic nearest-neighbor square Hubbard model of the question, $U=8t$, density $7/8$, at every fixed $T>0$. Use the Gibbs trace at fixed total particle number, summing spin sectors, or a spin-symmetric grand-canonical trace.

[Koma and Tasaki, Eq. (6) and footnote 9](https://arxiv.org/pdf/cond-mat/9709068) already give a two-dimensional transverse spin bound $|x-y|^{-\alpha f(\beta)}$ at every density and finite temperature for sufficiently large distances, with $f(\beta)\sim1/\beta$ at low temperature. Their printed nearest-neighbor $\alpha=1/(2\pi t)$ gives about $0.16\,T/t$ in that limit. Their bound applies to $\langle S^1_xS^1_y+S^2_xS^2_y\rangle$ under the stated field hypothesis, including zero field. In the present spin-symmetric ensemble this equals $\langle S^+_x S^-_y\rangle$. Thus the lower bound on an algebraic spin exponent proportional to temperature was already known. The change here is quantitative.

**Improved coefficient.** Uniformly in the side and in the separation $r$ measured with torus distance, one has
$$
|\langle S^+_x S^-_y\rangle|\le C_T(1+r)^{-\gamma},
\qquad \gamma=0.653\,T/t.
\tag{1}
$$
The same exponent works for a Cartesian spin component by symmetry. It applies to any modulation wave vector. In particular an algebraic spin envelope with nonvanishing peaks requires $\eta_s\ge\gamma$, allowing subpower corrections. We use the [Koma–Tasaki complex rotation method](https://arxiv.org/abs/cond-mat/9709068), with a spatially resolved free-fermion kinetic bound and a noncircular trial profile. The same argument controls the fourth moments needed to test a quadratic description of charge order.

For an intermediate comparison, the bondwise kinetic norm bound in (3) below is $2t\sum_e(\cosh\nabla_e\phi-1)$. Two disjoint circular log profiles with opposite signs and slopes of magnitude $\lambda$ have total squared-gradient sum $4\pi\lambda^2\log r+O_\lambda(1)$. This follows by summing $|\nabla\log|x||^2=|x|^{-2}$ on lattice annuli with bounded inner cutoff. The discretization errors of order $|x|^{-3}$ and fourth powers are summable, and the outer cutoff contributes bounded error. Optimizing $4\lambda-4\pi\beta t\lambda^2$ gives $1/(\pi\beta t)$, about $0.32\,T/t$. This comparison is distinct from the constant printed in their footnote. Section 2 improves the bondwise estimate.

## Implications for two possible spin-charge relations

Take stripes normal to $x$, charge wave vector $Q=(\pi/4,0)$ and one spin satellite $P=(\pi+\pi/8,\pi)$, so $2P=Q$ modulo reciprocal vectors. The other orientation follows by symmetry.

* In a single Gaussian sliding mode with charge field proportional to $e^{i\theta}$ and the spin satellite proportional to $e^{i\theta/2}$ times an orientation giving **no additional decay**, one would have $\eta_s=\eta_c/4$ by the Gaussian characteristic function. Consequently $\eta_c\ge2.612\,T/t$ is necessary for this specific scaling hypothesis. For the [ordinary eight-state clock benchmarks](https://arxiv.org/abs/2205.02642) $\eta_c=1/4$ and $1/16$, this requires respectively $T/t\le0.09572$ and $T/t\le0.02393$ (rounded up). A half phase needs an accompanying sign convention for the spin direction. The test concerns the predicted correlation exponent alone. Independent spin fluctuations can evade the equality.
* For a square block of side $R$ let $C_R$ be the normalized Fourier average of $n_x-7/8$ at $Q$, and $\mathbf M_R$ the normalized Fourier average of $\mathbf S_x$ at $P$. Normalize each sum by $R^2$. For $0<\gamma<1$,
  $$
  \left\langle|\,\mathbf M_R\cdot\mathbf M_R\,|^2\right\rangle
       \le C_T R^{-2\gamma},\quad |X|^2=X^\dagger X .
  \tag{2}
  $$
  Thus if $\langle|C_R|^2\rangle=R^{-\eta_c+o(1)}$ with $\eta_c<2\gamma$, any bounded coefficient times the square of the block spin amplitude is negligible in relative mean-square norm. For example at the clock locking exponent $1/16$ this happens when $T/t>1/(32\cdot0.653)$ in this range. It always happens in true charge order at positive temperature in this range. This tests a relation between **block averages**. It allows a local composite of two nearby spins to order.

These statements leave open a spin sector with faster algebraic decay or finite correlation length. Neither the emergence of the clock theory nor the actual transition temperature is assumed in the bounds. The reported inequality $T_c/t<0.1$ alone cannot decide these tests. Any positive spin exponent bound already obstructs a nondecaying spin amplitude in the single-phase hypothesis. The factor $2.612$ and the displayed clock thresholds require the larger coefficient here. The block test uses the additional four-point estimate, which cannot be inferred from a two-point bound alone. Its numerical exclusion range $\eta_c<1.306\,T/t$ uses the improved coefficient, whereas exclusion at $\eta_c=0$ only needs a positive decay exponent in that four-point estimate.

## 1. Removing the anti-Hermitian term

For a real function $\phi$ conjugate by $\exp[-\sum_z\phi_z(n_{z\uparrow}-n_{z\downarrow})]$. The operator $S^\pm_z$ acquires $e^{\mp2\phi_z}$. Write the transformed Hamiltonian as $H+D+K$ with $K^\dagger=-K$ and
$$
D=-t\sum_{\langle i,j\rangle}(\cosh(\phi_i-\phi_j)-1)
\sum_\sigma(c_{i\sigma}^\dagger c_{j\sigma}+c_{j\sigma}^\dagger c_{i\sigma}).
$$
The interaction and number constraints are unchanged. For a product of spin operators with assigned signs $s_i=\pm1$, cyclicity, the Trotter formula and Schatten Hölder give
$$
\left|\left\langle\prod_i S^{s_i}_{x_i}\right\rangle\right|
\le \exp\left(-2\sum_i s_i\phi_{x_i}+\beta\|D\|\right).
\tag{3}
$$
Indeed each small anti-Hermitian exponential has norm one, and the product of the $m$ Schatten $m$-norms of the Hermitian heat factors is $\operatorname{Tr} e^{-\beta(H+D)}$. The partition ratio is at most $e^{\beta\|D\|}$. Here $\beta=1/T$.

## 2. A kinetic estimate for one logarithmic profile

Use $p=6/5$, $\rho(z)=(|z_1|^p+|z_2|^p)^{1/p}$, and
$$
f_B(z)=[\log(B/\max(1,\rho(z)))]_+ .
$$
For a single profile $\phi=\lambda f_B$ fitting without wrapping, we claim
$$
\|D\|\le 4t\lambda^2 I\log B+o(\log B),
\quad
I=\int_0^1 F\left(\frac1{(1+u^p)^2},\frac{u^{2p-2}}{(1+u^p)^2}\right)du ,
\tag{4}
$$
where $F(a,b)=2\mathbb E|a\cos X+b\cos Y|$ and $X,Y$ are independent uniform angles. The little-oh is uniform in the enclosing torus for fixed $\lambda$.

For a square with constant horizontal and vertical hopping weights $a,b\ge0$, the unrestricted spinful kinetic operator has norm per site tending to $F(a,b)$. In a periodic square fill the positive one-particle eigenvalues $2(a\cos X+b\cos Y)$ for both spins. Their sum gives the norm since the one-particle trace is zero. Open boundaries change only a boundary number of terms. Restricting number sectors cannot increase the norm.

In the profile, the quartic and higher terms of $\cosh$ cost $O_\lambda(1)$ since the gradient is $O(1/\rho)$ away from the center. For the quadratic part replace edge differences squared by the corresponding squared derivative of $\log\rho$. On a dyadic shell of radius $M$, rescale coordinates by $M$. The gradient on a fixed annulus is uniformly continuous even at the axes for $p>1$. Thus the pointwise squared-difference error is $o(M^{-2})$, apart from cutoff edges, which have total bounded cost. To apply the constant-coefficient estimate, tile the shell with squares of side $\lfloor\sqrt M\rfloor$. Omitted boundary strips and cut bonds cost $O(M^{-1/2})$ there since each bond costs $O(M^{-2})$. Replacing both weights within each square by their values at one point costs $o(1)$ in total on that shell. The periodic Riemann sums for bounded rescaled weights converge uniformly by Lipschitz continuity in the angles. This proves an upper bound by the integral of $F$ of the squared derivatives, plus $o(1)$ per full shell. A final incomplete shell costs $O(1)$.

In the sector $0<y<x$ put $u=y/x$. The squared derivatives are $x^{-2}$ times the two arguments in (4), and the Jacobian is $x$. Homogeneity of $F$ gives $I\log B$ for this sector over $1<\rho<B$. Eight sectors and the factor $t\lambda^2/2$ give (4).

## 3. Certifying the coefficient

For $0\le b\le a$, by projecting a sum of two independent planar vectors of lengths $a,b$ onto a fixed axis,
$$
F(a,b)=\frac4\pi\,a\,\mathbb E|1+(b/a)e^{iX}|
\le\frac4\pi\,a\left[1+(4/\pi-1)(b/a)^2\right].
$$
For $z=b/a<1$ expand the square roots of $1+ze^{\pm iX}$ and take the angular mean. The coefficients of $z^{2k}$ are $\binom{1/2}{k}^2$, all nonnegative. At $z=1$ the mean modulus is $4/\pi$ by direct integration and continuity, proving the bound including the endpoint. Substituting $u=v^5$ yields
$$
I\le \frac4\pi\int_0^1
\frac{5v^4[1+(4/\pi-1)v^4]}{(1+v^6)^2}\,dv
<0.76551 .
$$
[The certificate](check.py) bounds each numerator from above at its right endpoint and the denominator from below at the left, using $\pi>3.14159$ and upward rounding of integer ratios.

For two separated insertions put profiles with their respective signs at the two centers, with $B$ a fixed small fraction of the separation. They have disjoint bond supports. Equation (3) gives an exponent of decay at least
$$
4\lambda-8\beta t I\lambda^2-o(1).
$$
Optimizing with the upper bound $0.76551$ in place of $I$ gives a coefficient strictly greater than $0.653/(\beta t)$. The strict slack absorbs the little-oh. This proves (1).

For four distinct points use four signed profiles of radius a small fraction of their **minimum** distance $d$. The bound is $C_T(1+d)^{-2\gamma}$ by the same optimization. Repeated sites and bounded $d$ are covered by operator norms. Rotate each Cartesian fourth moment to the $x$ direction by spin symmetry and expand $S^x=(S^++S^-)/2$. For four uniformly chosen sites in an $R\times R$ block, the probability of $d\le b$ is at most $C(1+b)^2/R^2$ by the union bound for six pairs. Summing over dyadic distances gives $O(R^{-2\gamma})$ when $\gamma<1$. Fourier phases do not affect this upper bound. The triangle inequality for the three squared Cartesian components in the Gibbs norm proves (2).

[Reproduction output](check_output.txt) includes the rational coefficient test, a direct one-particle trace-norm check for the spin factor, and a small interacting verification of (3). Run `python -B -I -X utf8 check.py` with single-threaded BLAS.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
