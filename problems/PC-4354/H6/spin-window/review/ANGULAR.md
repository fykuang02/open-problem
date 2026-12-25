# The angular trace estimate, including fixed spin sectors

This proof checks and adapts the angular argument of [Jiewen Wang, v5, Section 2 and Appendix A](https://github.com/wjw12/hubbard-2d-certificates/blob/a80b5e8f57cd0a2eaf5614f7740dfa2da1aa0a41/H06-pair-decay-temperature/proof.md). The heat argument originates in [Feng-Yuan Kuang, v1, Sections 3–4](https://github.com/fykuang02/PC-4354-H6/blob/v1/submission/H6.tex). We use a fixed enclosing box, specify the numerical slack after discarding boundary terms, and give a separate integer calculation of a sufficient norm bound using local occupation states.

## 1. Statement

On the periodic square of side $L$ let $H=-\sum_b K_b+8\sum_i n_{i\uparrow}n_{i\downarrow}$, with $b$ ranging over nearest-neighbor bonds. On the oriented bond $(0,e_\mu)$ put

$$
\begin{aligned}
K_\mu &= \sum_\sigma(c^\dagger_{0\sigma}c_{e_\mu\sigma}+\mathrm{h.c.}),\\
J_\mu &= \sum_\sigma(c^\dagger_{0\sigma}c_{e_\mu\sigma}-\mathrm{h.c.}),\\
B_\mu &= \sum_\sigma(c^\dagger_{0\sigma}c_{e_\mu\sigma}+\mathrm{h.c.})
(n_{e_\mu,-\sigma}-n_{0,-\sigma}).
\end{aligned}
$$

Write $\widehat B_\mu=\sum_v\tau_v B_\mu$ for a sum of translates. Define local terms

$$
P_{\mu\nu}=[\widehat B_\mu,J_\nu],\qquad M_{\mu\nu}=[\widehat B_\mu,[H,B_\nu]],\qquad
D_{\mu\nu}=-2aP_{\mu\nu}+a^2M_{\mu\nu}.
$$

Only overlapping supports contribute. The angular densities are
$$
O_c=K_1-K_2+D_{11}-D_{22},\qquad O_s=D_{12}+D_{21}.
$$
Taking the symmetric part of $D$ leaves these formulas unchanged. Each density is Hermitian and conserves **both** spin counts. It is also a spin scalar. Indeed, if $U_0=\sum_i n_{i\uparrow}n_{i\downarrow}$, then $B_\mu=-[U_0,J_\mu]$ and $U_0$ is a sum of projectors onto the doubly occupied singlet.

For two sites $x,y$ separated by nearest-image distance $r\ge8a_0$, let $a_0\ge 4$ be a fixed inner radius and $R=r/4\le L/(4\sqrt2)$. Write
$$
w(z)=\frac{{\bf1}_{a_0<|z|<R}}{|z|^2},\qquad
k_j(z)={\bf1}_{a_0<|z|<R}\frac{p_j(z)}{|z|^4},
\quad p_c(z)=z_1^2-z_2^2,\quad p_s(z)=2z_1z_2,
$$
setting the kernels to zero at the origin. Use nearest-image displacements. Define
$$
A=\sum_{p=x,y}\sum_{j=c,s}\sum_i k_j(i-p)\tau_i O_j .
$$
Set $\beta=1/T$ and $\delta_g=q^2/4$. We prove
$$
\operatorname{Tr}_{N_\uparrow,N_\downarrow}e^{-\beta H+\beta\delta_g A}
\ \le\ C\operatorname{Tr}_{N_\uparrow,N_\downarrow}e^{-\beta H} . \tag{1}
$$
The constant is uniform in the volume, positions, spin counts and temperatures in these two parameter ranges.

- For $T_0=24983/100000\le T\le319/1000$, take $q=\lambda/8$, $\lambda=2001/2000$, $a=-160/4096$.
- For $T\ge319/1000$, take $q=(319/1000)\pi/8$ and $a=0$.

## 2. Exponential moment on the lattice

For either kernel $k$ and any real array $|f_i|\le1$ we need
$$
\frac1{L^2}\sum_p\exp\left(\xi\left|\sum_i k(i-p) f_i\right|\right)\le C,\qquad 0\le\xi\le1/4. \tag{2}
$$

On the continuous torus with probability measure $dm=L^{-2}d^2z$ take $P_t=\exp(t\Delta/2)$ and $D=\partial_1^2-\partial_2^2$ or $D=2\partial_1\partial_2$ respectively. For bounded real $|f|\le 1$ define
$$
\mathcal T f=\int_{a_0^2/4}^{R^2/4} D P_{2t} f\,dt.
$$
For smooth positive $g$ of integral one with respect to $dm$, write $F=P_t f$ and $G=P_tg$. Self-adjointness of $P_t$, commutation with derivatives and integration by parts give
$$
\left|\int g\mathcal T f\,dm\right|
 \le \int_{a_0^2/4}^{R^2/4}dt\int |\nabla F||\nabla G|\,dm .
$$
In fact the matrix between the two gradients is either $\operatorname{diag}(1,-1)$ or the exchange of the two coordinates, up to sign.

Put $\rho=6/5$ and
$$
u(v)=\rho\log\frac{\rho}{\rho-|v|}-|v|,\qquad
\mathcal B(v,h)=\rho h\log h+h u(v).
$$
On $[-1,1]$, $u$ is nonnegative and twice continuously differentiable, with $|u'|=|v|/(\rho-|v|)$ and $\sqrt{\rho u''}=1+|u'|$. The heat equation gives
$$
\begin{aligned}
-\frac d{dt}\int\mathcal B(F,G)\,dm
 &=\frac12\int\left(G u''(F)|\nabla F|^2+2u'(F)\nabla F\cdot\nabla G
                  +\frac{\rho}{G}|\nabla G|^2\right)dm\\
 &\ge\int|\nabla F||\nabla G|\,dm.
\end{aligned}
$$
The integral of $\mathcal B$ is nonnegative by Jensen's inequality. At the lower integration endpoint it is at most $\rho\int g\log g\,dm+u(1)$, since $|F|\le1$ and averaging by the heat kernel decreases the integral of $g\log g$. This avoids any regularity assumption at $t=0$. Taking $g=e^{\pm\mathcal T f/\rho}/Z_\pm$, normalized to integral one, gives $\rho\log Z_\pm\le u(1)$. Consequently
$$
\int \exp(|\mathcal T f|/\rho)\,dm\le 2\exp(u(1)/\rho).
$$

To check the normalization, use ordinary Lebesgue measure for convolution. In the plane the heat kernel for $P_{2t}$ is $(4\pi t)^{-1}e^{-|z|^2/(4t)}$. Applying $D$ multiplies it by $p_j(z)/(4t^2)$. Substitution of $s=|z|^2/(4t)$ gives the kernel of $\pi\mathcal T$,
$$
\frac{p_j(z)}{|z|^4}
\left[h(|z|^2/R^2)-h(|z|^2/a_0^2)\right],
\qquad h(s)=(1+s)e^{-s}.
$$
Its difference from $k$ has plane $L^1$ norm at most $2\pi\int_0^\infty|h(s)-{\bf1}_{s<1}|\,ds/s$. This integral is finite since $1-h(s)=O(s^2)$ at zero. Periodization preserves the bound, and the periodized sharp kernel equals the nearest-image kernel almost everywhere by the radius restriction.

Now extend the array to $f$ constant on each centered unit cell. Evaluating the convolution at any point $z$ in cell $p$ changes the sampled displacements by at most $\sqrt2$. The kernel is even. Away from the cutoff circles, differentiation bounds the summed error by a constant times $\sum_{|i-p|\ge2}|i-p|^{-3}$. A layer of fixed width around a circle of radius $b$ contains $O(b)$ lattice sites, by covering them with unit squares, and the kernel there costs $O(b^{-2})$ per site. These comparisons apply on the torus since the annulus stays away from the cut locus. We obtain
$$
\left|\sum_i k(i-p)f_i\right|\le\pi|\mathcal T f(z)|+C .
$$
Averaging over the unit cells proves (2), using $\xi\pi\rho\le(1/4)(22/7)(6/5)<1$.

For use in the radial estimate, the same unit-cell and shell bounds give, with $w_i=w(i-x)+w(i-y)$,
$$
\sum_i w_i=4\pi\log(R/a_0)+O(1),\qquad
\sum_i w_i^2+\sum_{i,\mu}|w_{i+e_\mu}-w_i|=O(1).
$$
The integral of $w$ per center is $2\pi\log(R/a_0)$. Away from the shells its gradient is $O(|z|^{-3})$ and the square is $O(|z|^{-4})$. Maxima of $w_i$ over a fixed finite neighborhood also have bounded sum of squares, by comparison with the sum of the corresponding translates of $w_i^2$.

## 3. An independent norm estimate on a rectangle

Fix a square $B$ of side $s$ containing the origin and all sites in all the individual terms defining the densities. In a rectangle $\Lambda'$ sum only those translates with $i+B\subset\Lambda'$. We give constants $N_j$ for which
$$
\left\|\sum_{i:\ i+B\subset\Lambda'}\tau_i O_j\right\|\le N_j|\Lambda'|.
$$

The $K_1-K_2$ part is the second quantization for two spins of a signed nearest-neighbor adjacency matrix $h'$ with some bonds omitted. Its diagonal is zero and $\operatorname{tr}(h'^2)\le 4|\Lambda'|$. Filling just the positive modes of both spins gives $2\operatorname{tr}(h'_+)=\operatorname{tr}|h'|$, and the negative extreme has the same absolute value. Cauchy–Schwarz gives $\operatorname{tr}|h'|\le 2|\Lambda'|$.

For the commutators, [verify_angular.py](verify_angular.py) gives the following sums of individual norm bounds in the order $11,12,21,22$.
$$
\begin{array}{c|rrrr}
 &11&12&21&22\\ \hline
P&12&8&8&12\\
M&224&208&208&224
\end{array}
$$
Here are the construction and its justification.

1. For $P_{\mu\nu}$ take the bond $(0,e_\nu)$ of $J_\nu$ and all positive $\mu$ bonds meeting it. Compute each commutator separately.
2. For $[H,B_\nu]$ take the seven hopping bonds incident to at least one endpoint of the base bond. The term for the base bond includes both on-site interactions at its endpoints. All other terms of $H$ commute with $B_\nu$. For each resulting inner commutator take every positive $\mu$ bond meeting the union of the two inner bonds. This includes every nonzero outer commutator. Each individual term acts on at most four sites.
3. Order the sites lexicographically and the two spin orbitals consecutively within each site. In a basis of occupied subsets, a transfer from an occupied orbital to an unoccupied one has sign $(-1)^b$ where $b$ counts occupied orbitals strictly between them. This follows by applying the annihilation and creation signs in succession. For $B$ multiply by the difference of opposite-spin occupancies, right endpoint minus left endpoint. For $J$ use sign $+1$ for transfer to the left endpoint and $-1$ for transfer to the right endpoint. For hopping use coefficient $-1$. The interaction is diagonal with coefficient eight per doubly occupied site. The local operator norm is unchanged by embedding into the full space, as seen by ordering the local modes first.
4. Integer matrix multiplication and subtraction form the commutators. Each final matrix is checked symmetric. Its largest absolute column sum bounds its operator norm, since it bounds every eigenvalue in absolute value. Sum these integers, then use the triangle inequality over translates, of which there are at most $|\Lambda'|$.

We may therefore take
$$
N_c=2+48|a|+448a^2,\qquad N_s=32|a|+416a^2 .
$$
For $|a|=160/4096$ their sum is $3299/512$. For $a=0$ only $N_c=2$ is needed. All checks use integer arithmetic and rational comparisons. Run python -I -B -S verify_angular.py from this directory.

## 4. From translation averaging to a trace bound

We use two finite-dimensional facts on a fixed sector. First, $\operatorname{Tr}e^X$ is convex on Hermitian matrices. Indeed take an eigenbasis of the average, apply scalar convexity to its diagonal entries and apply scalar Jensen to each summand in its own spectral representation. The same diagonal argument gives
$\operatorname{Tr}e^{X+E}\le e^{\|E\|}\operatorname{Tr}e^X$ for Hermitian $E$.

Second, $\operatorname{Tr}e^{X+Y}\le\operatorname{Tr}e^Xe^Y$ for Hermitian $X,Y$. To see this, for positive definite $U,V$ the eigenvalues of $UV$ are positive by similarity to $V^{1/2}UV^{1/2}$. In a unitary triangularization of $UV$, Cauchy–Schwarz bounds the squared diagonal entries by the diagonal of $(UV)^*(UV)$ in this basis. Jensen for integer powers $n\ge1$ gives
$$
\operatorname{Tr}(UV)^{2n}\le\operatorname{Tr}((UV)^*(UV))^n
=\operatorname{Tr}(U^2V^2)^n .
$$
Iterate for $U=e^{X/2^k}$, $V=e^{Y/2^k}$ starting at exponent $2^k$. The left side tends to $\operatorname{Tr}e^{X+Y}$, since a single product differs from $e^{(X+Y)/2^k}$ by $O(2^{-2k})$ in norm and the telescoping difference over $2^k$ factors tends to zero.

Fix one nonzero $O=O_j$, the corresponding $k=k_j$, and a center $p$. Put $A_p=\sum_i k(i-p)\tau_i O$ and $N=N_j$. Write $\theta_*=(99/100)^2$. We first bound
$$
\operatorname{Tr}\exp(-\beta H+u A_p)\le C\operatorname{Tr}\exp(-\beta H)
\qquad (u\ge0,\ u N\le \theta_*/4). \tag{3}
$$
Choose a fixed integer $\ell\ge100s$. If $L<\ell^2$ the norm bound for $u A_p$ is uniform, so it suffices to consider $L\ge\ell^2$. Divide each periodic coordinate into intervals of lengths $\ell$ and $\ell+1$, possible because the remainder after division by $\ell$ is smaller than the quotient. Shift the resulting rectangular partition by a uniform lattice vector $g$. Retain $i$ if $i+B$ lies in a single rectangle. The retention probability $\theta$ is independent of $i$ and at least $(1-(s-1)/\ell)^2\ge\theta_*$. Write $A_p^{(g)}$ for the retained sum. Then $A_p=\theta^{-1}\mathbb E_g A_p^{(g)}$. Apply convexity to the trace.

For fixed $g$ replace the kernel on each rectangle by its value at one site $c_{\Lambda'}$ of the rectangle. This gives
$$
D_p=\sum_{\Lambda'} k(c_{\Lambda'}-p) O_{\Lambda'},\qquad
O_{\Lambda'}=\sum_{i:\ i+B\subset\Lambda'}\tau_i O.
$$
The norm of $A_p^{(g)}-D_p$ is bounded uniformly. Indeed shifts are bounded by $2(\ell+1)$, a fixed constant. Away from fixed-width layers around the two cutoff circles the summed variation is bounded by the gradient estimate of Section 2. Near a radius $b$ large compared with $\ell$, the layer contains $O_\ell(b)$ sites with cost $O(b^{-2})$ each. For smaller radii there are only $O_\ell(1)$ affected sites and the kernels are bounded. These bounds also give
$$
\sum_i |k(i-p)-k(c_{\Lambda'(i)}-p)|=O_\ell(1).
$$

The $O_{\Lambda'}$ commute since their supports are disjoint and they are even. Each preserves both spin counts, so a joint eigenbasis $|n\rangle$ can be chosen in the given sector independently of $p$. On each rectangle put $f_i(n)$ equal to its eigenvalue for $O_{\Lambda'}$ divided by $N|\Lambda'|$. Section 3 gives $|f_i(n)|\le1$. Thus the eigenvalue of $D_p$ is $N\sum_i k(i-p) f_i(n)+O_\ell(1)$.

The left side of (3) is independent of $p$ by translation invariance in the sector. Average the convexity bound over $p$, use the bounded perturbation estimate to replace $A_p^{(g)}$ by $D_p$, and apply the second trace inequality in this joint eigenbasis. The result is at most
$$
C\mathbb E_g \sum_n\langle n|e^{-\beta H}|n\rangle
\frac1{L^2}\sum_p\exp\left(\frac{uN}{\theta}\left|\sum_i k(i-p)f_i(n)\right|\right).
$$
Here $uN/\theta\le1/4$, so (2) proves (3).

For the full $A$, use convexity with weight $N_j/[2(N_c+N_s)]$ on each center and nonzero density. Each of the resulting applications of (3) has
$$
uN_j=2\beta\delta_g(N_c+N_s)
=\frac{\lambda^2(3299/512)}{128T}
<\theta_*/4
$$
on the lower strip. On the upper strip the corresponding expression is $q^2/T\le(319/1000)\pi^2/64<\theta_*/4$. These comparisons are also checked in the script using $\pi<22/7$. This proves (1).

## 5. Traces with a total-spin weight

Summing (1) with nonnegative sector coefficients gives the same bound at fixed total number or common chemical potential. To handle the smooth weight, write $m_0=0$ or $1/2$ according to the parity of the fixed particle count and let $\widehat S$ denote total spin as a nonnegative quantum number. For $K\ge1$, $m\ge m_0$, use
$$
g(s)=\frac{K}{2s+K}e^{-(m-s)_+/K},\qquad F(s)=(2s+1)g(s).
$$
Both factors $(2s+1)K/(2s+K)$ and $e^{-(m-s)_+/K}$ are nonnegative and nondecreasing. For every spin-scalar matrix $X$ on the fixed-count space,
$$
\operatorname{Tr}_N(g(\widehat S)X)
=\sum_{p\ge m_0} [F(p)-F(p-1)]\operatorname{Tr}_{N,S_z=p}X
$$
in unit steps through the maximum spin, with the preceding value at $m_0$ set to zero. Each spin-$s$ multiplet contributes one copy of its multiplicity space at every $p=m_0,\ldots,s$, giving this formula by telescoping. Both exponentials in (1) are spin scalars. Their weighted traces therefore satisfy (1) with the very same constant, uniformly in $m$ and $K$. No comparison between adjacent spin-projection partition functions of the perturbed Hamiltonian is needed here.
