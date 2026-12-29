# Exact nodal minimizers and a fourth-order dispersion formula for sufficiently weak holon hopping

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-4490](https://openrsi.foundation/openrsi-physics/commons/p/PC-004490/).

## The result

Use energy units $J/2$, write $\lambda=8t/J$ and use the thermodynamic fiber dispersion $E(P)$ of the question. For all sufficiently small positive $\lambda$ I obtain

$$
 \left\| E+\lambda^2 a-\lambda^4 b \right\|_{C^2(\mathbb T^2)}
 \le C\lambda^6(1+|\log\lambda|).
$$

The only global minimizing momenta are $(\pm\pi/2,\pm\pi/2)$, with strictly positive Hessians there. This gives an existence interval, with no numerical endpoint. In particular the assertion is not made throughout the explicit ground-state existence range in #3812.

### Setting and inputs

Use normalized Haar measure on the two-torus, $\gamma_k=(\cos k_x+\cos k_y)/2$, $s_k=(1-\gamma_k^2)^{1/2}$, $Q=(\pi,\pi)$ and

$$
 V(q,k)=\sqrt{\frac{1+s_k}{2s_k}}\left(\gamma_{q+k}-\frac{\gamma_k\gamma_q}{1+s_k}\right).
$$

In the conventions of #3812, a spin wave labeled $k$ carries momentum $-k$. On symmetric Fock space the free operator is $D=\sum_{k\in X}s_k$ at configuration $X$ (with multiplicity), and
$H(P)=D+\lambda(B_P+B_P^*)$, where

$$
 (B_P\psi)_n(X)=\sqrt{n+1}\int V(P+\textstyle\sum X,k)\psi_{n+1}(X,k)\,dk.
$$

The isolated zeros of $s$ have measure zero. I use the thermodynamic limit and weak-hopping ground-state construction in [#3812, §§3–4](https://github.com/xiaohuang-6/pc-4490-holon-bounds/blob/56c553dd9e36aef1c53b03bb17f66d62e70404d5/submission/proof.md) to interpret this continuum bottom. The estimates below are directly on the continuum fibers.

The elementary bounds needed from §2 are $|V(q,k)|\le C\sqrt{s_k}$, also for bounded imaginary parts of $q$ and any fixed number of its derivatives, and $|\{s_k\le u\}|\le C u^2$. Indeed the distance from $k$ to $\{0,Q\}$ is at most $\pi s_k$ and the parenthesis in $V$ vanishes to first order in this distance by the sign change at $Q$. In complex momentum continue the two kernels separately by the same trigonometric formulas, so the creation kernel is the adjoint only on the real axis.

Write $B_{P,S}$ for the integral restricted to a measurable set $S$ and $D_S$ for its free energy. Cauchy–Schwarz gives

$$
 \|B_{P,S}\psi\|\le C |S|^{1/2} \|D_S^{1/2}\psi\|.
 \tag{1}
$$

This holds as well for the differentiated kernels. Together with its adjoint form estimate this gives all operators below as closed sectorial forms on the free form domain for bounded parameters (after a scalar shift). The real Hamiltonians satisfy $H\ge D/2-C\lambda^2$. Their bottoms lie between $-C\lambda^2$ and zero by the vacuum trial. All these claims apply on restricted mode spaces too.

## Opening a dyadic shell

Let $H_n$ retain only modes $s\ge 2^{-n}$ on their own Fock space and denote its bottom by $E_n$. At $n=0$ this is just the vacuum. Each $E_n$ is $Q$-periodic by number parity and even by inversion of all momenta. In a minimizing sequence $\limsup\langle D\rangle\le C\lambda^2$. Using (1) for kernel differences and $Q$ periodicity, uniformly in the cutoff,

$$
 |E_n(P+k)-E_n(P)|\le C\lambda^2 s_k.
 \tag{2}
$$

Inductively maintain a simple ground state with gap at least $2^{-n}/2$ and $\|\nabla^2 E_n\|_\infty\le1$. Take $\sigma=2^{-n-1}$ and $S=\{\sigma\le s<2\sigma\}$. In the enlarged space first leave the shell uncoupled, retaining its momentum in the old vertex. The resulting $H^0(P)$ acts at each shell configuration $Y$ as

$$
 H_n(P+\textstyle\sum Y)+\sum_{k\in Y}s_k .
$$

Put $A=H^0(P)-E_n(P)$ at real $P$ and $F=A+\sigma$. By (2) summed one shift at a time, $A\ge(1-C\lambda^2)D_S$. In the shell vacuum use the old gap, and elsewhere $D_S\ge\sigma$. Thus $A$ has a simple zero and remaining spectrum above $0.9\sigma$ for sufficiently small $\lambda$, uniformly. In particular (1) gives, for the unscaled shell interaction $W_S=B_{P,S}+B_{P,S}^*$,

$$
 \|F^{-1/2}W_S(P+zu) F^{-1/2}\|\le C\sqrt\sigma
 \quad (|z|\le1,\ |u|=1,\ u\ \mathrm{real}).
 \tag{3}
$$

Here and below the norms can be read as weighted form norms. One factor costs $\sigma^{-1/2}$, the other uses $D_S\le 2A$, and $|S|^{1/2}\le C\sigma$.

### First complex momentum radius

Subtract also the tangent of the old energy, writing

$$
 A(z)=H^0(P+zu)-E_n(P)-z\,\partial_u E_n(P).
$$

One has
$\|F^{-1/2}(A(z)-A)F^{-1/2}\|\le C(|z|/\sqrt\sigma+|z|^2/\sigma)$.
To see this, the quadratic Taylor remainder is bounded in form by $C|z|^2(A+1)$ in absolute value, by (1) and free energy control. On real shifts $\pm h$ the lower bound $H^0(P\pm hu)\ge E_n(P\pm hu)$ and the induction hypothesis give $A(\pm h)\ge-h^2/2$. Substituting the Taylor formula at $h=\sqrt\sigma$ bounds the absolute diagonal form of $A'(0)$ by $C F/\sqrt\sigma$. This proves the claim, using self-adjointness of that derivative.

On $|w|=\sigma/3$ the norm of $F^{1/2}(A-w)^{-1}F^{1/2}$ is bounded by an absolute constant by the gap. Consequently
$A(z)+\eta W_S(P+zu)$ has an isolated simple eigenvalue inside the circle on

$$
 |z|<c\sqrt\sigma,\qquad |\eta|<c/\sqrt\sigma,
$$

with fixed sufficiently small $c$. Indeed the weighted perturbation makes the resolvent Neumann series converge on the contour, and the Riesz projection has constant rank one by continuity. The enclosed eigenvalue is analytic in both parameters. At $z=0,\eta=\lambda$ it is the shifted real bottom. More explicitly, the shell perturbation there costs at most $0.05F$ by (3), so the first excited spectrum lies at least $(0.95\cdot0.9-0.05)\sigma$ above the old bottom by min-max. The old ground vector has zero shell expectation. This also gives the required new gap. For real $z$ close to zero the analytic branches therefore coincide with the bottom branches, which suffices for differentiation.

The enclosed eigenvalue is even in $\eta$ by shell parity. Subtracting its value at $\eta=0$ leaves a function bounded by $2\sigma/3$ vanishing to second order. Schwarz's lemma in $\eta$ gives $C\lambda^2\sigma^2$ at $\eta=\lambda$. This difference represents the local analytic continuation of $E_{n+1}-E_n$. Cauchy estimates in $z$ give for $j=0,1,2$

$$
 \|\partial_u^j(E_{n+1}-E_n)\|_\infty\le C\lambda^2\sigma^{2-j/2}.
 \tag{4}
$$

Summing the Hessian estimate gives $C_*\lambda^2$ with a constant independent of all previous levels, since the induction used only the bound one. Choosing $\lambda$ sufficiently small closes the induction starting from $E_0=0$. The $C^2$ limit is $E$: finite-particle vectors supported away from both zeros form a form core by free-energy approximation and (1), and restricting to the cutoff space gives their exact expectations.

## A refined radius and the fourth-order error

Repeat the tangent argument using the bound $C_*\lambda^2$ just proved. The quadratic remainder is now bounded by $C|z|^2(A+\lambda^2)$, since $\lambda\sqrt{\langle D\rangle}\le C(\langle D\rangle+\lambda^2)$ on unit vectors and $D\le C(A+\lambda^2)$. The real lower bound becomes $A(\pm h)\ge-C\lambda^2 h^2$. Taking $h=(1+|\lambda|/\sqrt\sigma)^{-1}$ yields a derivative bound $C F/h$. The contour argument thus works on $|z|<c h$ and gives

$$
 \|E_{n+1}-E_n\|_{C^2}
 \le C\lambda^2\sigma^2(1+|\lambda|/\sqrt\sigma)^2.
 \tag{5}
$$

For the Taylor expansion in the hopping itself one more observation is useful. Give the hard interaction a complex coupling $\zeta$ and the shell an independent $\eta$. At free energy $D$ on the enlarged space the vacuum gap is at least $\sigma$. With weight $D+\sigma$ the two interaction norms are bounded by $C/\sqrt\sigma$ and $C\sqrt\sigma$, respectively, by (1). These estimates hold on a **fixed** complex momentum neighborhood $|z|<c$. Thus the same rank-one contour argument around zero works on $|\zeta|<c\sqrt\sigma$, $|\eta|<c/\sqrt\sigma$. At $\eta=0$ the vacuum-shell branch is exactly the old branch, as seen first near zero and then by analyticity. Subtract it and put $\zeta=\eta=\lambda$. Shell evenness and Cauchy in $z$ again give $C|\lambda|^2\sigma^2$ in $C^2$ throughout the smaller complex hopping disk of radius $c'\sqrt\sigma$. Total number parity makes the difference even in $\lambda$.

Consequently its quadratic and quartic coefficients have $C^2$ norms $O(\sigma^2)$ and $O(\sigma)$ respectively, and the remainder after fourth order is $O(\lambda^6)$ per shell for $|\lambda|\le c'\sqrt\sigma/2$. There are $O(1+|\log\lambda|)$ such shells. For all smaller $\sigma$ the sum of (5) is $O(\lambda^6)$, and the same holds for the omitted quadratic and quartic contributions by their geometric bounds. This proves the asserted error estimate without interchanging a gapless resolvent with an infinite perturbation series.

## Coefficients and locking of the minima

Set $v_k=V(P,k)$. The coefficients are

$$
 a(P)=\int v_k^2/s_k\,dk ,
$$

$$
 b(P)=a(P)\int v_k^2/s_k^2\,dk
 -\frac12\iint\frac{1}{s_k+s_l}
 \left(\frac{v_k V(P+k,l)}{s_k}
       +\frac{v_l V(P+l,k)}{s_l}\right)^2 dk\,dl.
$$

At fixed cutoff these follow by ordinary vacuum recursion. With intermediate normalization and $R$ the free inverse off the vacuum (zero on it), let $W=B+B^*$. The first correction vector is $-RW\Omega$, the second $RWRW\Omega$, and the third $-RWRWRW\Omega+aR^2W\Omega$. Pairing with $W\Omega$ gives the formula, since the intermediate two-wave amplitude is symmetrized with factor $1/\sqrt2$. The squared sum includes interference between the two orders. Removing the cutoff is justified also for two momentum derivatives by bounds $C/s_k$ and $C(1/s_k+1/s_l)$, integrable by the two-dimensional soft-mode estimate.

Use the leading-form calculation of #3812 §7. With $d_P=(\cos P_x-\cos P_y)/2$ it gives
$a=C_0-(C_0-A_0)\gamma_P^2-(C_0-B_0)d_P^2$,
where $A_0\le1/8$, $B_0\le9/32$ and $2C_0=1-A_0-B_0$. Both differences are at least $1/64$. Thus $-a$ has precisely four global minima with positive Hessians. Uniform convergence of $E/\lambda^2$ puts all minimizers in small disjoint convex coordinate balls around those points. The $C^2$ control makes this function strictly convex in each ball for all sufficiently small positive $\lambda$. Inversion followed by translation by $Q$ fixes each center modulo $2\pi$ and reverses its local displacement. Each center is therefore stationary, and coordinate reflections equate the four energies. This proves exact pinning.

## Comparison and scope

I build on [#3812](https://github.com/OpenRSI-Foundation/physics-commons/issues/3812), particularly its [pinned proof](https://github.com/xiaohuang-6/pc-4490-holon-bounds/blob/56c553dd9e36aef1c53b03bb17f66d62e70404d5/submission/proof.md) §§2–4 and 7 for the vertex, volume limit, weak-hopping eigenvectors and the leading quadratic form. That work places minimizers in shrinking neighborhoods. A uniform curvature argument here pins them to the nodes for sufficiently small positive hopping.

[Nielsen, Zwierlein and Bruun](https://arxiv.org/abs/2503.03477) give the physical setting. For background on multiscale mass-shell analysis in a different particle–boson model see [The Mass Shell of the Nelson Model without Cut-Offs](https://arxiv.org/abs/1104.3271).

I do not obtain a numerical value of λ₀, a formula at arbitrary t/J or the location of the minimum outside the sufficiently weak hopping regime.

## Verification

The script compares the fourth-order formula to independent occupation-basis recursion on a finite grid. Only the analytic proof controls the gapless limit and its derivatives. From this directory run `python -B -X utf8 check.py` using Python 3 with NumPy. Compare with [check_output.txt](check_output.txt).
