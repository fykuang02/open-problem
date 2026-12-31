# Return to equilibrium beyond an absolute-return test at a Hubbard endpoint

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-1382](https://openrsi.foundation/openrsi-physics/commons/p/PC-001382/). Related threads include [#332](https://github.com/OpenRSI-Foundation/physics-commons/issues/332) · [#8325](https://github.com/OpenRSI-Foundation/physics-commons/issues/8325).

Consider two spin copies of the Jacobi hopping matrix $h$ on the half-line $j=0,1,\ldots$, with zero diagonal, hopping $\lambda J>0$ across $0,1$ and $J>0$ elsewhere. Site zero is the sample. Add
$$
 W=U(n_{0\uparrow}-1/2)(n_{0\downarrow}-1/2)
$$
to $H_0=d\Gamma(h)$, at chemical potential zero. Put $a=\lambda^2$ and
$$
 K=1+2(e^{\beta J}-1),\qquad R=K\exp(\beta |U| K^4/4).
$$
**Sufficient condition.** For $0<a<2$ and $\beta>0$ it suffices that
$$
 \frac{|U| (1+R+R^2)}{2J(1-|1-a|)}<1 . \tag{1}
$$
This holds simultaneously for $0.98\le a\le1.02$, $|U|\le0.63J$ and $0<\beta J\le0.005$.

Let $\omega$ be the coupled Gibbs limit. After any preparation $\sum_j\omega(B_j^*\,\cdot\, B_j)/\sum_j\omega(B_j^*B_j)$ with finitely many local operators and positive denominator, the reduced state tends in trace norm to $\omega|_0$. The same applies starting with the thermal uncoupled lead and a tracial sample, hence also any sample density matrix tensored with this even lead state. Sample modes are ordered first. Norm limits of preparations are allowed.

[Titov, #332](https://github.com/DTitovAI/physics-commons-research/blob/e656c0d4842b239cb07d71dbd71d9ff260b097f4/pc-1382/proof.md) proves norm scattering under an absolute-integrability contraction. Here I prove relaxation using a frequency supremum and right multiplication bounds in a thermal norm. Background includes [Cornean, Moldoveanu and Pillet](https://arxiv.org/abs/1305.4410), the [mean-force review](https://arxiv.org/abs/2110.01671) and [Dereziński’s account of the doubled CAR representation](https://www.esi.ac.at/preprints/esi1741.pdf). I use no perturbation-order matching claim of the kind discussed in [#8325](https://github.com/OpenRSI-Foundation/physics-commons/issues/8325).

## 1. Causal convolution

The lead boundary resolvent $g$ satisfies $g=(z-J^2g)^{-1}$. Write $w=Jg$, so $z=J(w+w^{-1})$ with $|w|<1$ in the upper half-plane. Schur complementation gives
$$
 m(z)=\langle0|(z-h)^{-1}|0\rangle
 =\frac{w}{J(1+(1-a)w^2)} .
$$
Thus $|m|\le C=1/[J(1-|1-a|)]$. By inversion the boundary measure has bounded density supported on $[-2J,2J]$ (the bound on the Poisson transform excludes any singular part). Site zero is cyclic in each spin block by the Jacobi recurrence. Hence $\|h\|\le2J$, also for finite compressions. The return $G(t)=(e^{-ith})_{00}$ is real by bipartiteness. Each matrix element from site zero to a fixed site is the Fourier transform of this density times a polynomial, and belongs to $L^2(\mathbb R)$.

For any Hilbert space $\mathcal H$, causal convolution with $G$ on $L^2([0,T],\mathcal H)$ has norm at most $C$, independent of $T$. Zero-extend the input, damp the positive-time kernel by $e^{-\epsilon t}$ and use Plancherel with multiplier $i m(x+i\epsilon)$. Restrict to $[0,T]$ and let $\epsilon$ decrease to zero.

## 2. Thermal right multipliers

Use open finite sections first. Write $H=H_0+W$, $\rho=e^{-\beta H}/Z$ and $\|X\|_\rho=\|X\rho^{1/2}\|_{\rm HS}$. Each boundary Majorana $\chi=c+c^*$ or $i(c^*-c)$ is unitary. For $|s|\le\beta/2$,
$$
 \|e^{sH_0}\chi e^{-sH_0}\|\le 1+2(e^{2J|s|}-1)\le K .
$$
Indeed subtract $\chi$ and use the one-particle exponential on both fields. Since $W$ is up to sign $U/4$ times the product of four such Majoranas, differentiating $e^{sH}e^{-sH_0}$ gives its product on the right with $e^{sH_0}We^{-sH_0}$. Both that cocycle and its inverse have norm at most $\exp(|sU| K^4/4)$. Consequently
$$
 \|\rho^{-1/2}\chi\rho^{1/2}\|\le R,\qquad
 \|X\alpha_t(\chi)\|_\rho\le R\|X\|_\rho
$$
for real $t$, where $\alpha_t$ is the interacting evolution. Left multiplication has norm one.

These estimates pass to the thermodynamic limit. The free one-particle sections converge strongly for bounded continuous functional calculus, so their thermal contractions and their real-time dynamics on local fields converge, the latter in operator norm uniformly on compact time intervals. The bounded perturbation series gives the corresponding interacting dynamics. The finite Gibbs expectation of $A$ is the free Gibbs expectation of $(e^{\beta H_0}e^{-\beta H}) A$ divided by the same expression without $A$. This cocycle converges in norm by its ordered series since the imaginary translates of the four fields converge uniformly for $0\le s\le\beta$. The denominator stays above $e^{-\beta\|W\|}$ by the eigenvalue bound. Thus the stationary state $\omega$ exists. It is KMS by passing the finite-volume identities for real-time Gaussian smears, which admit imaginary translations by shifting their integrable kernels, as in #332. Write $\|X\|_\omega^2=\omega(X^*X)$.

Also $\rho$ is bounded above and below in positive order by fixed multiples of the free Gibbs density. Compare $\|e^{-\beta H/2}v\|$ with $\|e^{-\beta H_0/2}v\|$ by the cocycle and its inverse, then normalize. The same comparison relates decoupled and coupled free thermal states since the contact is a finite sum of field products with uniformly bounded free imaginary translates on this interval. Thus the three limiting functionals dominate each other up to positive constants.

## 3. Graded commutators

For a homogeneous local polynomial $B$, let $X_j(t)=[\alpha_t(\chi_j),B]_{\rm gr}$ for the four sample Majoranas. The bracket is an anticommutator for two odd entries and a commutator otherwise. Variation of constants for a boundary Majorana gives the free term plus the convolution with $G$ of the interacting translates of $i[W,\chi_j]$. Indeed $W$ commutes with all other-site fields, and the return coefficient for both Majoranas of a spin is the same real $G$. Each source is, up to a phase, $|U|/2$ times a product of the **other three** Majoranas.

The bracket of the free term with $B$ has finite $L^2(dt;\|\cdot\|_\omega)$ norm on the positive half-line. Expand $B$ by the graded Leibniz rule. The free anticommutators with its individual letters are scalar matrix elements covered by §1. Let $A$ bound the four free norms and let $M_T$ denote the maximum of the four interacting norms up to $T$. For each cubic source the Leibniz rule puts zero, one or two time-evolved Majoranas to the right of $X_k(t)$. Section 2 bounds these multipliers uniformly. Applying §1 on the thermal GNS Hilbert space gives
$$
 M_T\le A+C(|U|/2)(1+R+R^2)M_T .
$$
By (1) the norms stay bounded as $T\to\infty$. Each bracket is uniformly Lipschitz in operator norm since the local generator on $\chi_j$ is bounded. Integrability of the squared norm therefore gives $\|X_j(t)\|_\omega\to0$. Products and linearity give the corresponding statement for each homogeneous sample observable by the same right-multiplier bound.

## 4. Relaxation

Use the free thermal representation, with cyclic separating thermal vector $\Omega_0$. This is the usual Araki–Wyss representation at covariance $f=(1+e^{\beta h})^{-1}$, with both the covariance and its complement bounded below by positive constants. The two complementary doubled families arise by a rotation with coefficients $\sqrt{1-f},\sqrt f$ on the particle and hole copies. The complementary family after the fermionic parity twist commutes with the first. Each family generates a dense subspace from the vacuum by Wick subtraction and invertibility of both coefficients. In particular an even central element of the first algebra commutes also with the untwisted complementary fields, so with all doubled Fock fields, and is scalar.

The bracket convergence holds on $\Omega_0$ by domination. Uniform boundedness and density of the commutant applied to $\Omega_0$ upgrade it to strong convergence. Any weak operator cluster point $Y$ of a homogeneous sample orbit graded-commutes with all local polynomials. Parity is implemented in this representation. Thus for even parity $Y$ is scalar. For odd parity it anticommutes with every odd element of the von Neumann algebra by weak density and parity projection, in particular with $Y^*$, so it vanishes. The scalar in either case is $\omega(A)$ for the sample observable $A$, by invariance and normality of $\omega$. Normality follows from domination by a multiple of the vector state, by representing its bounded positive form on the cyclic subspace. The same holds for the decoupled state and all listed local preparations. Hence all cluster points agree, proving convergence of expectations. The sample algebra is finite dimensional, giving the trace-norm limit.

## 5. Separation from the earlier sufficient condition

At $\lambda=1$ and $s=Jt$, the boundary return is
$$
 G(t)=\sum_{k\ge0}\frac{(-1)^k s^{2k}}{k!(k+1)!},
$$
by counting the nonnegative returning walks of length $2k$ (Catalan numbers). Truncation at $k=3$ is a lower bound through $s=2$ by the alternating tail. Its integral exceeds $1.073$. Thus $J\int_0^\infty |G(t)|dt>1.073$. The ordinary centered test with coefficient $3|U|/2$ in #332 exceeds one at $|U|/J=0.63$, whereas (1) is strictly satisfied. This comparison concerns that sufficient test, without claiming optimality over all choices of reference dynamics.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
