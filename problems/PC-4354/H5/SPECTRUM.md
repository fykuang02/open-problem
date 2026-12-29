# Joint localization of the physical pair spectrum in momentum and energy

Use the [main note](README.md) and the balanced thermodynamic energy
$e_s$ in [TOWER.md](TOWER.md). Fix $0<a<2$, sufficiently small $s>0$,
$\ell_0\le\ell\le s^{-a}$, $m=\ell^2$ and any
$\mu\in\partial e_s(3)$. Let $\Omega$ be **any** exact balanced ground
vector at $N_0$ of each spin on a sufficiently large even torus. For
$\sigma=\pm1$ use $B_i^-=B_i$, $B_i^+=B_i^\dagger$ and define

$$
 B_q^\sigma=V^{-1/2}\sum_x e^{-\mathrm i q\cdot x} B_x^\sigma,\qquad
 W_\sigma(q,I)=
 \|{\bf1}_I(H-E-2\sigma\mu)B_q^\sigma\Omega\|^2 .
$$

The momenta are plaquette momenta $q\in(2\pi/M)\mathbb Z^2$ modulo
$2\pi$, represented in $[-\pi,\pi)^2$. The final sector has
$N_0+\sigma$ particles of each spin. There are constants $C,R,c_3>0$
independent of $M,s,\ell,\Omega,\mu$ such that, with
$I=[-Cs^2/m,Cs^2/m]$, **for each sign**

$$
 V^{-1}\sum_{|q|_\infty\le R/\ell} W_\sigma(q,I)\ge c_3,
 \qquad
 \max_{|q|_\infty\le R/\ell} W_\sigma(q,I)\ge c_3 m .
 \tag{1}
$$

Only the size threshold may depend on $s$ once $a$ is fixed. This is
weight accessible from the exact ground vector by the physical pair
operator. It does not select $q=0$ or require that $\Omega$ have
definite momentum. The frequency reference is a supporting chemical
potential, not an assumed symmetric center of finite-volume energies.

## 1. Local passivity in the thermodynamic limit

Set $N=N_\uparrow+N_\downarrow$ and $G=H-\mu N$.
Translate-average the vector state to obtain $\rho_M$.
At fixed $s$ take any subsequential limit on local even observables
(existence along a subsequence follows by diagonal compactness). Denote it
by $\omega$. We will use only operators $L$ supported in a fixed finite
set, even in the fermions and commuting with $N_\uparrow-N_\downarrow$.
The notation $[G,L]$ has a finite local meaning. Then

$$
 \omega([G,L])=0,\qquad \omega(L^\dagger[G,L])\ge0.
 \tag{2}
$$

First, the minimum of $G/V$ in the zero spin-difference space converges
to $e_s(3)-3\mu$. To see this, decompose by the common spin count $p$.
Any subsequence of minimizing densities tending to an interior density
is handled by the sector limit and local Lipschitz estimate of
[TOWER.md, §6](TOWER.md), followed by the supporting-line inequality.
Near the empty endpoint the total energy is $O(p)$ in norm because the
one-body matrix has bounded norm and the interaction counts at most $p$
doublons. At the full endpoint the energy differs from $4U_0 V$ by
$O(4V-p)$ by the same hole count (the hopping has zero trace). This
also proves continuity of the energy density at the endpoints, so the
supporting inequality extends there. The sector $p=N_0$ gives the
reverse bound. In particular $\rho_M$ has vanishing excess **density**
for this grand energy on the indicated space. Stationarity in (2)
already holds at each finite volume.

Now apply the same two-Kraus operation
$\sqrt t L,\sqrt{1-tL^\dagger L}$ at translated supports separated by
more than the interaction range, for fixed small $t>0$. Choose such
translates at a positive density independent of $M$, for instance with
fixed spacings and a strip left at the seam. No local term touches two
supports and the input is translation invariant. The change of the
total grand energy equals the number of operations times the change for
one. Each operation preserves spin difference. Thus the limiting
single-operation change is nonnegative. Its linear coefficient at zero is

$$
 \omega\!\left(L^\dagger[G,L]-\tfrac12[G,L^\dagger L]\right)
 =\omega(L^\dagger[G,L]).
$$

The remainder is $O_L(t^2)$ since only finitely many Hamiltonian terms
enter. Take the volume limit before $t\downarrow0$. This proves (2).
We did not assume finite-volume minimality against a change of charge.

## 2. Negative spectral tails

For a square $R_\ell$ of $m$ plaquettes define
$T=m^{-1}\sum_{i\in R_\ell}P_i B_i^\sigma P_i$. Let $\nu_M$ be the
positive finite measure

$$
 \nu_M(I)=\operatorname{Tr}\rho_M T^\dagger
 {\bf1}_I(H-E-2\sigma\mu)T .
$$

In this formula the spectral projection acts after the count change.
Writing $\mathcal D L=[G,L]$, the $2n$-th moment equals
$\langle(\mathcal D^nT)^\dagger\mathcal D^nT\rangle_{\rho_M}$.
The bound $\|\mathcal D^nT\|\le C_0 C_1^n n!$ follows by expanding
each one-cell summand separately. After $j$ commutations each word
touches at most $j+1$ cells, at most $C(j+1)$ next local terms can
contribute, and each commutation increases the norm by at most a
constant factor. The normalization of the sum removes the number of
starting cells. Thus $\int e^{h|x|}\,d\nu_M(x)$ is uniformly bounded
for some $h>0$, by the series for $2\cosh(hx)$.

All subsequential weak limits $\nu$ inherit the moments. Along a
further locally convergent subsequence use (2) with
$L=p(\mathcal D)T$ for any complex polynomial $p$. This gives

$$
 \int x|p(x)|^2\,d\nu(x)\ge0 .
$$

Polynomials are dense in $L^2((1+|x|)\,d\nu)$. Indeed for a function
orthogonal to all of them its product with this measure has an analytic
Fourier transform in a strip by Cauchy-Schwarz and the exponential
moment. Every derivative vanishes at zero, so Fourier uniqueness makes
the function zero almost everywhere. Approximate the indicator of the
negative half-line to conclude that $\nu$ is supported on $[0,\infty)$.
Uniform integrability now gives

$$
 \int (-x)_+\,d\nu_M(x)=o(1)
 \tag{3}
$$

at fixed $s,\ell$. This holds uniformly over the initial vector and
the supporting slope by subsequence contradiction. For a sequence of
slopes take a further converging subsequence in the compact supporting
interval, which shifts the frequency by a vanishing amount. At fixed
$s$ only finitely many allowed square sizes occur.

## 3. A small absolute first moment

Use $T$ for the minus sign and $T^\dagger$ for the plus sign. The sum
of their signed first moments equals

$$
 \langle[T^\dagger,[G,T]]\rangle_{\rho_M}.
$$

The shifted on-cell operators $K_i$ commute with both. The term in
$(\mu_0-\mu)N$ contributes at most $C|\mu_0-\mu|/m\le Cs^2/m$
by [TOWER.md](TOWER.md). Each touching edge gives a double commutator
of norm $O(1/m^2)$, still odd at both endpoints. By the main parity
estimate it contributes $O(s^2/m^2)$ in expectation including the
hopping factor. There are $O(m)$ edges. Using (3) for both signs and
taking $M$ sufficiently large at fixed $s$ proves for **each** sign

$$
 \int |x|\,d\nu_M(x)\le C' s^2/m .
 \tag{4}
$$

A signed first moment on its own would be insufficient. Both masses
are bounded below by a fixed positive constant by the projected block
estimate. Thus a sufficiently large fixed $C$ retains a constant mass
in $I$. The physical block average
$T_{\rm phys}=m^{-1}\sum_{i\in R_\ell}B_i^\sigma$ satisfies
$\operatorname{Tr}\rho_M(T_{\rm phys}-T)^\dagger(T_{\rm phys}-T)
\le C(s+1/m)$ by the main note.
Applying a spectral projection can only decrease this
error. Increasing $\ell_0$ and decreasing the small-link cutoff retains
a constant mass for the physical operator.

## 4. Momentum and time

Translation averaging and the commutation of translations with the
spectral projection identify that last mass with

$$
 \frac1V\sum_q k_\ell(q) W_\sigma(q,I),\qquad
 k_\ell(q)=\left|m^{-1}\sum_{x\in R_\ell}e^{\mathrm i q\cdot x}\right|^2 .
$$

Parseval gives $V^{-1}\sum_q W_\sigma(q,\mathbb R)\le64$ and
$V^{-1}\sum_q k_\ell(q)=1/m$. Outside the displayed momentum box in
(1) the geometric sum and $|\sin(q_j/2)|\ge |q_j|/\pi$ give
$k_\ell(q)\le\pi^2/R^2$. A large fixed $R$ therefore leaves a strictly
positive weighted mass inside. Both claims of (1) follow.

There is also a time-domain consequence. Put $D_\sigma=H-E-2\sigma\mu$.
By $|e^{-\mathrm i t x}-1|^2\le2|t x|$, (4), and the same replacement
by the physical operator,

$$
 \operatorname{Tr}\rho_M T_{\rm phys}^\dagger
 |e^{-\mathrm i t D_\sigma}-1|^2 T_{\rm phys}
 \le C''\big(|t|s^2/m+s+1/m\big).
$$

The real part of the translation-averaged, frequency-shifted physical
block autocorrelation therefore stays above a positive constant
throughout $|t|\le c_4m/s^2$. This claim concerns a block probe of an
exact ground state. The ordered trial states in [DISTANCE.md](DISTANCE.md)
have a different time scale.

## 5. A sufficient test for the exact H5 conclusion

Take the minus sign, $\ell=\lfloor s^{-a}\rfloor$ and the constants of
(1). It would suffice to show, at each sufficiently small fixed $s$,

$$
 \limsup_{M\to\infty}\ \sup_\Omega
 \frac1V\sum_{0<|q|_\infty\le R/\ell}W_-(q,I)<c_3 .
$$

Indeed (1) then forces a positive lower bound at that $s$ for
$W_-(0,I)/V$, which is bounded above by
$\langle W^\dagger W\rangle_\Omega/V^2$. For example a uniform
$W_-(q,I)\le C_5 |q|_\infty^{-2+\alpha}$ for nonzero momenta in
this box, with $\alpha>0$ and $C_5$ independent of $s,M,\Omega$,
would suffice. The shell $|q|_\infty=2\pi j/M$ has at most $8j$
points. Summing gives a bound $C_6(R/\ell)^\alpha$ on that nonzero
part. This infrared estimate is **an open step**. The first moment
alone does not exclude a peak at the first nonzero momentum.
