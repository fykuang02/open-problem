# The exact particle-particle vertex and its full-frequency spectrum

We work with the **original** repulsive Hubbard Gibbs correlations of
[AMPUTATION.md](AMPUTATION.md) and [VERTEX.md](VERTEX.md). We use
the thermodynamic limit at each fixed positive temperature and then
let $T\downarrow0$ at mean density $7/8$. Set $t=1$, $\beta=1/T$,
$L=\log\beta$, and use $V$ for the finite number of sites. The
one-spin surface measure $d\sigma$ and operator $K_*$ on the free
curve $F$ are those of [SPECTRUM.md](SPECTRUM.md), where the
operator is denoted by $K$. Here $K=(k,\omega)$ denotes a fermion
label. All internal and external pairs have zero **total**
momentum and frequency.

## 1. Theorem

There is a sufficiently small $c>0$ such that for
$0<U\le cT^{3/2}$ the following conclusions hold as $T\downarrow0$.
The particle-particle irreducible kernel $I$ is defined by the
Bethe-Salpeter inverse in §2 with the full interacting two-point
functions. Uniformly over the whole momentum torus and **all**
fermionic Matsubara frequencies,
$$
 I(K,K')=U+U^2\chi_{\beta,\mu'}(k+k',i(\omega+\omega'))+o(U^2).
 \tag{1}
$$
Here $\mu'$ is the centered free parameter of VERTEX §5, and the
bubble is the one-spin free particle-hole response there.

* On the free curve with the lowest signed-frequency averaging of
  VERTEX §1, the projected $I$ has a simple $B_{1g}$ bottom
  eigenvalue $-\kappa U^2+o(U^2)$, separated from the remaining
  spectrum by more than $0.00368\,U^2$ eventually.
* On the full momentum and frequency space, count the internal
  pair weight **once** using
  $\int f\,d\nu=T\sum_\omega\int f(k,\omega)|G_U(k,\omega)|^2d^2k/(2\pi)^2$.
  Write
  $I_\nu$ for the integral operator with kernel $I$ and this measure.
  Its bottom eigenvalue is simple, of $B_{1g}$ spatial symmetry,
  even in frequency, and equals
  $$
    -\kappa U^2 L+o(U^2 L).
    \tag{2}
  $$
  The gap to the remaining spectrum exceeds $0.00368\,U^2 L$
  eventually. The connected amputated kernel $\Gamma$ gives the
  same leading asymptotic and the same eigenline on this full space.

In both statements $0.007577<\kappa<0.009059$. The weighted
operator in (2) compares all frequencies, spatial harmonics and
both spatial parities. No restriction to a d-wave trial function
is imposed. For the opposite sign convention for the linearized
pairing operator, $-I_\nu$, (2) instead describes its largest
eigenvalue with reversed sign. It tends to zero in this regime.

Sections 2–6 prove these statements. Section 7 gives sufficient
estimates for other regimes and distinguishes them from what is
proved here. In particular the theorem does not extend the
temperature range of VERTEX.

## 2. Normalization, symmetries and exact inversion

Put $d\lambda=T\sum_\omega dk$, where $dk=d^2k/(2\pi)^2$ and at
finite volume it is $V^{-1}\sum_k$. Define
$$
 W(K)=G_{\uparrow,U}(K)G_{\downarrow,U}(-K)=|G_U(K)|^2,\qquad
 d\nu=W\,d\lambda,\qquad M=\int d\nu .
$$
The identities hold for real $U$. Use a subscript on a kernel to
specify its integration measure. A function such as $W$ appearing
alone in operator products denotes multiplication. With the Fourier
normalization of AMPUTATION (1), the **unsubtracted** transform $X$
of the pair correlator satisfies on $L^2(d\lambda)$
$$
 X=W-W\Gamma_\lambda W
   =\sqrt W\, (1-B)\,\sqrt W,\qquad
 B=\sqrt W\,\Gamma_\lambda\sqrt W .
 \tag{3}
$$
The notation for the products means the combined kernels, with
the weights inserted before integration. Indeed the disconnected
term pairs the up fields and the down fields in the prescribed
order. At finite volume translation of each pair gives a delta,
the two frequency and momentum constraints coincide, and the
normalization $1/(\beta V)$ leaves $\beta V\delta_{KK'}W(K)$.
This is the identity kernel times $W$ for $d\lambda$. The connected
term is exactly $-W(K)\Gamma(K,K')W(K')$. We label the first
member of a pair by its up spin and the second by its down spin.
There is no extra sum over spin or factor $1/2$.

In fact $\Gamma$ is real symmetric. In the real occupation basis,
complex conjugation of the connected transform gives
$\overline{C_U(K,K')}=C_U(-K,-K')$. Spin interchange and then
interchanging the first two and the last two field labels in
AMPUTATION (1) leaves the expectation invariant, since the two
permutations have combined positive sign. Relabeling the integration
variables now gives $C_U(K,K')=C_U(-K,-K')$. For the adjoint
identity take the adjoint of the time-ordered product inside the
thermal trace and reflect all times by $t\mapsto\beta-t$.
The original field list is reversed and adjointed, giving the same
spin order after relabeling $1,2,3,4$ by $4,3,2,1$. The permutation
sorting the reflected times is the original sorting permutation
conjugated by reversal, so its sign is unchanged. Simultaneous time
translation by $\beta$ in this calculation is conjugation of the
product by $e^{\beta H}$ and cancels in the trace. The Fourier
phases then give
$\overline{C_U(K,K')}=C_U(RK',RK)$, with $R(k,\omega)=(k,-\omega)$.
The constant phase cancels by total frequency conservation. These
identities also hold for the disconnected subtraction. By spatial
inversion and the simultaneous sign reversal just proved, simultaneous
$R$ leaves $C_U$ invariant. The denominator in AMPUTATION (1)
is real symmetric and invariant under the same transformations.
All kernels and measures respect the spatial square group, and the
measure respects $R$ by inversion and conjugation.

Below $W>0$, $M<\infty$ and $\Gamma$ is bounded. Thus $B$ is
Hilbert-Schmidt, unitarily equivalent to $\Gamma_\nu$ on
$L^2(d\nu)$ by $f\mapsto\sqrt W f$. Formula (3) can first be tested
at finitely many frequencies. The normalized operator $1-B$
extends boundedly to all of $L^2(d\lambda)$. No bounded inverse of
multiplication by $W$ is being assumed.

Define the **particle-particle irreducible** vertex by the inverse
of this normalized pair correlator, subtracting its identity part,
$$
 I_\nu=(1-\Gamma_\nu)^{-1}-1,\qquad
 \Gamma=I-I\star\Gamma,\qquad
 (A\star D)(K,K')=\int A(K,H)D(H,K')\,d\nu(H).
 \tag{4}
$$
This is the Bethe-Salpeter definition in the zero-total-momentum
particle-particle channel only. It follows by multiplying out the
inverse, and corresponds to $(1-B)^{-1}-1$ in the unweighted
representation. In particular the first reducible insertion has
a **minus** sign in $\Gamma$. If $M\|\Gamma\|_\infty<1$, the
unique inverse has the absolutely uniformly convergent kernel
$$
 I=\Gamma+\Gamma\star\Gamma+\Gamma\star\Gamma\star\Gamma+\cdots .
 \tag{5}
$$
Indeed each product of $n$ kernels is bounded by
$M^{n-1}\|\Gamma\|_\infty^n$, and the same smallness bounds the
operator norm of $\Gamma_\nu$ by the Hilbert-Schmidt estimate.
The real symmetry and simultaneous reflection identities pass to $I$.

## 3. Removal of the Cooper bubble with a uniform remainder

The bounds in VERTEX (3), (5) and (6) are uniform in
**every** external fermionic frequency. The external integrations
give free propagators times phases of modulus one before estimation,
and division by the interacting legs uses only
$|g_{\mu'}|\le\beta/\pi$ on the entire frequency set. In particular
with $\Pi=\Pi_{\beta,\mu'}(0)$ and
$H(K,K')=\chi_{\beta,\mu'}(k+k',i(\omega+\omega'))$ we have
$$
 G_U/g_{\mu'}=1+o(U),\qquad
 \Gamma=U+U^2(H-\Pi)+o(U^2)
 \tag{6}
$$
uniformly, where $g_{\mu'}=(i\omega-\epsilon(k)+\mu')^{-1}$.
Here $\mu'\to\mu_*$ as proved in VERTEX. The bound
$0\le H\le C$ follows from AMPUTATION §3 and [ARCS §2](ARCS.md).

By the frequency sum in AMPUTATION (7),
$$
 \int |g_{\mu'}|^2 d\lambda
   =\int \frac{\tanh(\beta(\epsilon(k)-\mu')/2)}
                   {2(\epsilon(k)-\mu')}\,dk
   =\Pi=O(1+L).
 \tag{7}
$$
The integrand is bounded by $\min(\beta/4,1/(2|\epsilon-\mu'|))$.
The free density of states is uniformly bounded near the regular
level $\mu_*$ and the contribution outside that neighborhood is
bounded. Hence $M=\Pi(1+o(U))$ and
$M\|\Gamma\|_\infty=O(U L)=o(1)$ in the thermodynamic regime.

At finite volume the coarser bound $\Pi_{\beta,V}\le\beta/4$
suffices for invertibility. VERTEX §§3–4 gives
$|G_U/g_\mu-1|\le C U\beta$ and $\|\Gamma\|_\infty\le C U$ there,
so $M\|\Gamma\|_\infty\le C' U\beta$ is uniformly small.
At fixed $\beta$ the kernel limits in (5) agree with doing the
inversion in the thermodynamic limit. For each product first
truncate the internal frequencies, using $W\le C/\omega^2$ for
the tails, then use the convergence along all grid momenta of
VERTEX §4 and ordinary Riemann sums. The geometric bound controls
the sum over products. This also justifies (3) in the limit with
the disconnected term understood as multiplication.

Write $r=\|\Gamma-U\|_\infty=O(U^2 L)$. Then
$$
 \begin{aligned}
 \|\Gamma\star\Gamma-U^2\Pi\|_\infty
     &\le U^2|M-\Pi|+M(2Ur+r^2),\\
 \|I-\Gamma-\Gamma\star\Gamma\|_\infty
     &\le \frac{M^2\|\Gamma\|_\infty^3}
                  {1-M\|\Gamma\|_\infty}.
 \end{aligned}
 \tag{8}
$$
The two bounds are $o(U^2)$ because $UL^2\to0$. Substitution
in (6) proves (1), including the cancellation of the entire
second-order Cooper bubble. It is essential here to integrate
over **all** internal frequencies before projecting the external
ones. For the projection of VERTEX §1 the rest of its §§6–7
applies with the constant coefficient $U^{-1}$ after division by
$U^2$. Thus the first assertion holds also for its static variant
and for compression orthogonal to constants.

## 4. The internal measure on the whole momentum-frequency space

Set $d\rho=d\nu/L$. For a fixed small $h>0$ use the regular band
$|\epsilon(k)-\mu_*|<h$ and the square-equivariant coordinates
$k=\Phi_e(p)$ from [ASYMPTOTIC §2](ASYMPTOTIC.md). Here
$p\in F$, $e=\epsilon(k)-\mu_*$ and
$dk=J(p,e)\,d\sigma(p)de$ with $J(p,e)=1+O(|e|)$ uniformly and
$J>0$. Denote the projection to the base by $p(k)$.
The pushforward of the band part of $\rho$ by $p$ has density
$$
 m_T(p)=\frac1L\int_{-h}^h J(p,e)\,T\sum_\omega
                 W(\Phi_e(p),\omega)\,de,\qquad
 \sup_{p\in F}|m_T(p)-1|\longrightarrow 0 .
 \tag{9}
$$
Indeed replace $W$ by $|g_{\mu'}|^2$ at relative error $o(U)$,
then sum as in (7). Put $d=\mu'-\mu_*=o(1)$. The integral of
$\tanh(\beta(e-d)/2)/(2(e-d))$ on $(-h,h)$ is $L+O_h(1)$
uniformly when $|d|<h/2$. On either half about $d$, integrate
$1/(2|e-d|)$ starting at distance $1/\beta$ and bound the
difference by the exponential tail of $1-\tanh$ and the constant
bound $\beta/4$ in the central interval. The Jacobian error is
$O_h(1+|d|L)$ using $|e|\le |e-d|+|d|$. This proves (9) with
no requirement that $|d|=O(T)$.

For every fixed $\eta>0$ the mass of
$|\epsilon(k)-\mu_*|\ge\eta$ or $|\omega|\ge\eta$ is $o(1)$ under
$\rho$. For the former use (7) away from the level, and for the
latter use $T\sum_{|\omega|\ge\eta}\omega^{-2}=O(1/\eta)$ for
small $T$. In particular $M/L\to\int_F d\sigma$.
There is an isometry $E:L^2(F,d\sigma)\to L^2(d\rho)$ given by
$$
 (Ef)(k,\omega)=\mathbf1_{\rm band}(k)
          f(p(k))\,m_T(p(k))^{-1/2},
 \tag{10}
$$
where the expression is set to zero outside the band. This map
intertwines the square group, and its range is even in frequency.
The kernel of $E K_* E^*$ with respect to $\rho$ on the band
product is
$$
 \frac{\chi_{\mu_*,0}(p(k)+p(k'))}
      {\sqrt{m_T(p(k))m_T(p(k'))}} .
 \tag{11}
$$
It vanishes on the rest of the product space.

## 5. Joint transfer limit for the dynamic response

We need the following Hilbert-Schmidt convergence on the changing
spaces, where $H$ is the dynamic bubble of (6),
$$
 \|H_\rho-EK_*E^*\|_{\rm HS}\longrightarrow0.
 \tag{12}
$$
First let $q_j\to q\ne0$ on the torus, $\Omega_j\to0$ be bosonic
frequencies at $T_j\to0$ and $\mu'_j\to\mu_*$. Then
$\chi_{\beta_j,\mu'_j}(q_j,i\Omega_j)\to\chi_{\mu_*,0}(q)$.
Here are the details allowing the transfers to vary. The static
part converges by ARCS §2. For nonzero $\Omega_j$ the difference
between the static and dynamic bubbles is the integral of
$$
 \frac{\Omega_j^2}{(\epsilon(v+q_j)-\epsilon(v))^2+\Omega_j^2}
$$
against the positive measure
$$
 -f'_{T_j}\big((1-u)\epsilon(v)+u\epsilon(v+q_j)-\mu'_j\big)\,dv\,du ,
 \qquad 0\le u\le1 ,
$$
with normalized $dv$. For almost every $u$ the limiting level is
regular or empty by the finite exceptional set in ARCS §2. On
such a slice the functions defining the levels converge smoothly.
The coarea measures near the regular level converge against
continuous tests by the implicit function theorem in finitely many
charts and a partition of unity, uniformly as the energy approaches
the limiting level. Off these charts there is a uniform energy
separation, and the tails of $-f'_{T_j}$ give vanishing mass.
An empty limiting level is treated by separation on the entire
torus. Thus the slice measures converge weakly almost everywhere.
Their masses converge in $L^1(du)$ since they are nonnegative and
their integrals converge to the integral of the limiting slice
masses by the static formula. Explicitly the minima of the masses
with their limit converge in integral by domination. Bounded tests
then give weak convergence of the joint measures by uniform
integrability.

The limiting measure gives zero mass to the set
$\epsilon(v+q)=\epsilon(v)$. On each regular slice the intersection
is contained in $F\cap(F-q)$, a finite set by VERTEX §6.
The difference of the two dispersions converges uniformly as
$q_j\to q$. For a fixed strip $|\epsilon(v+q)-\epsilon(v)|\le b$
bound the integral there by the measure of the closed strip, and
on its complement eventually by $4\Omega_j^2/b^2$ times the
total mass. Weak convergence and then $b\downarrow0$ prove the
joint transfer limit.

For (12), both kernels are uniformly bounded. The complement of
the band product has vanishing $\rho\otimes\rho$ mass by §4.
Inside it the pairs with $\operatorname{dist}(p(k)+p(k'),0)\le b$
have mass bounded by a constant times the $d\sigma\otimes d\sigma$
mass of that strip, by (9). This tends to zero as $b\downarrow0$
since the graph $p'=-p$ is null. Outside the strip, if the energy
offsets and frequencies of both labels tend to zero, the difference
between $H$ and (11) tends to zero uniformly along these sequences.
Otherwise compactness gives a subsequence of base points converging
with nonzero transfer, contradicting the joint limit and (9).
Equivalently, for any tolerance, sufficiently small fixed bounds
on the offsets, frequencies and $T$ suffice outside the strip.
The part violating the offset or frequency bounds has vanishing
mass by §4. This proves (12). No pointwise convergence at zero
transfer and nonzero frequency was assumed.

## 6. Spectrum on the full space

Write $R_0=\mathbf1\otimes\mathbf1$ on $L^2(d\rho)$, the operator
with constant kernel one. The total mass of $\rho$ stays bounded,
so the uniform remainder (1) and (12) imply in operator norm
$$
 U^{-2} I_\rho=U^{-1}R_0+E K_*E^*+o(1).
 \tag{13}
$$
For $U^{-2}\Gamma_\rho$ replace $U^{-1}$ by $U^{-1}-\Pi$, still
positive eventually. The map $f\mapsto\sqrt L f$ from $L^2(d\nu)$
to $L^2(d\rho)$ takes $I_\nu$ by unitary conjugation to $L I_\rho$,
and likewise for $\Gamma$.

The eigenvector $E\psi_1$ lifted from the certified lowest line
of $K_*$ is odd under coordinate interchange, hence orthogonal to
constants. The nonnegative constant term leaves its eigenvalue
$-\kappa$ unchanged. The orthogonal complement has lower bound
$-0.003894$ by the full-curve certificate and the zero action of
$E K_*E^*$ on the orthogonal complement of the range of $E$.
By min-max the perturbation in (13) leaves a simple bottom
eigenvalue $-\kappa+o(1)$ with separation exceeding $0.00368$
eventually. In fact if the perturbation norm is $\delta$, the
squared norm of the component of its lowest unit eigenfunction
orthogonal to $E\psi_1$ is at most $2\delta/0.003683$ by the
Rayleigh estimate. The eigenfunction therefore has nonzero
overlap with $E\psi_1$ and transforms under the same character
of the square group and frequency reflection. This proves (2).
Finally (4) applies the strictly increasing map $x\mapsto x/(1-x)$
to the spectrum of $\Gamma_\nu$ below one. This identifies the
two bottom lines exactly.

## 7. Criteria for a further extension

The following are conditional estimates. They separate the analytic
input from the operator inversion and the finite certificate.

**Scalar ladder resummation.** Suppose on some other path
$\Gamma=a+U^2 D$ with a real constant kernel $a$,
$\|D-H\|_\infty\le r$, $\|D\|_\infty\le b$. Write
$s=|a|M<1$ and $v=U^2 M b/(1-s)<1$. Then
$$
 \left\|U^{-2}\left(I-\frac{a}{1-aM}\right)-H\right\|_\infty
 \le r+b\big((1-s)^{-2}-1\big)
         +\frac{b\,v}{(1-s)^2(1-v)} .
 \tag{14}
$$
Indeed (5) converges since $M\|\Gamma\|_\infty\le s+(1-s)v$.
Terms containing no $D$ give the displayed scalar ladder.
For $j\ge1$ occurrences of $U^2 D$, the $j+1$ intervening or end
runs of $a$ each sum absolutely with factor at most $(1-s)^{-1}$.
The $j-1$ remaining integrations cost $M^{j-1}$. Removing the
single bare $U^2D$ from the $j=1$ contribution and summing
$j\ge2$ gives (14). Thus $r,s,v=o(1)$ and $b=O(1)$ suffice
for the second-order kernel up to a scalar. If $a=U/(1+UM)$,
the scalar is exactly $U$. The estimates in §§4–5 require only
the measure concentration and density (9) there, the symmetries
and the indicated free bubble limit. In particular
$G_U/g_{\mu'}=1+o(1)$ uniformly and $\mu'\to\mu_*$ suffice for
that measure argument, though the earlier cancellation in (8)
used the stronger (6). Such a free-propagator comparison is not
presumed at exponentially low temperatures.

**A spectral criterion without small scalar ladders.** At any
fixed $U>0$, $L>0$ with $0<M<\infty$, suppose the exact normalized
pair correlator satisfies $1-\Gamma_\nu\ge d\,1$ for some $d>0$.
Assume real
symmetric compact $\Gamma_\nu$ with the symmetries of §2 and an
isometry $E$ respecting the square group and with frequency-even
range. Suppose that for some $a\ge0$ and $0\le\eta<0.0018415$,
$$
 \|U^{-2}(\Gamma_\rho-aR_0)-E K_* E^*\|_{\rm op}\le\eta .
 \tag{15}
$$
No upper bound on $U^2L$ is required in this criterion. Put
$z=U^2 L$, $p=0.007577-\eta$, $q=0.003894+\eta$, so $p>q>0$.
Then the exact $I_\nu$ has a simple frequency-even $B_{1g}$
bottom eigenvalue strictly below $-pz/(1+pz)$ and a gap exceeding
$$
 \frac{(p-q)z}{(1+pz)(1+qz)} .
 \tag{16}
$$
In fact (15) bounds the Rayleigh quotient of $\Gamma_\nu$ on
the lifted lowest line by less than $-pz$ and its orthogonal
complement from below by $-qz$. Thus the lowest eigenfunction
overlaps that line, has its symmetries, and is simple. The rest
of the spectrum is bounded below by $-qz$. The bounded inverse
in (4) now gives (16) by the increasing spectral map, with no
Neumann series needed. If (15) is instead known directly for
$I_\rho$, the same min-max argument gives the gap $(p-q)z$
without the denominators or a condition on the connected vertex.

For example $\eta=0.0018$ leaves $p-q=83/10^6$ by integer
subtraction. These tolerances use the **unscaled** one-spin
surface measure of SPECTRUM. The criterion alone does not
verify (15) at exponential temperatures. The separate
[exponential proof](EXPONENTIAL.md) uses further RG inputs to
control the weighted error down to $e^{-a/U}$.
