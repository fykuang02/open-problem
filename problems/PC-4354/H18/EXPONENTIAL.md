# A simple attractive d-wave mode down to an exponential temperature

**Status and dependence.** This research proof uses intermediate
renormalization-group estimates in [Xinyi Bai, #8618, v6, Part I](https://github.com/wwwbxy123/physics-commons-solutions/blob/fe05cb3e5e9aac02395822e240a893d48a3917d5/pc-4354-h18-v6/PROOF.md)
(B), specified in [SIX](SIX.md) and [SHELLS](SHELLS.md). The
conclusions here are subject to those inputs. This is not an
independent verification of that entire manuscript. We do not
invoke its Part II or a physical identification with BCS theory.

## 1. Statement

Take the **original** repulsive nearest-neighbor square-lattice
Hubbard model at $t=1$, thermodynamic grand canonical mean density
$7/8$, no pair field, and write $L=\log(1/T)$, $z=U^2 L$.
Use the exact opposite-spin, zero-total-momentum, zero-total-frequency
particle-particle irreducible kernel $I$ defined by the full
Bethe-Salpeter inverse in [IRREDUCIBLE, §2](IRREDUCIBLE.md).
Let $I_\nu$ act on all momenta and all fermionic frequencies with
$d\nu=|G_U|^2d\lambda$, counting this pair weight once. Also form
$I_F$ on the fixed free curve with $d\sigma$ by averaging the two
lowest signed frequencies on each external pair as in VERTEX §1.
Inversion is performed **before** projection.

There are $a>0$ and $T_1>0$ such that whenever
$$
                 0<U,\qquad e^{-a/U}\le T\le T_1 ,
$$
the bottom eigenvalue of each operator in the table is simple
and has $d_{x^2-y^2}$ character $B_{1g}$. On the full space it
is even in frequency. The bounds are
$$
\begin{array}{c|c|c}
 A & -\lambda_1(A) & \inf\operatorname{spec}(A|_{\psi_1^\perp})\\
 \hline
 I_\nu/z & (0.007576,0.009060) & >-0.003895\\
 I_F/U^2 & (0.007576,0.009060) & >-0.003895 .
\end{array}                                                     \tag{1}
$$
Thus the respective gaps exceed $0.003681 z$ and $0.003681 U^2$.
The table also applies with $I$ replaced by the fully amputated
connected vertex $\Gamma$. If $UL\to0$ as $T\to0$, the normalized
lowest eigenvalues converge to $-\kappa$ of [SPECTRUM](SPECTRUM.md).
At a fixed small positive value of $UL$ we claim only the indicated
enclosures. The constants $a,T_1$ are existential. The theorem
does not put a transition in this interval, and does not reach
$T=\exp(-c/U^2)$ for fixed $c>0$.

## 2. Normalized pair measure

Use $\rho=\nu/L$, and put
$d\tau=d\sigma\,(\delta_{\pi T}+\delta_{-\pi T})/2$ on the
external test labels. For $UL\le a_0$ as in SHELLS, both masses
tend to $\sigma(F)<1/4$, and their spatial marginals satisfy
$$
            \sup_p \mu(B_x(p))\le C x \quad(0<x<1),
            \qquad \mu=\rho,\tau .                            \tag{2}
$$
Moreover $\rho$ concentrates on $F$ at frequency zero. These
statements involve the **interacting** pair weight. A comparison
to the bare propagator at unchanged momentum and chemical potential
would not justify them at such low temperatures.

Indeed B §10.3 gives a real square-invariant band $e_d$ with
$\|e_d-\epsilon\|_{C^1}=o(1)$ and
$$
 |G_U(Q)|^2=\frac{1+O(U^2)}
                 {\omega^2+(e_d(k)-\mu)^2}                    \tag{3}
$$
uniformly. To see the inputs explicitly, take $e_d=\varepsilon_*^{\rm d}$
there. The constant tadpole shift is $O(U)$, and differentiating
the cut nonlocal terms costs $C U^2(1+|j|)^2\gamma^j$
by B (5.3)–(5.4) and the first cutoff derivative bound. This
is summable. In B §10.3 the inverse-propagator error on shell
$s\le0$ is $O(U^2\gamma^s)$ against a lower inverse bound
$c\gamma^s$, and for $s=1$ it is $O(U^2)$ against
$c(1+|\omega|)$. These give (3).

Use coordinates $(p,u)$ in a fixed narrow band with $p\in F$
and $\epsilon(k)=\mu_*+u$, by normal flow from $p$. They commute
with the square group. The Jacobian of $dk$ against $d\sigma\,du$
is smooth and one at $u=0$. Change the last coordinate to
$v=e_d(k)-\mu$. Its derivative in $u$ tends uniformly to one.
After summing the comparison measure in (3) over frequency the
energy weight is $\tanh(v/(2T))/(2v L)$, with its continuous
value at zero. Its integral over any fixed interval about zero
is $1+O(1/L)$, and it concentrates at zero. Outside the band
the mass is $O(1/L)$ with bounded spatial density. The mass at
$|\omega|>\varepsilon$ is $O_\varepsilon(1/L)$ by the inverse
square frequency tail. It follows that the projection of the
in-band $\rho$ to $p$ is $m(p)d\sigma$ with $m\to1$ uniformly.
The projection is Lipschitz on a smaller closed band and the
complement has uniformly bounded spatial density. This proves
(2), since a ball meets $F$ in length $O(x)$. Define
$$
 E_\rho f(Q)={\bf1}_{\rm band}(k)f(p)/\sqrt{m(p)},\qquad
 E_\tau f(k,\pm\pi T)=f(k).
$$
These are equivariant isometries with frequency-even range.

## 3. From the running vertex to an operator estimate

For measures $\mu_i,\mu_j\in\{\rho,\tau\}$ use $C_{ij}$ for
a kernel $C$ integrated against $\mu_j$ with output in
$L^2(\mu_i)$. Denote the constant kernel of value one by $R$.
By (2) the spatial functions $\ell(k+k'),\ell(k-k')$ of
[LADDER](LADDER.md) have uniformly bounded moments of every fixed
order in all four products. This also gives uniform integrability
of their squares. For the scalar $a_{\rm end}$ called $a$ in
LADDER §3, write
$$
          D=U^{-2}(\Gamma-a_{\rm end} R).
$$
We claim, uniformly in these four blocks,
$$
 \|D_{ij}-E_i K_* E_j^*\|_{\rm HS}
       \le C U L+o(1),\qquad K_*=K\text{ of SPECTRUM}.           \tag{4}
$$
Indeed the terms involving $w$ in LADDER (5) go to zero in
mean square by concentration and boundedness. Its first error
term costs $C U L$ by (2). For the crossed bubble remove the
region where $k+k'$ is within $\delta$ of zero. The cost in
mean square tends to zero with $\delta$ uniformly, by (1) of
LADDER and (2). For the lifted kernel the same holds by the
boundedness of $\chi$ and $m^{-1/2}$ on the band. Elsewhere
concentration and LADDER §4 give convergence in mean square
to the lifted kernel. More explicitly restrict to a shrinking
neighborhood of $F$ and zero frequency whose complementary
mass tends to zero, use the sequential convergence there and
uniform continuity of $\chi$, then use the moment bound on
the complement. The lifted kernel includes the factors
$m^{-1/2}$ for each $\rho$ leg and vanishes off its band.
This proves (4) with an error uniform under the indicated
inequality on $UL$. All these arguments concern full products
of measures, so possible pointwise exceptions on the spatial
diagonals do not affect the result.

## 4. Taking the exact inverse

For sufficiently small $a_0,T$ we have $\|\Gamma_\nu\|<1$ by
the uniform $O(U)$ bound of SHELLS and $\nu(1)=O(L)$. Thus
the exact irreducible vertex is obtained by summing chains of
$\Gamma$ with intermediate measure $L\rho$. The same expansion
with either external measure is valid: at fixed $U,T$ the
uniform kernel bound times $\nu(1)$ is less than one. In
particular this procedure has not discarded any hard internal
frequency. The scalar chains give
$$
       a_I=\frac{a_{\rm end}}{1-a_{\rm end} L\rho(1)}>0 .
$$
For both measures assume mass $\le1$, and let
$s=|a_{\rm end}|L$, $b=\max_{ij}\|D_{ij}\|_{\rm op}$,
$v=U^2 Lb/(1-s)$. For $s,v<1$,
$$
 \max_{ij}\|U^{-2}(I-a_I R)_{ij}-D_{ij}\|_{\rm op}
      \le b\left(\frac1{(1-s)^2(1-v)}-1\right).               \tag{5}
$$
To verify, a chain of $n$ factors with $j\ge1$ occurrences of
$U^2D$ has $n-1$ intermediate measures, each contributing
$L$. Each $R_{ij}$ has norm at most one. Sum the $j+1$ runs
of scalar factors independently and then sum over $j\ge1$.
Subtract the majorant of the single $D$ term, which has been
removed on the left. This proves (5) also for unequal endpoint
measures. By (4), $b$ is bounded. Hence (4) continues to hold
in operator norm with $U^{-2}(I-a_I R)$ on the left, at cost
$O(UL)$ more. In particular this is a remainder estimate
**modulo a positive constant kernel**, without claiming
$a_I=U+o(U^2)$.

## 5. Choice of tolerances and symmetry

Choose $a\le a_0$ small and then $T_1$ small so that the right
side of (4) is at most $5\cdot10^{-7}$, both masses are at most
one, $s\le10^{-8}$ and $z\le10^{-8}$. This is possible by the
uniform estimates and $a_{\rm end}\le2U$. Decrease $T_1$ so
$U\le a/\log(1/T_1)$ is within all small-coupling thresholds.
The lifted operator has norm at most $6/4$ by
[DYNAMIC](DYNAMIC.md), taking the static limit by ARCS §2,
so $b\le2$.
By (5) the resulting operator error in each normalized comparison
is less than $10^{-6}$. These numerical implications are
checked by [check_exponential.py](check_exponential.py).

On the full space compare $I_\nu/z$ to
$(a_I/U^2)R_{\rho\rho}+E_\rho K_* E_\rho^*$. For the curve
compress the $\tau,\tau$ block by $E_\tau$. Use $a_{\rm end}$
instead of $a_I$ for the connected vertex. The lifted lowest
line is orthogonal to constants by square symmetry, so the
positive scalar direction does not move it. The orthogonal
complement, including the kernel of the adjoint isometry, is
bounded below by $-0.003894$ before the error. The min-max
principle gives (1). Self-adjointness and the exact symmetries
are proved in IRREDUCIBLE §2 by trace identities. A lowest
eigenvector must have nonzero overlap with the comparison line,
as its Rayleigh quotient would otherwise obey the complementary
bound. Simplicity and equivariance therefore give precisely
the same character and frequency parity. If $UL\to0$ the
comparison error vanishes, proving the final asymptotic claim.

**Remaining limitation.** The high-order series used here is
summed in $C U(1+|h_\beta|)$. At a fixed multiple of $1/U^2$
shells this parameter diverges. Neither the integer checks nor
the BCS result permits using (1) at that lower temperature.
