# The exact first two coefficients of the amputated Hubbard vertex

This is a finite-volume, positive-temperature computation in the
**original** grand canonical Hubbard model. We keep the external
one-particle functions fully interacting in the definition. All
derivatives are at zero interaction. The remainder in this note is
local in $U$ at fixed temperature and volume. Uniform remainder
bounds require a separate argument.

## 1. Fourier convention and result

Let $\Lambda=(\mathbb Z/L\mathbb Z)^2$, $V=|\Lambda|$, $\beta=1/T>0$.
Use the real, inversion-symmetric square-lattice dispersion
$\epsilon(k)=-2(\cos k_1+\cos k_2)$, $\xi_k=\epsilon(k)-\mu$ and
$$
 H_U^\mu=\sum_{k,\sigma}\xi_k c^\dagger_{k\sigma}c_{k\sigma}
               +U\sum_x n_{x\uparrow}n_{x\downarrow}.
$$
Use thermal expectation for this Hamiltonian, imaginary-time fields
$c_{x\sigma}(t)=e^{tH_U^\mu}c_{x\sigma}e^{-tH_U^\mu}$ and fermionic
time ordering $\mathcal T$, later times to the left. Write
$z=(x,t)$, $\int dz=\sum_{x\in\Lambda}\int_0^\beta dt$,
$K=(k,\omega)$, $Kz=\omega t-k\cdot x$.
The momenta range over the dual torus and fermionic frequencies are
odd multiples of $\pi T$. Bosonic frequencies are even multiples.
The one-particle transform is
$$
 G_{\sigma,U}(K)=\int dz\,e^{iKz}
       \left(-\langle\mathcal T c_\sigma(z)c^\dagger_\sigma(0)\rangle_U\right),
 \qquad g(K)=G_{\sigma,0}(K)=\frac1{i\omega-\xi_k}.
$$
The inverse transform of $g$ is denoted by $g(z)$.
The coordinate kernel is antiperiodic in time, as follows from the
cyclic trace and the exchange of two odd fields.
Let $P=-K$, $P'=-K'$ and define
$$
 \begin{aligned}
 C_U(K,K')={}&\frac1{\beta V}\int dz_1\,dz_2\,dz_3\,dz_4\
 e^{iKz_1+iPz_2-iP'z_3-iK'z_4}\\
 &\quad\cdot
 \langle\mathcal T
 c_\uparrow(z_1)c_\downarrow(z_2)
 c^\dagger_\downarrow(z_3)c^\dagger_\uparrow(z_4)\rangle_{U,c},\\
 D_U(K,K')={}&G_{\uparrow,U}(K)G_{\downarrow,U}(P)
               G_{\downarrow,U}(P')G_{\uparrow,U}(K'),\qquad
 \Gamma_U(K,K')=-C_U(K,K')/D_U(K,K').
 \end{aligned}
 \tag{1}
$$
Here the connected expectation subtracts the product of the two
same-spin two-point expectations. Other possible pairings vanish by
the two independent charge symmetries. For real $U$, the two spin
propagators agree, and the occupation-basis Hamiltonian and field
matrices are real in position space. Hence
$G_{\sigma,U}(-K)=\overline{G_{\sigma,U}(K)}$ and
$D_U=|G_{\uparrow,U}(K)G_{\uparrow,U}(K')|^2$. For complex $U$ use
the analytic product in (1), without complex conjugation. In
particular $D_0\ne0$ at every pair of external frequencies considered.
Amputation in (1) leaves particle-particle reducible terms present.

Let $f_p=(1+e^{\beta\xi_p})^{-1}$. Define the one-spin bubbles
$$
 \Pi_{\beta,V}(0)=\frac1V\sum_p\frac{1-2f_p}{2\xi_p},\qquad
 \chi_{\beta,V}(q,i\Omega)=\frac1V\sum_p
       \frac{f_p-f_{p+q}}{\xi_{p+q}-\xi_p-i\Omega}.
 \tag{2}
$$
Use $\beta/4$ at $\xi_p=0$ in $\Pi$. For equal energies the
particle-hole quotient is $\beta f_p(1-f_p)$ at $\Omega=0$ and
zero otherwise.

**Proposition.** At fixed $\beta,V,\mu$, in the normalization (1),
$$
 \boxed{\displaystyle
 \Gamma_U(K,K')
    = U+U^2\left[\chi_{\beta,V}(k+k',i(\omega+\omega'))
                     -\Pi_{\beta,V}(0)\right]
        +O_{\beta,V,\mu,K,K'}(U^3).}
 \tag{3}
$$
In particular $\omega'=-\omega$ gives the static response.
For $\omega'=\omega=\pm\pi T$ the response is at
$\Omega=\pm2\pi T$. In both cases the particle-particle contribution
is independent of the external spatial momenta. When the kernel acts
by momentum summation the first-order constant and the order-two
constant vanish on every zero-mean subspace, including $B_{1g}$ on
a square-symmetric measure.

## 2. Expansion with density insertions

Use the even external groups
$$
 A=c^\dagger_\uparrow(z_4)c_\uparrow(z_1),\qquad
 B=c^\dagger_\downarrow(z_3)c_\downarrow(z_2).
$$
All their fields are still time ordered individually. Reordering the
external list of (1) into $A,B$ is an even permutation. The same
holds for the disconnected subtraction, with two signs from reversing
two two-point lists. A density insertion is
$O_z=a_z b_z$, with $a_z=n_\uparrow(z)$ and $b_z=n_\downarrow(z)$.
Within a density at coincident times the creation operator is kept on
the left. Other coincidences have zero time integration measure.

For any list of these groups take ordinary joint cumulants of their
time-ordered moments. This uses the usual partition expansion on
**groups**. Permuting entire groups gives no fermionic sign. In the
interaction representation the coordinate connected function in (1)
has coefficients
$$
 [U^n]C_U^{\rm coord}
   =\frac{(-1)^n}{n!}\int dz^{(1)}\cdots dz^{(n)}
     \operatorname{cum}_0(A,B,O_{z^{(1)}},\ldots,O_{z^{(n)}}).
 \tag{4}
$$
Indeed, expand each imaginary-time evolution between successive
external fields by Duhamel's formula relative to $H_0^\mu$.
This inserts the free fields of $-U O_z$ in all time positions.
The sum over ordered simplices equals the full integration divided by
$n!$ since the interaction insertions are even. The partition function
is the same expansion without the external fields. Equivalently, in
the free time-ordered expansion with the two external source factors
$(1+sA)(1+tB)$, the coefficient of $st$ in its logarithm gives
the normalized connected function, with (4) following by expanding
the logarithm. The single-group coefficient gives the analogous
one-particle formula. These operations are analytic near $U=0$ by
finite-dimensional matrix exponentials, nonvanishing free partition
function, finite integrations, and $D_0\ne0$.

Here is a direct free contraction rule. For a free eigenmode field $X$
annihilating or creating a particle, write $[H_0^\mu,X]=-d X$.
In a fixed time-ordered list with $X$ first and an odd number of other
fields, move $X$ through the list by the canonical anticommutators.
The final term is minus the expectation with $X$ last. Cyclicity
of the trace identifies that expectation with $e^{-\beta d}$ times
the original one. Dividing the contraction terms by $1+e^{-\beta d}$
therefore gives the recursive sum over two-point functions, since
$\langle XY\rangle_0=\{X,Y\}/(1+e^{-\beta d})$ for any linear
field $Y$. Linear expansion in momentum modes and induction give
the free pairing rule, with time-ordering signs included. In
particular the expectation of a list of same-spin creation-annihilation
pairs ordered as in $A$ is the determinant of contractions between
their annihilation and creation labels. This follows by permuting
the creation labels relative to the identity pairing, each
transposition changing the sign. The diagonal contraction for a density
is $n=V^{-1}\sum_p f_p$, the one-spin mean at $U=0$.

Use $g(i,j)=g(z_i-z_j)$ and the analogous notation for density positions.
The one-spin connected contractions from the two-by-two and
three-by-three determinants are
$$
 \begin{aligned}
 A_z&=\operatorname{cum}_0(A,a_z)=-g(1,z)g(z,4),\\
 A_{zw}&=\operatorname{cum}_0(A,a_z,a_w)
 =g(1,z)g(z,w)g(w,4)+g(1,w)g(w,z)g(z,4).
 \end{aligned}
 \tag{5}
$$
For $B_z,B_{zw}$ replace $(1,4)$ by $(2,3)$ and use the down-spin
densities. In the three-by-three determinant the only connected
permutations are the two three-cycles, both positive.

The two free spins factor on products of these even groups.
Consequently the zeroth-order connected function vanishes and
$$
 \begin{aligned}
 \operatorname{cum}_0(A,B,O_z)&=A_z B_z,\\
 \operatorname{cum}_0(A,B,O_z,O_w)
 &=A_{zw} B_{zw}
 +n A_{zw}(B_z+B_w)+n B_{zw}(A_z+A_w).
 \end{aligned}
 \tag{6}
$$
To see exhaustiveness, expand separately in one-spin cumulants on the
lists $(A,a_z,a_w)$ and $(B,b_z,b_w)$. Identify the two spin labels
at each insertion. A term survives precisely when the resulting
partition connects the four groups $A,B,O_z,O_w$. This follows
directly from moment-cumulant inversion, since arbitrary products of
these partitions decompose uniquely into connected components on the
group labels. A singleton $A$ or $B$ disconnects the list. If each
external group connects to only one insertion, then either one
insertion is isolated or the external groups are disconnected.
The remaining cases are exactly (6). In particular the terms
proportional to $n$ are required before amputation.

## 3. Fourier sums and the sign of each bubble

The Fourier transform of $-A_zB_z$ integrated over $z$ is $-D_0$.
For example the up-spin factors at an insertion give
$g(K)g(K')e^{i(K-K')z}$ up to the sign in (5). The products cancel
that sign and the two phases. Integration over the insertion cancels
the prefactor $1/(\beta V)$.

For $A_{zw}B_{zw}$ the four products of the two possible chain orders
reduce to two by exchanging $z,w$. The factor two cancels $1/2!$.
If both chains start at $z$, the external phase is one by $P=-K$,
$P'=-K'$. If the up-spin chain starts at $z$ and the down-spin
chain at $w$, the phase is $e^{i(K+K')(z-w)}$. Removing the external
factors $D_0$, the two contributions are therefore
$$
 \int dr\,g(r)^2
   =\frac1{\beta V}\sum_L g(L)g(-L)
   =\Pi_{\beta,V}(0),
 \qquad
 \int dr\,e^{iQr}g(r)g(-r)
   =\frac1{\beta V}\sum_L g(L+Q)g(L)
   =-\chi_{\beta,V}(q,i\Omega),
 \tag{7}
$$
where $Q=K+K'=(q,\Omega)$ and $L$ runs over internal fermionic
momenta and frequencies. Products and phases are periodic in the
time difference, so one of the two integrations gives $\beta V$.
The frequency sums of the products converge absolutely, or one may
verify the integrals directly. For $0<t<\beta$ the spatial Fourier
transform of $g$ satisfies
$$
 g_p(t)=-(1-f_p)e^{-\xi_p t},\qquad
 g_p(-t)= f_p e^{\xi_p t}.
$$
Thus the first integral in (7) uses $(1-f_p)^2 e^{-2\xi_p t}$ by
inversion symmetry. The second uses
$-(1-f_{p+q})f_p e^{-(\xi_{p+q}-\xi_p-i\Omega)t}$.
Integration yields exactly (2) and (7), including the repeated-energy
conventions. Under $p\mapsto-p-q$ the two band energies interchange.
Consequently the bubble is real and even in $\Omega$. At nonzero
$\Omega$ its real summand after this symmetrization is
$$
 \frac{(f_p-f_{p+q})(\xi_{p+q}-\xi_p)}
      {(\xi_{p+q}-\xi_p)^2+\Omega^2}\ge0 .
$$
In particular $0\le\chi_{\beta,V}(q,i\Omega)\le\chi_{\beta,V}(q,0)$.

## 4. Exact external-leg cancellation at order two

Using (4) with just one external group gives
$$
 G_{\uparrow,U}(K)=g(K)+Un\,g(K)^2+O(U^2)
$$
since the insertion has one down-spin singleton of mean $n$ and
the connected up-spin contraction is $A_z$ in (5).
The same applies to all four legs. Define
$S_g=g(K)+g(P)+g(P')+g(K')$. Hence
$D_U=D_0(1+Un S_g+O(U^2))$.

In (6), interchanging $z,w$ identifies the two terms with $B_z,B_w$
after integration and cancels $1/2!$. For $n A_{zw} B_z$, the two
up-spin chain orders insert the additional vertex $w$ respectively
between $z$ and $4$ or between $1$ and $z$. The intermediate
convolution replaces the associated $g$ by $g^2$, while $B_z$
carries the minus sign. This gives $-nD_0(g(K')+g(K))$.
Similarly $n B_{zw} A_z$ gives $-nD_0(g(P')+g(P))$.
Combining with (7) yields
$$
 C_U=D_0\big[-U+U^2(\Pi_{\beta,V}(0)-
     \chi_{\beta,V}(q,i\Omega)-n S_g)\big]+O(U^3).
$$
Substitution in (1) cancels the four $n S_g$ leg terms, proving (3).
A normalized connected function divided only by the **free**
propagators would retain these terms.

If the chemical potential is changed analytically with $U$ at fixed
$\beta,V$, the same order-two coefficient uses its value at $U=0$.
Indeed (3) is jointly analytic locally and its first-order
coefficient is independent of $\mu$. For a general supporting
chemical potential one can instead evaluate the expansion separately
at each fixed $\mu$. This last use requires uniform remainder control
to draw any conclusion along a joint limit. At no stage here is
analyticity of a thermodynamic chemical potential assumed.
