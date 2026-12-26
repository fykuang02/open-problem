# H7. A short resonant-shell estimate and explicit constants

This supplement proves the one-sided bound $2^{41}U^2$ for the normalized difference $D_q$ at $0<U\le1/512$. It uses [the weak-coupling argument](WEAK.md) through Section H. Part I treats the resonant terms. Read [the separate proof for nonresonant shells](NONRESONANT.md) after Part I. Part II makes its constants explicit and combines the estimates.

## I.1. Near minimizers and neighboring sectors

Keep the notation of Sections A–H. Fix $0<U\le1/512$, set $w=512U$ and write
$$
\mathcal K=H-(\mu_0+\nu U)\widehat N,\qquad E=E_L(N)-(\mu_0+\nu U)N .
$$
Before estimating the window expectation in (D1), project the vector $\phi$ of Section C to the energy interval $[E_L(N),E_L(N)+V^{-1/2}]$ and renormalize to $\Phi$. Section C gives a total energy excess of $O(1/V)$ for fixed window parameters, so $\|\Phi-\phi\|=o(1)$. The expectation of $B/m$ changes by $o(1)$ since $\|B\|\le m$. Apply this substitution only after deriving (D1). We no longer need window-count support. The vector has $\|(\mathcal K-E)\Phi\|\le V^{-1/2}$ and $\limsup h_L\le81U^2$ by Section E. Hence its total excitation density
$$
e_{\rm ex}=V^{-1}\sum_{i,\sigma}\|a_{i\sigma}\Phi\|^2
\le 2p_{U,L}+h_L/U
$$
has upper limit at most $93U$. All estimates below take $L\to\infty$ before taking limits in the window parameters or sending $U$ to zero.

For all sufficiently large $L$ the following holds on both full sectors of particle number $N\pm1$,
$$
\mathcal K-E\ \ge\ -514U .
\tag{I1}
$$
Indeed the nearest odd-sector minima occur with down count $\nu V$ and up count $\nu V\pm1$ by spin symmetry. Their energies are at most $E_L(N)+O(1)$ by adding or removing a single up plane wave in a balanced ground state. A squared norm of at least $\min(\nu,1-\nu)$ is possible by averaging over modes, and the norm of the commutator with $H$ is at most $4+U$. The proof of (E1) works verbatim for these odd-sector ground states since the down count is unchanged. The change of one up electron contributes only $O(1/V)$ to the comparison against the balanced ideal-gas trial after division by $V$, including the kinetic and linear shifts. More explicitly, write $\sigma=\pm1$ for the number shift, and let $h_L^{\rm free}$ be the excess of the balanced free trial. Subtract its energy from the odd ground energy. Dividing by $V$ gives
$$
h_L-h_L^{\rm free}+\frac U V\langle B_{\rm full}\rangle+
\frac{\sigma(\mu_0+\nu U)}{V}\le O_U(V^{-1}).
$$
Here $B_{\rm full}=\mathcal D-\nu\widehat N_\uparrow$ and (E1) applies to it with $\delta=1$. Thus each such state still has $\limsup h_L\le81U^2$.

In the $N+1$ ground vector there is an up mode with $-w\le\xi_i<-w/2$ occupied with probability at least $3/4$. In the $N-1$ ground vector there is an up mode with $w/2<\xi_i\le w$ empty with probability at least $3/4$. In fact each of the two intervals has limiting measure at least $w/(8\pi)$, and on each side the limiting upper bound on the mean wrong occupation is $1296\pi/512^2<1/4$. Applying the appropriate annihilator or creator returns the vector to particle number $N$. The energy cost for $\mathcal K$ is at most $w+2U$ by the commutator with $\mathcal K$, since the interaction field $d_i$ has norm at most one and the trial norm is at least $\sqrt{3/4}$. This proves (I1).

## I.2. A direct variational estimate on deep modes

Let $a=a_{i\sigma}$ be an excitation annihilator, $b=|\xi_i|>1028U$ and $p_i=\|a\Phi\|^2$. It changes the total particle number by one. Put $D=d_{i\sigma}$ for a physical annihilator and $D=d_{i\sigma}^\dagger$ for a physical creator, with the density in the opposite spin. Since $[\mathcal K,a]=-ba\pm UD$, the lower bound (I1) applied to $a\Phi$ gives
$$
\frac b2 p_i
\le (b-514U)p_i
\le U|\langle a^\dagger D\rangle_\Phi|+V^{-1/2}.
\tag{I2}
$$
The residual is bounded by $|\langle a^\dagger a(\mathcal K-E)\rangle_\Phi|\le V^{-1/2}$ because $a^\dagger a$ is a projection. There is no division by a possibly small $p_i$.

In the normal expansion of $D$ use the dyadic partition of Section H only for layers $s=8,4,\ldots$ with $s\ge8b$. At each of these layers the sole restriction needed on the external mode, $|\xi_i|\le s/8$, holds. For the sea side the external operator $a^\dagger$ is a physical annihilator and $D$ is an adjoint interaction field. The proofs of Cases 1 and 2 still apply since $a^\dagger D$ conserves total number and the external free frequency has modulus $b$. The two spins are interchangeable. More explicitly, the Case 1 estimate uses Cauchy, $\|a^\dagger\|\le1$ and (G1) for either orientation. The Case 2 Laplace integral has the same $e^{-us/8}$ damping margin and doublon bandwidth at most four. Stationarity follows also from the spectral width of $\Phi$. We use only the previously proved per-layer bounds of Section H here, prior to any improvements of either case.

There are at most $152$ products per layer, contributing at most $152\cdot1920 U<2^{19}U$ to the absolute summed expectation in the volume limit. The number of layers is at most $1+\log_2(8/b)$. The first unprocessed layer $s_*<8b$ leaves at most eight unrestricted products on $S_{s_*}$, including the case that no layer was processed. By (G1) their total norm has limiting upper bound $8\sqrt3\,6s_*<2^{10}b$. Thus their expectation against $a^\dagger$ costs at most $2^{10}b\sqrt{p_i}+o(1)$ by Cauchy. The finite-sea contraction error is also $o(1)$. Uniformity in $i,\sigma$ follows because for fixed $U$ only finitely many cutoff values occur and the above inequalities are uniform over the external frequency allowed at each cutoff. All estimates with size-dependent right sides hold up to uniform errors tending to zero at fixed $U$.

By $2^{10}Ub\sqrt{p_i}\le b p_i/4+2^{20}U^2 b$, (I2) now gives
$$
p_i\le 2^{22}U^2+
 \frac{2^{21}U^2}{b}\big(1+\log_2(8/b)\big)+o(1).
\tag{I3}
$$
All error terms in (I3) can be bounded by a common $\epsilon_L(U)$ tending to zero. The cutoff is dyadic and the estimates for the projected state, occupation contraction and shell counts were uniform at fixed $U$. Summing over both spins and dividing by $V$ costs at most $2\epsilon_L(U)$. The division is harmless since $b>1028U$ at fixed positive $U$.

## I.3. Summing the resonant layers

For $t=8\cdot 2^{-j}$, $j\ge0$, let $b_{t,L}$ denote the excitation count per site in $t/8<|\xi_i|\le t$, summing both spins. If $t\ge16\cdot514U$, then each such $b=|\xi_i|$ satisfies the hypothesis of (I3), and $1+\log_2(8/b)\le4+j$. Using $2p_t\le12t$ and $t\le8$ gives
$$
\limsup_L b_{t,L}
\le 12\big[2^{25}+2^{24}(4+j)\big]U^2
\le 2^{31}(1+j)U^2 .
$$
By (G1) a product in Case 1 therefore costs at most $\sqrt{3p_t\limsup_L b_{t,L}}\le 2^{18}U\sqrt{t(1+j)}$. Since
$$
\sum_{j\ge0}\sqrt{8\cdot 2^{-j}(1+j)}
\le \frac{\sqrt8}{(1-2^{-1/2})^2}<64 ,
$$
the total over those layers is below $2^{32}U$ even after allowing $152$ products at every layer. There are at most two dyadic layers in $8w\le t<16\cdot514U$ because $16\cdot514/(8\cdot512)<4$. Use the original Case 1 bound $108U$ on each product there. These layers add less than $2^{16}U$.

## II. Numerical constants for the nonresonant argument

The numbering (1)–(4) below refers to the nonresonant-shell note. We use the same vector $\Phi$ as above for its physical state. The estimates also hold for its three-copy extension as specified there. Use
$$
 X_t=t^{7/6}+\sqrt{tU},\quad p=p_t\le6t,\quad e_{\rm ex}\le93U
$$
in upper-limit bounds. The constants below are finite and independent of $U$, the window and the number of added particles.

### II.1. Geometry

The constant in (2) can be $2^{27}$. For $t\ge1/64$ this follows by bounding the probability by one. For smaller $t$, the density bounds of Section B give $-1<\mu_0\le-9/256$. On the shell the quantity $f=\cos x+\cos y$ belongs to $[5/512,1]$. Put $s=\sin^2 x+\sin^2 y\ge 2f-f^2$, with the minimum at one cosine equal to one. Therefore $1/4\le|\nabla\epsilon|\le3$. The level curvature $f(1-\cos x\cos y)/s^{3/2}$ is at least $1/512$ by $\cos x\cos y\le f^2/4$. It is at most $8$ by the Hessian norm bound $2$ divided by the minimum velocity. Each quadrant has one monotone arc of length at most $2\pi<8$, and tangent angle varies monotonically through an interval of length at most $\pi/2$. All four arcs together have length at most $32$.

Use $a=t^{1/3}\le1/4$ for the angular cutoff. For each arc parameter $u$ of the first point, the allowed length in $v$ for $|\det(p'(u),r'(v))|\le a$ is at most $4\cdot4\arcsin(a)\cdot512\le2^{14}a$ on the four arcs, using the lower curvature. In the complementary case, at least one arc-length derivative of the third energy has modulus at least $a/8$, since for two unit tangent vectors of determinant at least $a$ any vector has norm bounded by $2/a$ times the larger absolute scalar product with them. The diagonal second derivatives have modulus at most $2+3\cdot8=26$ and the mixed derivative at most $2$. Subdivide each arc in intervals of length at most $a/512$, using at most $32\cdot512/a+4$ intervals in all. A rectangle with an eligible point has one partial derivative of fixed sign and modulus at least $a/16$ on the entire rectangle. Its allowed area is at most $(a/512)(32t/a)=t/16$. The number of rectangles is at most $2^{30}/a^2$. Finally the coarea and normalization factor is at most $(2t)^2 4^2/(2\pi)^4\le t^2$. Consequently the measure in (2) is bounded by
$$
t^2(32\cdot2^{14}a+2^{26}t/a^2)\le 2^{27}t^{7/3}.
$$

### II.2. Operator constants

For (3) the first term and at most two other excitation terms cost at most $3pe_{\rm ex}$ together, and the vacuum term is at most $2^{27}t^{7/3}$. Thus either vector norm in (3) is at most $2^{14}X_t$. After the three-copy compression this gives $2^{17}X_t$ for a cubic and $2^{18}X_t$ for a normally ordered degree-five term. Each of the two contracting fields has fixed physical spin and creation type, so only one linear term can survive the double contraction. A double contraction costs at most $\min(1,2^{27}t^{7/3})\le2^{14}X_t$ by taking the geometric mean.

In (4) the onsite quadratic from a single CAR contraction has at most four normal-ordered terms of unit coefficient or less. The centered density, spin flip and pair field all obey this count by splitting each physical field into its two sea sides. Each term costs at most $p+e_{\rm ex}$ in the squared norm after projection. Cauchy gives $16(p+e_{\rm ex})$ overall. The quadratic has operator norm at most one, so each norm squared of the separated $Z$ in Section 5 is at most
$$
 p^2[16(p+e_{\rm ex})+2e_{\rm ex}]
 \le18 p^2(p+e_{\rm ex})\le2^{19} X_t^2 ,
$$
using $t\le8$, $t^3\le4t^{7/3}$ and $t^2 U\le8tU$. Compression multiplies the norm by at most $3^{3/2}$, giving a bound $2^{13}X_t$.

There are three degree-five terms, at most three cubic corrections and one double contraction. Each commutator with $M$ in (1) has vector norm at most
$$
 (3\cdot2^{18}+3\cdot2^{13}+2^{14})X_t\le 2^{20}X_t .
$$
The external field adds at most $2^{17}X_t$, so the integrand's commutator costs at most $2^{21}X_t$ times its damping factor. The Laplace integral contributes $8/t$. This gives a Case 2 expectation bound per product of $2^{24} U(t^{1/6}+\sqrt{U/t})$. The sum of the dyadic scalar factors is less than $32$ on $8\ge t\ge8w$. Indeed $2^{-1/6}<9/10$, $8^{1/6}<3/2$ and $2^{-1/2}<3/4$, while the last retained $t$ is at least $U$. Allowing $152$ products per layer gives the upper bound $2^{37}U$ for Case 2.

### II.3. Combination

The residual products at the first scale below $8w$ have total norm at most $768\cdot512U<2^{19}U$ in the limit by Section H. The preceding bounds therefore imply
$$
\limsup_L\sup_{k\in W}|\langle c_k^\dagger d_k\rangle_\Phi|
\le(2^{37}+2^{32}+2^{16}+2^{19})U<2^{38}U .
$$
Apply (D1) with the expectation replaced as in Section I.1. First take $L\to\infty$, then $\alpha\downarrow0$, then the window fraction $\delta\downarrow0$ with $U$ fixed. Since $\nu(1-\nu)=63/256>1/8$, this yields the explicit one-sided estimate
$$
\limsup_L D_q(L)\le 2^{41}U^2,
\qquad 0<U\le1/512,\quad 1\le q=o(V).
$$
The coefficient is very large. The value of this argument is the power of $U$. All analytical estimates are mathematical inputs to any scalar arithmetic check.
