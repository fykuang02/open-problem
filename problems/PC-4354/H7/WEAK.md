# H7. A weak-coupling upper bound from nearly stationary canonical states

Research note, 27 December 2026. This argument is intended for independent review. No uniqueness of the ground vector, positivity of the gap, or claim of priority is used. It concerns the [H7 problem](https://openrsi.foundation/openrsi-physics/hubbard-2d/H7/) on canonical gaps.

## A. Claim

Take repulsion $U\ge0$, hopping one, the nearest-neighbor square torus of side $4\mid L$, $V=L^2$, and $H=T_0+U\mathcal D$ with dispersion $\epsilon_i=-2(\cos k_1+\cos k_2)$ and total doublon count $\mathcal D=\sum_xn_{x\uparrow}n_{x\downarrow}$. Put $\nu=7/16$, $N=2\nu V$. Write $E_L(M)$ for the minimum at fixed total electron count $M$. For even $M$ the same minimum occurs in the balanced sector, since every integer-spin multiplet contains spin projection zero. Let $1\le q=q_L=o(V)$ be any sequence of integers and

$$
D_q(L)=\frac{E_L(N+q)+E_L(N-q)-2E_L(N)}q.
$$

The argument below gives

$$
\limsup_L D_q(L)\le U,\qquad
\limsup_L D_q(L)\le 4\pi\delta+\frac{81U^2}{\nu(1-\nu)\sqrt\delta}
\quad(\delta=1/p,\ p\ge2\ \text{integer}).
\tag{A1}
$$

In particular the second bound is $O(U^{4/3})$ from above by choosing $p=\lceil U^{-4/3}\rceil$ for small $U$. A refinement at the end of the note gives

$$
\limsup_L D_q(L)\le
2\,000\,000\,U^2\left(2+\log_2\frac{1}{512U}\right),\qquad 0<U\le1/512 .
\tag{A2}
$$

The large explicit coefficient makes (A2) of interest for the asymptotic order. All limits are for $U$ fixed first. The estimates are one-sided. The two-particle quantity in H7 is $2D_2$. None of these inequalities decides if it stays positive at $U=8$.

[QUADRATIC.md](QUADRATIC.md) and [NONRESONANT.md](NONRESONANT.md) improve the asymptotic order of (A2) as $U\downarrow0$. They give $\limsup_L D_q(L)\le 2^{41}U^2$ on the same interval. Use the smaller bound at any fixed $U$. Sections A–E are independent of those refinements. The finite checks in [check_windows.py](check_windows.py) include a second, direct calculation of the normalized crossing coefficient. The proof below uses the commutator expression.

## B. Elementary one-particle bounds

Let $\mu_0$ be the continuum free chemical potential of one-spin filling $\nu$, so $-4<\mu_0<0$. On the finite grid put $\xi_i=\epsilon_i-\mu_0$, $\theta_i=1_{\xi_i<0}$ and let $S_t=\{i:|\xi_i|\le t\}$. Use $p_{t,L}=|S_t|/V$ and $p_t=\lim_Lp_{t,L}$. The continuum spectral distribution is the convolution of the two densities $(\pi\sqrt{4-x^2})^{-1}$ on $(-2,2)$. Its density $\rho(e)$ has for $-4< e < 0$, $a=e+4$,

$$
\rho(e)=\frac{1}{\pi^2}\int_0^a
\frac{dy}{\sqrt{y(a-y)(4-y)(4-a+y)}},
\qquad
\frac{1}{4\pi}\le\rho(e)\le\frac1{2\pi\sqrt{|e|}}.
$$

Indeed $(4-y)(4-a+y)$ lies between $4|e|$ and $16$. The same estimates hold on the positive side by symmetry. The finite distribution functions converge uniformly by Riemann convergence to a continuous distribution and monotonicity. This handles endpoints and ties, including the error in filling the finite free sea using $\theta$. In particular $\nu_0=V^{-1}\sum_i\theta_i=\nu+o(1)$.

The upper density bound gives $1/16\le\sqrt{|\mu_0|}/\pi$, hence $|\mu_0|\ge\pi^2/256$. Since the integral of $|e|^{-1/2}$ over a given length is largest for a centered interval, $p_t\le2\sqrt t/\pi$. For $t\le1/64$, all energies in $S_t$ have modulus $\ge5/256$, so $p_t\le16t/(\pi\sqrt5)\le5t/2$. Thus $p_t\le6t$ for all $t>0$. On the dyadic grid $t=8,4,2,1,\ldots$,

$$
20\sum_t p_t^2/t
\le20\left(\frac18+\frac14+\frac{28}9+\frac{25}{128}\right)<81.
\tag{B1}
$$

The middle seven terms run from $2$ to $1/32$ inclusive.

## C. Selecting a window without assuming small fluctuations

Take a normalized balanced ground vector $\psi$. Fix a window fraction $\delta>0$, $m=\lfloor\delta V\rfloor$, and a small fixed $\alpha>0$ with $2\alpha<\nu/2$. The one-spin plane waves are ordered by energy with arbitrary tie breaking. On any window $W$ of $m$ consecutive modes the energy width is at most $4\pi\delta+o(1)$, uniformly in the starting index. This follows by applying the lower bound on $\rho$ to the open interval between the endpoints.

Write $F_W=\sum_{i\in W}c_i^\dagger c_i$ with $c_i=c_{i\uparrow}$. Suppose a family of $O_{\delta,\alpha,U}(1)$ such windows satisfies

$$
\mathbb P_\psi\{\text{some } W: |F_W/m-\nu|\le\alpha\}\ge c>0
\tag{C1}
$$

for the simultaneous occupation measurement. A construction at $\delta=1/p$ is given below. Take the cutoff $g_W=g(F_W/m)$ equal to one for $|x-\nu|\le\alpha$, zero for $|x-\nu|\ge2\alpha$, with linear ramps. Some window has $\|g_W\psi\|^2$ bounded below by a positive constant independent of $L$, by summing the probabilities. Fix such a window and set $\phi=g_W\psi/\|g_W\psi\|$.

The kinetic term commutes with $F_W$. Only bands shifting $F_W$ by $0,\pm1$ occur for the interaction, since the up operators are bilinear. Each band has norm at most $UV$ by extracting a Fourier coefficient of conjugation by $e^{i\tau F_W}$. Multiplying individual blocks along one band by scalars has norm cost at most the supremum modulus of the scalars since their input spaces and output spaces are separately orthogonal. The double commutator thus gives

$$
0\le\langle g_W\psi,(H-E_L(N))g_W\psi\rangle
=\tfrac12\langle[g_W,[H,g_W]]\rangle_\psi
\le UV/(\alpha m)^2.
$$

In particular $\phi$ has total energy excess $O_{\delta,\alpha,U}(1/V)$ and $|F_W/m-\nu|\le2\alpha$ on its spectral support.

For $\delta=1/p$ with $p\ge2$ integer, disjoint consecutive windows leave fewer than $p$ residual modes. Their mean filling is $\nu+o(1)$ on every configuration. Insert intermediate windows with shifts $\le\alpha m/2$, changing the fraction by at most $\alpha/2$ each time. This proves (C1).

## D. Normalized multiparticle variations

Set $\widehat H=H-U\nu \widehat N_\uparrow$ and $d_i=V^{-1/2}\sum_x e^{-ik_i\cdot x}(n_{x\downarrow}-\nu)c_{x\uparrow}$. Let $s=-1,+1$ denote removing or adding up electrons. Write

$$
(C_i,D_i,G,\nu_s)=
(c_i,d_i,F_W,\nu),\qquad
(c_i^\dagger,d_i^\dagger,m-F_W,1-\nu),
$$

respectively. Then $[\widehat H,C_i]=s(\epsilon_i C_i+U D_i)$ and all $D_i$ anticommute with all $C_j$ for the same sign. In the fixed-down sector $\{c_i,d_i^\dagger\}=0$ and $\{d_i,d_i^\dagger\}=\nu(1-\nu)$, by using the constant modulus of the plane waves on the diagonal. With $B=\sum_{i\in W} c_i^\dagger d_i$ the two choices $B_s=\sum_{i\in W} C_i^\dagger D_i$ are $B,-B^\dagger$. Each has norm at most $m$ and bandwidth one in $G$.

For each $q$-element subset $S$ of the window let $C_S$ be its ordered product. Set $M(G)=\binom Gq$, $f(G)=M(G)^{-1/2}$ on $G\ge q$ and zero elsewhere. On $\phi$ the support is $G\ge cm$ for an absolute $c>0$, hence $G>q$ eventually. The family $C_S f(G)\phi$ has total squared norm one since $\sum_S C_S^\dagger C_S=M(G)$. The energy with $\widehat H$ can be used since the count shifts cancel between the two signs.

Commuting $\widehat H$ through $C_S$, the term with no commutator is $\operatorname{Re}\langle f^{-1}\widehat H f\rangle_\phi$ with the inverse only needed on the support. Along adjacent blocks there the ratio is $r=f(g+1)/f(g)=\sqrt{1-q/(g+1)}$. For $x=q/(g+1)\le 1/2$ one has $(r+r^{-1})/2-1=x^2/[2r(1+r)^2]\le x^2$. Taking the real part gives the factor $(r+r^{-1})/2=1+O((q/m)^2)$, while diagonal blocks have factor one. The cost is $O(UV(q/m)^2)=o(q)$ by the band estimate with fixed $\delta$. The kinetic commutator contribution is a convex combination of $s\sum_{i\in S}\epsilon_i$.

For the interaction commutator one has

$$
\sum_S C_S^\dagger\sum_{i\in S} C_S[i\mapsto D_i]
 =\binom{G-1}{q-1} B_s.
$$

Move each replacement and its adjoint partner to the outside, with cancelling signs. The sum over the remaining indices yields $C_i^\dagger\binom{G-C_i^\dagger C_i}{q-1}D_i$. Move the binomial to the left using $C_i^\dagger(C_i^\dagger C_i)=0$ and $[G,C_i^\dagger]=C_i^\dagger$. The zero-$G$ block vanishes. After multiplying by $f$ on both sides, the coefficient on the row $g$ and column $g'$ of $B_s$ within the support becomes $(q/g) f(g')/f(g)$. Since $|g-g'|\le1$ the ratio differs from one by $O(q/m)$. Therefore the expectation of this normalized commutator sum is

$$
\frac{q}{m\nu_s}\langle B_s\rangle_\phi+O(q\alpha+q^2/m).
$$

The constants in this last estimate can be chosen independent of small $\alpha$. Using the variational principle and the excess bound of Section C,

$$
D_q(L)\le\operatorname{diam}(\epsilon_W)
-\frac{U}{\nu(1-\nu)}\operatorname{Re}\frac{\langle B\rangle_\phi}m
+O(U\alpha)+o(1).
\tag{D1}
$$

Cauchy in both particle and hole orderings gives, with $a=\langle F_W\rangle_\phi/m$, $b=m^{-1}\sum_{i\in W}\langle d_i^\dagger d_i\rangle_\phi$,

$$
|\langle B\rangle_\phi/m|^2\le
\min\{ab,(1-a)(\nu(1-\nu)-b)\}
\le a(1-a)\nu(1-\nu).
$$

Taking $L\to\infty$, $\alpha\downarrow0$ and finally $p\to\infty$ with $\delta=1/p$ proves the linear bound.

## E. An elementary bound on the kinetic excess

For any sequence of normalized balanced states, define

$$
h_L=V^{-1}\sum_{i,\sigma}\xi_i\langle n_{i\sigma}-\theta_i\rangle,\qquad h_*=\limsup_Lh_L.
$$

All summands are nonnegative. For any momentum sets $W$ with $\delta_L=|W|/V\to\delta>0$, write $c_{W,x\sigma}=V^{-1/2}\sum_{i\in W}e^{ik_i\cdot x} c_{i\sigma}$. Define $A_{t,x\sigma}=c_{S_t,x\sigma}$ and

$$
Z_{t,x}=A_{t,x\downarrow}^\dagger A_{t,x\downarrow}-
\frac1V\sum_{i\in S_t}\langle n_{i\downarrow}\rangle,\qquad
B_t=\sum_x c_{W,x\uparrow}^\dagger A_{t,x\uparrow} Z_{t,x}.
$$

Then $B_8=B$, $\sum_x\langle Z_{t,x}\rangle=0$ and $\|Z_{t,x}\|\le p_{t,L}$. The centering uses the actual state under consideration, fixed throughout this estimate. We show

$$
\limsup_L|\langle B\rangle|/V\le9\sqrt{\delta h_*}.
\tag{E1}
$$

For each dyadic $t$ let $h_{t,\sigma,+}$ and $h_{t,\sigma,-}$ denote the contributions to $h_L$ from $t/2<|\xi|\le t$ with $\xi>0$ and $\xi<0$, respectively. Call the positive-energy shell field $D_x$ and the negative-energy shell field $F_x$ in the spin presently used. By Parseval the mean squared norms on the state of $D_x$ and $F_x^\dagger$ are bounded by $2h_{t,\sigma,+}/t$ and $2h_{t,\sigma,-}/t$. These are excitation annihilators. Each shell field, and also the nested fields $A_{t,x}$, has operator norm at most $\sqrt{p_{t,L}}$.

Expand $B_t-B_{t/2}$ in two parts.

* For the up-field difference, multiply $D_x+F_x$ by $c_{W,x\uparrow}^\dagger$ on the left and $Z_{t,x}$ on the right. Move $D_x$ to the right and $F_x$ to the left. The latter produces an anticommutator $|W\cap\{-t\le\xi<-t/2\}|/V$, independent of $x$. Its contribution vanishes since $\sum_x\langle Z_{t,x}\rangle=0$. Cauchy after summation over $x$, and division by $V$, give the bound
$$
\sqrt{\delta_L}p_{t,L}\sqrt{2/t}
(\sqrt{h_{t,\uparrow,+}}+\sqrt{h_{t,\uparrow,-}}).
$$
* For the down-field difference let $Y_x=c_{W,x\uparrow}^\dagger A_{t/2,x\uparrow}$ and $\bar Y=V^{-1}\sum_x\langle Y_x\rangle$. In the summed expectation of $Y_x(Z_{t,x}-Z_{t/2,x})$ we can replace $Y_x$ by $Y_x-\bar Y$. Now any scalar term independent of $x$ in the difference drops out. For $R_x=A_{t/2,x\downarrow}$ the uncentered difference is, up to such a scalar,
$$
D_x^\dagger A_{t,x\downarrow}
+(R_x^\dagger+F_x^\dagger)D_x
-F_x(R_x^\dagger+F_x^\dagger)
-R_x F_x^\dagger .
$$
Indeed $A_{t,x\downarrow}=R_x+D_x+F_x$ and $R_x,F_x$ have disjoint momentum supports. Each down field commutes with $Y_x$. In the four terms one excitation annihilator acts on the ket or its adjoint on the bra. The other down field has norm at most $\sqrt{p_{t,L}}$. The mean squared norms on the state of $Y_x-\bar Y$ and its adjoint are both at most $\delta_L p_{t/2,L}$ by subtracting the mean and using the operator norm of $Y_x$. Cauchy gives after division by $V$ a bound
$$
2\sqrt{\delta_L}p_{t,L}\sqrt{2/t}
(\sqrt{h_{t,\downarrow,+}}+\sqrt{h_{t,\downarrow,-}}).
$$

The squares of the four coefficients $1,1,2,2$ sum to $10$. Joint Cauchy over finitely many shells and four species bounds the partial sum by

$$
\sqrt{20\,\delta_L h_L\sum_{t\text{ included}}p_{t,L}^2/t}.
$$

The remainder at scale $s$ has norm per site at most $\sqrt{\delta_L}p_{s,L}^{3/2}$. Take the volume limit at fixed number of shells, then take their number to infinity using (B1). This proves (E1) without assuming a uniform density-of-states estimate at arbitrarily small scales on finite tori.

For any sequence of balanced states with energy at most $E_L(N)+o(V)$, including $\psi$ and $\phi$, the uncorrelated plane-wave trial with the lowest $\nu V$ orbitals occupied in each spin has $h_L=o(1)$ and mean doublon density exactly $\nu^2$. The kinetic difference between equal-count states equals $V$ times the difference of their $h_L$. Hence

$$
h_L+\frac U V\Big\langle\sum_x n_{x\uparrow}(n_{x\downarrow}-\nu)\Big\rangle\le o(1).
$$

Using (E1) on the full momentum space gives $h_*\le9U\sqrt{h_*}$ and $h_*\le81U^2$. Using (E1) again on the chosen window in (D1), then taking $\alpha\downarrow0$, proves (A1).

## F. A window near the free Fermi surface

For (A2) assume $0<U\le1/512$, fix $K=512$, and put $w=KU$. Restrict windows to $|\xi_i|\le w$. Each interval of either sign with $w/2<|\xi|\le w$ has continuum mass at least $w/(8\pi)$ since $\mu_0$ is in $[-1,0)$ by the lower density bound and $1/16$ filling difference to half filling. Fix any $\delta< w/(32\pi)$ and $m=\lfloor\delta V\rfloor$. Disjoint full windows within each of the two sign intervals cover at least $wV/(16\pi)$ modes on each side eventually, by discarding at most one partial window on each side. For either sign, the mean fraction of wrong occupations on the covered modes in $\psi$ has upper limit at most $2592\pi/K^2$, by the $h_*$ estimate and the cost $w/2$ per excitation. By Markov and a union bound, with probability at least $1/2$ for large $V$, both fractions are below $1/4$, since $8\cdot2592\pi/K^2<1/2$.

On that event some full negative-side window has filling at least $3/4$ and some positive-side window has filling at most $1/4$. Connect all the candidate windows by intermediate shifts at most $\alpha m/2$ as in Section C. This gives (C1) using windows in the stated energy neighborhood. As in Section C, the selected $\phi$ is within $o(1)$ of the ground energy in total.

We will use the following consequence of this last fact. If number-preserving operators $Y_L$ satisfy $\|Y_L\|+\|[H,Y_L]\|\le C$ uniformly, then $\langle[H,Y_L]\rangle_\phi=o(1)$, uniformly over such operators. For each Hermitian part $A$ compare the energies of $e^{\pm is A}\phi$ with $E_L(N)$. The first derivative at zero is $\pm i\langle[H,A]\rangle_\phi$ and the Taylor remainder is bounded by $s^2\|A\|\|[H,A]\|$. First take $L\to\infty$ and then $s\downarrow0$. This step avoids treating a vector with small energy excess as an exact eigenvector.

## G. A three-field CAR estimate

Define fermionic excitation annihilators by $a_{i\sigma}=c_{i\sigma}$ for $\xi_i\ge0$, and $a_{i\sigma}=c_{i\sigma}^\dagger$ otherwise. The one-particle operator $T=T_0-\mu_0\widehat N$ satisfies $[T,a_{i\sigma}]=-|\xi_i| a_{i\sigma}$. In these variables $h_L=V^{-1}\sum_{i,\sigma}|\xi_i|\langle a_{i\sigma}^\dagger a_{i\sigma}\rangle$.

Consider three fields $A_x,B_x,C_x$ obtained as sums of these annihilators over subsets of $S_t$ in a single spin, with coefficients $V^{-1/2}e^{\pm ik_i\cdot x}$ times arbitrary fixed weights of modulus at most one. Use a consistent phase sign within each field. Assume the mode sets of $A,B$ are disjoint, counting spin. The third field $C$ may also consist of creators, provided it then uses modes disjoint from the first two. In either case $\{A_x^\dagger,C_y^\dagger\}=\{B_x^\dagger,C_y^\dagger\}=0$ and their adjoint identities hold. Put

$$
P=V^{-1/2}\sum_x e^{\pm ik\cdot x}A_x^\dagger B_x^\dagger C_x,
\qquad e_A=V^{-1}\sum_x\|A_x\phi\|^2 ,
$$

and likewise for $B,C$. The kernels $K_A(y,x)=\{A_y,A_x^\dagger\}$ and their counterparts are scalar positive contractions, by the Fourier representation. In particular all $e$'s are at most $p_{t,L}$, including the creator case.

The anticommutator $\{P,P^\dagger\}$ is $1/V$ times the sum over $x,y$, with phase $e^{\pm ik\cdot(x-y)}$, of

$$
 A_x^\dagger B_x^\dagger K_C(x,y) B_y A_y
 + C_y^\dagger [B_y A_y,A_x^\dagger B_x^\dagger] C_x .
$$

Here the bracket is

$$
K_A(y,x) B_y B_x^\dagger
+K_B(y,x) A_y A_x^\dagger
-K_A(y,x)K_B(y,x).
$$

The last term contributes a nonpositive quadratic form by positivity of the Schur product. The phases only unitarily conjugate the scalar kernels. The first term costs at most $V^{-1}\sum_x\|B_x A_x\phi\|^2\le p_{t,L}\min(e_A,e_B)$ using also the anticommutation of the two annihilators. Each positive term in the bracket costs at most $p_{t,L}e_C$. Therefore

$$
\max(\|P\phi\|^2,\|P^\dagger\phi\|^2)
 \le p_{t,L}(2e_C+\min(e_A,e_B)),\qquad
\|P\|\le\sqrt3\,p_{t,L}.
\tag{G1}
$$

This includes the case in which the annihilator and one creator in the product refer to overlapping modes. The order of the operators in $P$ matters here.

## H. Improvement of the weak-coupling order

Expand $d_k=V^{-1/2}\sum_x e^{-ik\cdot x}(n_{x\downarrow}-\nu)c_{x\uparrow}$ into excitation fields. Normal order the three factors, placing all excitation creators on the left and omitting contractions within the normal-ordered product. There is one contraction when both down fields come from the filled sea. Its contribution together with the subtraction is $(\nu_0-\nu)c_k$, of norm $o(1)$. The eight choices of filled or empty side for the three factors now give eight normal-ordered products. Each such product with restrictions on the individual energy magnitudes is $P$ or $P^\dagger$ of Section G up to signs. Indeed at least two of the three factors have the same excitation type. Those two use disjoint modes since the two down fields can have the same type only when from opposite sides of the sea. This remains true when all three have the same type. Normal ordering only changes the sign of the retained product.

For $t=8,4,\ldots$ while $t\ge8w$, split each factor into ranges $[0,t/8],(t/8,t/2],(t/2,t]$ of $|\xi|$. Retain the combinations in which at least one factor is in the largest range. There are at most $3^3-2^3=19$ per occupation pattern and layer. After the last step the residual products use only $S_{t_*}$ at the first $t_*<8w$. They contribute at most $8\sqrt3\,p_{t_*,L}$ in norm, with limiting upper bound $768 K U$. All numbers of layers are fixed in the volume limit for fixed $U$.

For each retained product $D$ consider $O=c_k^\dagger D$ with $|\xi_k|\le w$.

**Case 1.** Both excitation types occur, each with at least one factor of magnitude $>t/8$. In the notation of (G1), the single annihilator $C$ and at least one of the creators $A^\dagger,B^\dagger$ in $P$ are from such ranges. This applies also if $D=\pm P^\dagger$. The corresponding $e$'s are at most $8h_L/t$. Therefore
$$
\limsup_L|\langle O\rangle_\phi|
\le\sqrt{24 p_t h_*/t}\le108 U.
$$

**Case 2.** All factors of magnitude $>t/8$ are of the same excitation type. The largest exceeds $t/2$, whereas the sum of magnitudes of the opposite type is at most $t/4$. Thus every monomial in $D$ has free commutator energy of the same sign $\eta=\pm1$ and magnitude at least $t/4$. The external $c_k^\dagger$ contributes $\xi_k$ and $w\le t/8$. Put
$$
Y=\eta\int_0^\infty e^{-s\eta T} O e^{s\eta T}\,ds .
$$

The integrand has norm at most $\sqrt3 p_{t,L}e^{-st/8}$. To see this without a sum over individual monomial norms, extract from each field's exponential multiplier its largest possible value on the indicated range. At least one factor contributes $e^{-st/2}$ or smaller. Each of at most two opposite-type factors costs at most $e^{st/8}$, and the external mode costs at most $e^{st/8}$. The remaining factors have Fourier coefficients damped by weights of modulus at most one, so (G1) applies. Differentiation gives $[T,Y]=O$ and $\|Y\|\le 8\sqrt3\,p_{t,L}/t$.

Each monomial of $O$ preserves the total number and consists of four physical electron operators. Its free evolution is still of degree four. Each creation or annihilation in the site basis changes the number of doublons by at most one. Therefore $Y$ preserves number and has bandwidth at most four in $\mathcal D$. Extracting its bands by phase conjugation gives
$$
\|[\mathcal D,Y]\|\le 2(1+2+3+4)\|Y\|=20\|Y\|.
$$
In particular $[H,Y]=O+U[\mathcal D,Y]$ is uniformly bounded at fixed $U,t$. The near-stationarity statement in Section F gives
$$
\limsup_L|\langle O\rangle_\phi|\le 160\sqrt3\,U p_t/t\le1920 U.
$$
The constants in both cases hold uniformly over the external mode in the window. In the normal-ordered expansion, equal momenta or products with repeated operators do not invalidate the bandwidth or the free evolution argument.

There are $n=1+\lfloor\log_2(1/w)\rfloor$ retained layers. Summing over them and the residual products gives
$$
\limsup_L \sup_{k\in W}|\langle c_k^\dagger d_k\rangle_\phi|
\le(152\cdot1920\,n+768K)U .
$$
Use (D1), letting $L\to\infty$ first, then $\alpha\downarrow0$ and $\delta\downarrow0$ at fixed $U$. Since $\nu(1-\nu)=63/256$, $152\cdot1920=291840$ and $768K=393216$, the stated (A2) follows. This argument bounds the charge gap from above only. It does not establish a gapless phase.
