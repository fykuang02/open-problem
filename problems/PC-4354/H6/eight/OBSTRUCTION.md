# A lower bound on the optimum of the H6 relaxation

The [kinetic energy bound](README.md) uses positive density matrices on six orbitals and eight sites, a finite list of compatibility and stationarity equations, and spectral moment identities. Let $K_{\rm rel}$ be the supremum of the normalized kinetic energy subject to precisely the conditions below. The two certificates give

$$
\frac{4}{\pi}<\frac{1391}{1000}<K_{\rm rel}
\le \frac{3113809114477157622801}{2147483648000000000000}.
$$

The lower bound follows from a feasible point with $K\approx 1.3918119029$. Even the elementary estimate $\pi>3$ suffices to separate $1391/1000$ from $4/\pi$. Thus optimizing the multipliers of these conditions cannot give $\kappa\le 4/\pi$, even with exact spectral positivity. This conclusion concerns the relaxation alone. The witness fails two further marginal tests in Section 4, and it makes no prediction for the kinetic energy of a Hubbard Gibbs state.

To reproduce the lower bound, run the following command in this directory with Python 3.10 or later. The [verifier](obstruction.py) uses only the standard library. See the [recorded output](replay.txt) for the checks.

~~~text
python -B -S obstruction.py
~~~

## 1. Constraints defining the relaxation

We divide the weighted identities of the upper bound by the total weight $S_w$ and set the bounded errors divided by $S_w$ to zero. This defines an abstract optimization problem with exact equalities. Any bound deduced solely from these conditions must hold at each feasible point. The argument requires no strong duality assumption.

Take one positive semidefinite density matrix of trace one on each of the six-orbital and eight-site Fock spaces. Use the four outgoing directions at the center on the six-orbital side and the two orientations of the central bond on the eight-site side. Write $\langle\cdot\rangle_6$ and $\langle\cdot\rangle_8$ for the corresponding averaged expectations.

Denote the six-orbital expectations of the nine observables in [v1, Sections 8–9](../submission/H6.tex) by $(K,P,Q,R,B,D_Q,M,S,L')$, in that order. Write $D_*,R_*,O_1,O_2$ for the expectations of the [additional six-orbital operators](../Extension.md). Impose

$$
D_Q=0,\qquad L'+4(K-P)=0,\qquad D_*=0.
$$

The remaining local conditions use the words and generators defined in the [upper bound](README.md). For each of the 74 entries in `WORDS` in [full_data.py](full_data.py), require equality of the two expectations of the Hermitian part of the word. For each of the 28 entries in `SKEW`, put $A(w)=(w-w^\dagger)/2$ and require

$$
\langle [G_6(w),A(w)]\rangle_6+
\langle [G_8(w),A(w)]\rangle_8=0.
$$

A word containing the letter V uses the second Hamiltonian decomposition. The 102 equations include linear dependencies. We impose no other marginal equalities.

For the spectral variables, take two positive measures on $[-4,4]\times\mathbb R$ with coordinates $(e,x)$. Write $\mu$ for their sum and $\nu$ for their difference, using the same symbols for integration. The $e$-marginal of $\mu$ is the law of $2\cos p_1+2\cos p_2$ for independent uniform angles. Denote its average by $[\,\cdot\,]$. Put

$$
u=e/4,\qquad y=4x^2+ex-4,\qquad
\zeta=(e+4x)y,\qquad P_*(e)=e^4/8-e^2-1/2.
$$

For every polynomial $p$ and every odd polynomial $g$, require

$$
\begin{aligned}
\mu(g(e)x)&=0, & \mu(p(e)(x^2-1))&=0,\\
\mu(g(e)xy)&=[eg(e)]R, & \mu(y^2)&=4+2B,\\
\mu(P_*(e)y^2)&=R_*, & \mu(J_0(u)y^2)&=0 .
\end{aligned}
$$

Here $J_0$ ranges over the even polynomials whose square-lattice kernel $J_0(h/4)$, with $h$ the adjacency matrix, vanishes at displacements $(0,0),(2,0),(1,1)$. The eleven signed identities, read componentwise, are

$$
\begin{aligned}
\nu(e,ex^2,x,e^2x,e^3,xy)
&=(K,P,-Q,M,S,3K),\\
\nu(e^2\zeta,ex\zeta,ey^2,e^3x^2,e^2xy)
&=(O_1,O_2,\langle\mathcal T\rangle_8,
\langle\mathcal D_1\rangle_8,\langle\mathcal M\rangle_8).
\end{aligned}
$$

## 2. Density matrices and exact linear equations

The [integer data](witness_data.py) specify 38 six-orbital vectors and 49 eight-site vectors. On the six-orbital side a vector $v$ represents $Dv/\lVert Dv\rVert$ with $D=(\sqrt{20})^{N_d}$ and $N_d$ the occupation of the outer orbital counting both spins. On the eight-site side the integer coefficients give a vector in the indicated sector of the [orthogonal integer basis](full/README.md), which we normalize in the physical inner product. In each case we mix the resulting rank-one projectors with positive weights summing to one. The vectors need not be mutually orthogonal. This construction gives positive operators on the full Fock spaces.

The [six-orbital](thermal/moments6.py) and [eight-site](full/moments.py) routines evaluate expectations as ratios of integer quadratic forms with explicit scale factors. Two conventions matter. The first routine returns $O_1/64,O_2/64$, so the equations multiply both entries by 64. The second returns the negative of the eight-site commutator expectation. Subtracting its entry from the six-orbital entry gives the required sum.

The unknowns are the 87 weights and the 30 signed moment coefficients in Section 3. The verifier assembles 118 rows from the two trace conditions, three vanishing combinations, eleven signed identities and 102 local equations. The arrays `II` and `JJ` select a square subsystem of order 94. The other 23 unknowns are the entries of `FIX` divided by `DEN`. After clearing denominators column by column, the verifier uses fraction-free elimination and rational back substitution to recover a candidate. It substitutes the result into **all 118 original rows**, checks strict positivity of every weight and verifies $1000K>1391$ by exact comparison. These checks suffice regardless of how the subsystem was selected.

## 3. Positive measures on the full band

The even band moments are $[u^{2j}]=\binom{2j}{j}^2/16^j$, and odd moments vanish. Relative to this common band law, prescribe the following conditional moments of $x$ for the sum and difference of the measures.

$$
\begin{aligned}
\mu_0&=1,\quad \mu_1=0,\quad \mu_2=1,\quad \mu_3=(R-1)u,\\
\mu_4&=\frac54+\frac B8-\frac{R_*}{48}
 +\left(\frac{R_*}{12}-2R+1\right)u^2,\\
\nu_j&=\sum_{i=0}^5 f_{ji}T_{2i+((j+1)\bmod 2)}(u),
\qquad 0\le j\le4.
\end{aligned}
$$

Here $T_k$ is the Chebyshev polynomial of the first kind and the $f_{ji}$ are obtained in Section 2. Substitution gives

$$
\mu(xy\mid u)=eR,\qquad
\mu(y^2\mid u)=4+2B+\frac{4u^2-1}{3}R_*.
$$

Since $[4u^2-1]=[P_*]=0$ and $[P_*(4u^2-1)]=3$, the required two $y^2$ moments follow. The displacement conditions give $[J_0]=[u^2J_0]=0$. Indeed, the diagonal element of $(h/4)^2J_0(h/4)$ involves only the origin, axial two-step sites and diagonal sites, up to lattice symmetries. This verifies the whole family of $J_0$ constraints. The other sum identities follow directly, and the verifier rechecks the signed identities after converting the Chebyshev expansions to powers of $u$.

For each sign set $m_j=\mu_j\pm\nu_j$ and $H=(m_{i+j})_{0\le i,j\le2}$. To prove $H\succ0$ throughout the closed band, split $[-1,1]$ into 48 subintervals. Write $u=(k+t)/24$ for integers $-24\le k<24$ and $0\le t\le1$. The coefficient of $u^i$ at index $j$ in the degree-11 Bernstein basis in $t$ is

$$
24^{-i}\sum_{a=0}^{\min(i,j)}
\binom ia k^{i-a}\frac{\binom ja}{\binom{11}a}.
$$

After clearing positive denominators the verifier checks all three leading principal minors of each of the $2\cdot48\cdot12=1152$ coefficient matrices. All are strictly positive. The Bernstein basis functions are nonnegative and sum to one, so the same positive definiteness holds at every $u$.

For completeness, construct a measure for each sign and each $u$. Set $m_5=0$ and $B'=(m_{i+j+1})_{0\le i,j\le2}$. The matrix $A=H^{-1}B'$ is self-adjoint for the $H$ inner product. In the coordinate basis it satisfies $Ae_0=e_1$ and $Ae_1=e_2$. Its spectral measure at $e_0$ therefore has the prescribed moments through degree four, since

$$
\langle A^i e_0,A^j e_0\rangle_H=m_{i+j},\qquad 0\le i,j\le2.
$$

The symmetric matrix $H^{-1/2}B'H^{-1/2}$ and the corresponding vector $H^{1/2}e_0$ are continuous on the compact band because $H$ is uniformly positive definite. Thus the measures are weakly continuous and have uniformly bounded support. Multiply each by $1/2$ and integrate against the band law to obtain the two required positive measures.

## 4. Two tests that exclude this particular witness

Let $P_j$ denote the on-site fermion parity and $\Pi_a=\prod_{j\sim a}P_j$. For a distinguished neighbor $b$ write $R_a=\sum_{j\sim a,\ j\ne b}P_j$ for the letter R, distinct from the scalar moment $R$ in Section 1. The three terms in $R_a$ are commuting involutions. Expanding the cube gives

$$
\Pi_a=P_b(R_a^3-7R_a)/6,\qquad
P_a\Pi_a=P_aP_b(R_a^3-7R_a)/6.
$$

The verifier evaluates the extra words `XRRR` and `QXRRR` and removes these two entries **before** forming the 118 equations. With the recovered weights it then checks the strict inequalities

$$
\begin{aligned}
\langle\Pi_a\rangle_6-\langle\Pi_a\rangle_8&<-1/20,\\
\langle P_a\Pi_a\rangle_6-\langle P_a\Pi_a\rangle_8&>3/40.
\end{aligned}
$$

Consequently, equality of the full five-site marginals under the same averaging conventions would rule out this particular witness. Whether stronger compatibility conditions can force $K\le4/\pi$ remains open here.
