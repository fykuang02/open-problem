# Eight-site positivity and the uniform d-wave correlation bound

For the canonical square-lattice Hubbard model of [PC-4354, block H6](https://openrsi.foundation/openrsi-physics/hubbard-2d/#H6), take hopping one and onsite repulsion eight. On even periodic squares at fixed total particle number or fixed counts of each spin, let $r$ and $\Delta_i$ be as in [the original proof, page 1](../submission/H6.pdf). Set $T_*=\min(T,7/20)$. The improved bound is

$$
|\langle\Delta_i^\dagger\Delta_j\rangle|
\le C(1+r)^{-4T_*/(\pi\kappa)},\qquad
\kappa=\frac{3113809114477157622801}{2147483648000000000000}
<\frac{29}{20}.
$$

The constant is uniform in size, particle counts and positive temperature. This includes density $7/8$ on compatible lattices. The sufficient temperature for exponent $1/4$ is $\pi\kappa/16\approx0.28470297806$. At $T=1/4$ the exponent guaranteed here is $1/(\pi\kappa)\approx0.21952703279$. The second H6 target remains open. There is no inference about a transition temperature.

We retain the gauge, angular and spectral arguments of [v1, Sections 1–10](../submission/H6.tex), replacing the estimate for the weighted kinetic energy. [Weighted moment identities](../Extension.md) gives the analytic derivations of the additional six-orbital terms. [A separate feasible point](OBSTRUCTION.md) bounds what can be obtained from this particular finite relaxation.

## 1. Averaging on two overlapping stars

Use the notation of [the weighted identities](../Extension.md), with $\Omega(O)=\sum_i w_i\langle\tau_i O\rangle_\theta$ and $S_w=\Omega(1)$. All $\simeq$ statements allow a bounded additive error, uniform in the parameters there. For fixed local operators the two rules needed below are

$$
\Omega(\tau_j O)\simeq\Omega(O),\qquad
\Omega([H-4N,O])\simeq0 .
$$

These follow from bounded first differences of the weights and stationarity for the perturbed Hamiltonian. There is no assumption of rotation or translation symmetry for the perturbed density. All formulas on short paths hold for sufficiently large tori. The finitely many smaller sizes can be covered by increasing the final constant, since the pair operators are bounded and the exponent is bounded.

For an oriented nearest-neighbor edge $(a,b)$ write the site names also for the corresponding fields. Define

$$
C_b=\sum_{j\sim a,\ j\ne b} c_j,\quad
D_b=\sum_{j\sim b,\ j\ne a} c_j,\quad
U_a=b+C_b,\quad U_b=a+D_b,\quad
v=U_a/2,\quad d=((h^2-4I)c)_a/\sqrt{20}.
$$

Here $h$ is square-lattice adjacency. The six orbitals are $a$, its four neighbors and the normalized second-shell orbital $d$. The eight sites consist of $a,b$ and the three remaining neighbors on each side. Write $B(f,g)=\sum_s(f_s^\dagger g_s+g_s^\dagger f_s)$, $q_{js}=1-2n_{js}$ and $P_j=q_{j\uparrow}q_{j\downarrow}$.

On the six orbitals $[\,\cdot\,]_6$ averages over the four choices of $b$ for a fixed center. On the eight sites $[\,\cdot\,]_8$ averages over the two orientations of a fixed edge. Whenever $\Omega$ is applied to such an eight-site expression, it also averages over the four outgoing directions. The reversed terms then give the same answer up to a bounded error by translating the center by one step and reversing the direction index.

## 2. Two families of identities linking the operators

The letters in [the data](full_data.py) stand for the following generators. They are distinct from the spectral variables and from the Hamiltonian.

| Letter | Six orbitals | Eight sites |
|---|---|---|
| K | $B(a,v)$ | same |
| H | $B(a,b)$ | same |
| Q | $P_a$ | same |
| X | $P_b$ | same |
| R | $\sum_{j\sim a,\ j\ne b}P_j$ | same |
| V | $X+R$ | same |
| Y | $B(v,\sqrt{20}d)$ | $B(v,4D_b)$ |

Put $\mathcal H(w)=(w+w^\dagger)/2$ and $A(w)=(w-w^\dagger)/2$. Each of the 74 products in WORDS acts on the common five sites or contains exactly one Y surrounded by letters K, Q and V. The latter three are independent of the choice of $b$. Since $\sum_{b\sim a}D_b=\sqrt{20}d$, summing over $b$ first proves

$$
\Omega([\mathcal H(w)]_6)\simeq\Omega([\mathcal H(w)]_8)
$$

for each product. The two different outer fields are never equated on an individual edge.

For the 28 products in SKEW use the following two rules. For a word without V, take

$$
G_6=-2K-\tfrac13 B(C_b,\sqrt{20}d)+2(Q+V),\qquad
G_8=-B(b-C_b/3,D_b).
$$

Such a word acts only on $a,b,C_b$. The onsite term minus $4n_j$ is $2P_j-2$. The hopping at the center sums to $-2K$. Apart from constants and terms outside the star, the difference between $H-4N$ and $G_6+G_8$ is

$$
-\sum_{j\sim a,\ j\ne b}B(c_j-C_b/3,D_j).
$$

Both fields in each bond are orthogonal to the three active orbitals, so this difference commutes with the word.

A word containing V uses only K, Q and V. It can act on the entire five-site star but is independent of $b$. Use

$$
G'_6=-2K+2(Q+V),\qquad G'_8=-4 B(b,D_b).
$$

Indeed, the outward hopping on the whole star is $-\sum_{b\sim a}B(b,D_b)$, exactly the four-direction average of $G'_8$. One can take this average inside the commutator because the word is fixed. In either case, writing $G_n(w)$ for the appropriate choice, stationarity and the averaging convention give

$$
\Omega([[G_6(w),A(w)]]_6)+\Omega([[G_8(w),A(w)]]_8)\simeq0 .
$$

The inner brackets denote commutators.

## 3. Three signed moments on the eight sites

Use $e,x$ for $E,X_{\rm sp}$ as in the weighted identities. Write $u=e/4,\ y=4x^2+ex-4,\ \zeta=(e+4x)y$. For spin $s$ and the opposite spin $t$, set

$$
Y_{a,s}=2(U_{a,t}^\dagger a_t-a_t^\dagger U_{a,t})a_s+q_{at}U_{a,s},
\qquad
L_{a,s}=\sum_{j\sim a}q_{jt}c_{js}.
$$

These are the fields $y(E,X_{\rm sp})a_s$ and $EX_{\rm sp}a_s$. Write $\mathcal S_-(f,g)=\tfrac12\sum_s\mathcal H(f_s^\dagger g_s-g_s f_s^\dagger)$. Move $y$ or $ex$ into the first slot of the signed pairing. The remaining factor $e$ expands into four neighbors. By Section 1 of [the weighted identities](../Extension.md),

$$
\begin{aligned}
\nu(ey^2)&\simeq\Omega([\mathcal T]_8), &\mathcal T&=4\mathcal S_-(Y_a,Y_b),\\
\nu(e^3x^2)&\simeq\Omega([\mathcal D_1]_8), &\mathcal D_1&=4\mathcal S_-(L_a,L_b),\\
\nu(e^2xy)&\simeq\Omega([\mathcal M]_8), &\mathcal M&=4\mathcal S_-(L_a,Y_b).
\end{aligned}
$$

For the mixed term we average the orientations only after summing over outgoing directions in $\Omega$. The two neighbor sets are disjoint, so $\mathcal D_1=2B(L_a,L_b)$. Since $[P_j,c_{js}]=2q_{jt}c_{js}$ and the creator has the opposite sign, with $V_a=\sum_{j\sim a}P_j$ and similarly for $V_b$,

$$
\mathcal D_1=-[V_a,[V_b,4B(U_a,U_b)]]/8,\qquad 4B(U_a,U_b)=8K+2Y
$$

in the eight-site notation. Let $\Delta(f,g)=\sum_s(f_s^\dagger g_s-g_s f_s^\dagger)$, $O'_1=\Delta(X_{\rm sp}b,Y_b)$ and $O'_2=\Delta(C_b,Y_b)$. The relations $[R,Y_b]=0$ and $[R,C_{b,s}^\dagger]=-2(L_{a,s}-q_{bt}b_s)^\dagger$ give $\mathcal M=\mathcal H(2O'_1-[R,O'_2])$. These are the expressions implemented in the eight-site checker.

## 4. Combining the bounds

Divide all physical coefficients in [full_data.py](full_data.py) by SCALE. With $w_i$ from WORDS and $v_i$ from SKEW put

$$
W_n=\sum_i C_i\mathcal H(w_i),\qquad A_n=\sum_i SC_i[G_n(v_i),A(v_i)].
$$

Use the nine observables $\mathcal O$ of v1 Section 9 and the [extra six-orbital observables](../Extension.md). Define

$$
L_6=\mathbf z\cdot\mathcal O+\gamma D_*+\xi R_*+\alpha O_1+\beta_1 O_2 .
$$

Here $\mathbf z=(k,p,q,r_0,b_0,\delta_0,m,s_0,\ell)$ is Z. The coefficients $\gamma,\xi,\alpha,\beta_1$ are REBASE, R2, ALPHA and BETA. The coefficients $\tau,\rho,\sigma$ are T, DRESSED and MIXED. The data entry T is unrelated to the physical temperature. The two finite inequalities are

$$
\begin{aligned}
L_6-[W_6+A_6]_6&<\lambda_6 I,\\
[W_8-A_8+\tau\mathcal T+\rho\mathcal D_1+\sigma\mathcal M]_8&<\lambda_8 I.
\end{aligned}
$$

The numerators of $\lambda_6,\lambda_8$ are $21831483718080,5560570996352$ with common denominator $64000000000000$. Apply the positive weighted state and add the inequalities. Sections 2–3 give

$$
\Omega(L_6)+\tau\nu(ey^2)+\rho\nu(e^3x^2)+\sigma\nu(e^2xy)
\le(\lambda_6+\lambda_8)S_w+O(1).
$$

The [band checker](check_band.py) uses the band average $\mathcal A$ of v1 Section 8. The four data arrays U, V, W, H specify Chebyshev series in $u$, of even, odd, even and odd parity respectively, as in v1 Section 10. Correct the last by adding $(r_0-\mathcal A(eH))u$ to obtain $H_*$, so $\mathcal A(eH_*)=r_0$. Write $P_*(e)=e^4/8-e^2-1/2$ and let $J_0$ be the auxiliary polynomial from [Section 3 of the weighted identities](../Extension.md). Its three vanishing kernel entries are checked by both binomial formulas and direct walk counts. With $t_0$ from TAU the certificate is

$$
\begin{aligned}
F={}&(1-k+4\ell-3t_0)e-(p+4\ell)ex^2+qx-me^2x-s_0e^3+t_0xy\\
 &-\tau ey^2-\alpha e^2\zeta-\beta_1 ex\zeta-\rho e^3x^2-\sigma e^2xy,\\
G={}&U+Vx+W(x^2-1)+H_*xy+
       (b_0/2+\xi P_*(e)+J_0(u))y^2 ,\\
G&\ge |F|\qquad (|e|\le4,\ x\in\mathbb R).
\end{aligned}
$$

Under simultaneous sign reversal $F$ is odd and $G$ even. For $G-F$ put $u=2t-1$ and substitute $x=\pm z,\pm1/z$, multiplying the reciprocal branches by $z^4$. Integer Bernstein coefficients are nonnegative on 500 subrectangles in total, covering the four unit squares including the reciprocal endpoints.

Now $\nu(F)\le\mu(G)+O(1)$ by the spectral lemma of v1. By v1 (14)–(15), the $r_0R_0$ and $b_0B_0$ terms cancel. More explicitly, after the two sides are subtracted, the remaining terms give

$$
\Omega(K_0)\le(\mathcal A(U)+2b_0) S_w+
\Omega(L_6)+\tau\nu(ey^2)+\rho\nu(e^3x^2)+\sigma\nu(e^2xy)+O(1).
$$

Since $\Omega(K_0)\simeq\langle K_w\rangle_\theta$, the radial bound follows with coefficient $\lambda_6+\lambda_8+\mathcal A(U)+2b_0=\kappa$. The angular condition of v1 holds strictly because $\pi\kappa^2>28/5$. Integrating the radial interpolation and using gauge parameter $2T_*/(\pi\kappa)$ as in v1 gives the stated decay. Rational enclosures for the threshold and exponent use Machin's identity and alternating-series bounds.

## 5. What the integer programs check

- [Six orbitals](check_star.py) use $S=(\sqrt{20})^{N_d}$. Scaling each generator by two and the Hamiltonians by three, adding the four directions and taking transposes yields the congruence $384 S(\lambda_6 I-L_6+[W_6+A_6]_6)S$ times SCALE. All 4,096 pivots in 49 particle-count blocks are checked.
- [Eight sites](full/verify8.py) use independent permutations on the two triples of outer neighbors. The [integer basis and sign conventions](full/README.md) retain every irreducible representation. The option --all tests 597 sectors, 30,976 pivots and maximum block size 524, covering dimension 65,536 with multiplicities. The symmetry decomposes the operator without restricting the state.
- The integer Schur updates in v1 subtract a diagonal allowance after floor division. Each update is a lower bound in positive-semidefinite order on the exact Schur complement. Strict positivity of the pivots proves positivity by reverse induction.
- The optional [direct check](full/audit8.py) constructs the operators on the original 16 fermionic modes and verifies their action on the integer basis. It requires NumPy and SciPy. The six standard-library checks use the [recorded integer data](full_data.py) and [witness vectors](witness_data.py) alone. Run them here with Python 3.10 or later.

~~~text
python -B -S replay.py
~~~

See the [recorded output](replay.txt). These checks establish the finite inequalities. The analytic reduction above is submitted for expert review.
