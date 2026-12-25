# Weighted moment identities for the H6 extension

This note supplies the analytic identities used in the [eight-site proof](eight/README.md). We use the canonical ensemble, weights and radial interpolation of [v1, Sections 2 and 5–9](submission/H6.tex) at hopping one and repulsion eight. The argument applies at fixed total particle number or fixed counts for both spins. All polynomials and all supports used below are fixed independently of the torus size.

## 1. Moving operators between the two slots

Use $\theta$ for the interpolation parameter called $b$ in v1. With $H_\theta=H-\delta(A+\theta K_w)$ set

$$
\Omega(O)=\sum_i w_i\langle\tau_i O\rangle_\theta,\qquad
S_w=\Omega(1),\qquad E=\sum_{|j|=1}\tau_j,\qquad
\mathcal D=[H-4N,\,\cdot\,],\qquad X_{\rm sp}=(\mathcal D-E)/4 .
$$

Write $\simeq$ for equality up to a bounded additive error, uniform in volume, separation, particle counts, temperature and $\theta$. For a fixed translation $j$, v1 (4) gives
$\sum_i|w_{i+j}-w_i|=O(1)$ and hence $\Omega(\tau_j O)\simeq\Omega(O)$. The projected Gibbs density commutes with $H_\theta-4N$. In the commutator with $\tau_i O$, only perturbing bonds within a fixed distance $c$ of $i$ contribute. Consequently

$$
|\Omega(\mathcal D O)|
\le C_O\delta\sum_i w_i\sum_{|j-i|\le c} w_j=O(1)
$$

by $2w_iw_j\le w_i^2+w_j^2$ and (4). This argument uses stationarity of the perturbed state and permits nonuniform weights.

Let $\mathcal H(M)=(M+M^\dagger)/2$. For spin-indexed fields define

$$
\mathcal S_\pm(f,g)=\tfrac12\sum_s \mathcal H(f_s^\dagger g_s\pm g_s f_s^\dagger).
$$

Translation of the entire product moves each shift onto the other slot with its displacement reversed. The product rule and $\mathcal D(f^\dagger)=-(\mathcal D f)^\dagger$ move $\mathcal D$ to the other slot with the same sign, in either product order. Thus $E$ and $\mathcal D$ are symmetric up to bounded errors. They commute exactly since the unperturbed $H-4N$ is translation invariant. Writing $a_s=c_{0s}$, $p a=p(E,X_{\rm sp})a$ and similarly for $q$, v1's functionals satisfy

$$
\mu(pq)\simeq\Omega(\mathcal S_+(pa,qa)),\qquad
\nu(pq)\simeq\Omega(\mathcal S_-(pa,qa))
$$

for real polynomials $p,q$. The fixed number of transfers preserves the error bound. Positivity on the full frequency axis comes separately from the finite-volume spectral lemma of v1, Section 7. In that lemma the charged fields act on the full Fock space with the sector projection in the density matrix. No occupation formula at a fitted chemical potential is needed.

For example, inserting $e$ between $p$ and $q$ gives a sum over the four neighbors. Averaging this sum with its edge reversal changes $\Omega$ only by $O(1)$, by shifting the summation center one step and reversing the direction index. Thus the factor for a single edge averaged over orientations is four. This works even when $p$ and $q$ differ.

## 2. Two-step paths and the unsigned fourth moment

Let $h$ denote the square-lattice adjacency matrix. Use the six orthonormal orbitals $a$, the four neighbors $b_j=c_j$ and $d=((h^2-4I)c)_0/\sqrt{20}$ in each spin. The squared norm of the unnormalized shell is $4+4\cdot 2^2=20$. Put $U_s=\sum_{j\sim0}b_{js}$, $Q_{js}=1-2n_{js}$, and use $t$ for the spin opposite to $s$. Here $B(r_s,f_s)=r_s^\dagger f_s+f_s^\dagger r_s$ is a **single-spin** bond. All sums over distinct neighbors below are ordered.

Define

$$
D_*=\sum_s\left(\sqrt{20}\,B(a_s,d_s)Q_{0t}
-\sum_{j\ne k,\ j,k\sim0}B(b_{js},b_{ks})Q_{jt}\right).
$$

The first term sums over two-step walks with distinct endpoints. Translating each midpoint to the origin gives the second term bijectively, with the parity operator still at the starting endpoint. The translation estimate proves $\Omega(D_*)\simeq0$.

With $e,x$ denoting the variables of $E,X_{\rm sp}$, put $y=4x^2+ex-4$. Write $Y_s=(ya)_s$ and $Y_{js}=\tau_jY_s$. By v1, Section 8,

$$
Y_s=F_t a_s+Q_{0t}U_s,\qquad F_t=2(U_t^\dagger a_t-a_t^\dagger U_t).
$$

Define $J_{jk,s}=b_{js}^\dagger b_{ks}-b_{ks}^\dagger b_{js}$ for neighbors of the center, and set

$$
R_*=\sum_{j\ne k,\ j,k\sim0}
\left(\tfrac12\sum_s Q_{js}Q_{ks}+2J_{jk,\uparrow}J_{jk,\downarrow}\right),
\qquad P_*(e)=e^4/8-e^2-1/2 .
$$

For distinct nonadjacent sites $j,k$, use the same $J_{jk,s}$ with the fields at those sites. The canonical anticommutation relations give

$$
\{Y_{js}^\dagger,Y_{ks}\}
=(h^2)_{jk}Q_{jt}Q_{kt}-[F_{jt},F_{kt}]c_{js}^\dagger c_{ks},
\qquad [F_{jt},F_{kt}]=-4(h^2)_{jk}J_{jk,t}.
$$

Indeed, the mixed terms vanish since neither center occurs among the other center's neighbors. In the commutator of the one-body matrices of $F_{jt}$ and $F_{kt}$ the only surviving contractions pair common neighbors. Taking the Hermitian part of $J_{jk,t}c_{js}^\dagger c_{ks}$ gives $J_{jk,t}J_{jk,s}/2$. The spin mean therefore gives $(h^2)_{jk}$ times the displayed summand of $R_*$.

Move one $y$ to each slot of $\mu(P_*y^2)$. The two odd fields anticommute beyond distance two. At the center, axial two-step displacement and diagonal displacement, the two-step walk counts are $4,1,2$ and the four-step counts are $36,16,24$. The corresponding entries of $P_*(h)$ are $0,1,1$. Nearest-neighbor entries vanish by bipartiteness. Recenter the remaining two-step walks at their midpoint as for $D_*$. It follows that

$$
\mu(P_*y^2)\simeq\Omega(R_*).
$$

## 3. The auxiliary polynomial

Let $u=e/4$ and let $J_0$ be even. If the entries of $J_0(h/4)$ at displacements $(0,0),(2,0),(1,1)$ vanish, then $\mu(J_0(u)y^2)\simeq0$. Indeed those displacements represent all even distances at most two up to square-lattice symmetries of the **kernel**. The other entries contribute zero by the same support and bipartiteness argument. No spatial symmetry of the density matrix is required.

The three entries for $u^{2m}$ are

$$
4^{-2m}\binom{2m}{m}^2,\qquad
4^{-2m}\binom{2m}{m+1}^2,\qquad
4^{-2m}\binom{2m}{m}\binom{2m}{m+1}.
$$

In coordinates $i_1+i_2,i_1-i_2$, a step changes each coordinate by an independent sign, giving these counts. The first three even powers give independent columns, since the two noncentral rows for powers two and four are proportional by column to $(1,2)$ and $(16,24)$ respectively. The first three even Chebyshev polynomials span the same space. Hence the three conditions determine the $T_0,T_2,T_4$ coefficients uniquely after the higher ones are fixed. The [band checker](eight/check_band.py) also verifies the three zeros by direct walk recursion. All walk counts here hold once the torus is large enough to prevent wraparound for the fixed degrees. The remaining finitely many sizes cost a uniform change of the correlation prefactor by the operator norm bound.

## 4. The two signed moments on six orbitals

Let $\zeta=(e+4x)y$ and $Z_s=\mathcal D Y_s$. Then

$$
\begin{aligned}
(E^2a)_s&=4a_s+\sqrt{20}\,d_s,\qquad
(EX_{\rm sp}a)_s=\sum_{j\sim0} Q_{jt} b_{js},\\
Z_s&=\big[-16n_{0t}+4U_t^\dagger U_t-2\sqrt{20}\,B(a_t,d_t)\big]a_s\\
&\quad -8\sum_{j\sim0} B(a_t,b_{jt})Q_{js}a_s
+2F_t U_s+Q_{0t}(E^2a)_s+4Q_{0t}(EX_{\rm sp}a)_s .
\end{aligned}
$$

For the expansion, apply the product rule to $Y_s$, using $\mathcal D Q_{0t}=F_t$, $\mathcal D a_s=U_s+4Q_{0t}a_s$ and $\mathcal D U_s=(E^2a)_s+4(EX_{\rm sp}a)_s$. For $H=-K+8D$ the hopping commutator in v1, Section 6 gives the square bracket as $[-K,F_t]$. The interaction contributes $[8D,F_t]=16\sum_j B(a_t,b_{jt})(n_{js}-n_{0s})$. Since $n_{0s}a_s=0$ and $F_tQ_{0t}=-2\sum_j B(a_t,b_{jt})$, the interaction times $a_s$ and $4F_tQ_{0t}a_s$ combine into the term with coefficient $-8$. The [operator routines](next/alt/z_operators.py) implement this expansion.

The first section now gives

$$
\begin{aligned}
O_1&=\mathcal S_-(E^2a,Z), &\nu(e^2\zeta)&\simeq\Omega(O_1),\\
O_2&=\mathcal S_-(EX_{\rm sp}a,Z), &\nu(ex\zeta)&\simeq\Omega(O_2).
\end{aligned}
$$

These are the physical observables before integer scaling. To see the signs in the combined inequality, write $F=F_{\rm rest}-\alpha e^2\zeta-\beta_1 ex\zeta$ and $G=G_{\rm rest}+(\xi P_*+J_0)y^2$. The inequality $\nu(F)\le\mu(G)+O(1)$ implies

$$
\nu(F_{\rm rest})\le \mu(G_{\rm rest})
+\Omega(\gamma D_*+\xi R_*+\alpha O_1+\beta_1 O_2)+O(1)
$$

for any fixed $\gamma$. This is the six-orbital contribution used together with the edge identities in the eight-site bound.
