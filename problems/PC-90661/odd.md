# The odd ring sector and the one-particle finite-size gap

I extend the [finite argument](finite.md) to the two particle counts needed on **each** even ring, $N=L$ and $N=L-1$. The price of making the hopping signs favorable is only $O(1/L)$ in the total energy. In this appendix, "odd" refers to the number of electrons, not to $L$.

## 1. Boundary signs

Write $M=\lfloor N/2\rfloor$ for the number of down spins and $N-M$ for up spins. At the cut, multiply the wrapping hopping in each direction by $\chi_\sigma=(-1)^{N_\sigma-1}$. The ground energy in this sector changes by at most $C/L$. In either direction of comparison distribute the relative phase uniformly by a site gauge. On a real ground vector of the starting Hamiltonian the imaginary current terms have zero expectation and the real change has norm at most $C L(1-\cos(\pi/L))$. The variational principle in both directions proves the assertion. The original periodic sector minimum equals the unrestricted minimum at fixed $N$ by SU(2), since the central weight occurs in every multiplet of the appropriate parity. With the new signs the species-ordered matrix is irreducible with nonpositive off-diagonal entries.

Equation (F1) of [finite.md](finite.md) holds unchanged for centered lists of lengths $N,M$. To verify the boundary convention in the [nested wave, (4)–(9)](https://arxiv.org/pdf/cond-mat/9908114#page=4), put
$$
 R_{aj}=\frac{x_a-t\sin k_j-i}{x_a-t\sin k_j+i},
 \qquad D_{ab}=\frac{x_a-x_b-2i}{x_a-x_b+2i}.
$$
The twisted equations are
$$
 e^{iLk_j}=\chi_\uparrow\prod_a R_{aj},\qquad
 \prod_j R_{aj}=\frac{\chi_\downarrow}{\chi_\uparrow}\prod_{b\ne a}D_{ab}.
$$
Indeed, move the first electron, carrying momentum $k_j$, to the last place around the ring. The coordinate and momentum cycles together contribute no permutation sign. If it is up, each spin factor loses $R_{aj}$, leaving $\chi_\uparrow$ with the plane wave. If down, also move its assigned rapidity $a$ to the end. The spin-permutation factor changes by $\prod_{b\ne a}D_{ab}^{-1}$ and the spin factors relative to the up case gain precisely $\prod_l R_{al}$. This gives $\chi_\downarrow$. The contact equations are local and unchanged. Compare also [Peres et al., (20)–(21)](https://arxiv.org/pdf/cond-mat/9709144#page=10). Each ratio is minus the exponential of the corresponding real phase. The required exponential signs are $(-1)^{N-1}$ and $(-1)^{M-1}$, giving exactly the centered parities.

For even $N$ this spin twist is trivial and the previous proof goes through also for even $M$: the XXX ring is even, and the boundary signs supply precisely the two favorable species signs missing from the original proof. For odd $N=2M+1$ the auxiliary spin ring has a diagonal $\pi$ twist. The off-diagonal spin exchange has the opposite sign at the seam. The same Marshall sign still makes the spin ground state strictly positive after the sign change, since the displacement across the seam is even. The [XXZ continuation](oddxxz.md) supplies ordered real centered roots for the ground **energy** of that spin chain. The [spin endpoint lemma](spin.md) proves uniqueness amongst ordered real ground roots, invertibility of the spin Jacobian and nonvanishing of the Bethe vector for both parities.

## 2. Conclusion for odd $N$

The three spin endpoint facts replace the untwisted XXX inputs in [finite.md](finite.md). Reflection with reversal again fixes the unique ordered ground roots. The Slater and Marshall sign argument gives nonzero overlap for small positive $t$, with the favorable hopping signs. In the continuation, the upper spin bound now uses $(N-M+1)\pi>(M-1)\pi$ for the limiting left side as $x_M-t\to+\infty$. The forbidden-return energy coefficient and simplicity argument are unchanged. Hence (F1) with centered lists represents the signed-boundary ground energy also for odd $N$.

By the [finite counting estimate](quadrature.md) and the boundary comparison of §1, for $N=L,L-1$ the original periodic energies obey
$$
 E_0(L,N)=L e(N/L)+o(1).
$$
This error is in **total** energy. Particle-hole transformation on the even ring gives $E_0(L,L+1)=E_0(L,L-1)+U$. The left derivative obtained in the main proof therefore yields
$$
 E_0(L,L+1)+E_0(L,L-1)-2E_0(L,L)
 \longrightarrow U-2\mu_-=\Delta_c(U).
$$
This is milestone 3, with no interchange of a fixed-density thermodynamic limit and a finite difference.
