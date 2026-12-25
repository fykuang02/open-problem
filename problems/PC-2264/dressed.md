# A current with a smaller time derivative

Use the translation-sum Hilbert space and notation of [the boost estimate](boost.md). In units of $J$ write
$$
 H_\lambda=H+\lambda V,\quad
 H=\sum_j\mathbf S_j\cdot\mathbf S_{j+1},\quad
 V=\sum_j\mathbf S_j\cdot\mathbf S_{j+2},\quad
 W=\sum_j\mathbf S_j\cdot\mathbf S_{j+3}.
$$
The term $W$ is an auxiliary observable. It is absent from the Hamiltonian generating the quench. Let
$$
 C_{ab}=\sum_j\mathbf S_j\cdot(\mathbf S_{j+a}\times\mathbf S_{j+a+b}),\quad
 Q=C_{11},\quad P=C_{12}+C_{21},\quad
 Z=P+C_{13}+C_{22}+C_{31}.
$$

## 1. Three exact local relations

With $L_\lambda=\operatorname{ad}_{H_\lambda}$ and $M_\lambda=\operatorname{ad}_{Q+\lambda P}$,
$$
 [H,Q]=0,\qquad [H,P]+[V,Q]=0,\qquad
 [H,Z]+[V,P]+[W,Q]=0 .
 \tag{D1}
$$
These can be checked without any thermodynamic approximation. Expand a bond into equal-axis Pauli pairs with factor $1/4$ and each chirality into signed permutations of $X,Y,Z$ with factor $1/8$. For each pair of words with lengths $l_1,l_2$, hold the first at zero and shift the second through $1-l_2,\ldots,l_1-1$. For the commutator divided by $2i$, multiply at each site, retaining only odd total powers of $i$ and replacing $i,i^3$ by $+1,-1$ respectively. Strip the exterior identities and sum identical words. This gives the zero coefficient list for each of (D1). [The exact checker](check_charges.py) implements these finite sums with the common spin factors removed. In particular $[V,P]$ itself has 48 nonzero orbits. The order-two deformation with a third-neighbor term is motivated by [Surace and Motrunich, Eq. (79)](https://arxiv.org/pdf/2302.12804#page=10).

The first two identities give
$$
 [L_\lambda,M_\lambda]=\lambda^2\operatorname{ad}_{[V,P]},
 \quad L_\lambda(Q+\lambda P)=\lambda^2[V,P].
 \tag{D2}
$$
All identities used as derivations follow from the local orbit cancellations: translated copies in an orbit with total coefficient zero telescope on a local test observable.

## 2. Resolvent estimate at nonzero coupling

Let $a=|\lambda|\le1$, $L=L_\lambda$ and $M=M_\lambda$ for this section. Rebuild $B,K$ of (B2) with density $h_j+\lambda\mathbf S_j\cdot\mathbf S_{j+2}$ in both the Hamiltonian and its boost. Then
$$
 [L,B]=-i(M+\lambda E)+KL,\qquad [L,M]=\lambda^2 D.
 \tag{D3}
$$
Here $E,D$ are derivations of finite-range interactions with uniformly bounded coefficients. In fact the commutator of the Hamiltonian with its boost is the sum over overlapping ordered pairs of densities with positive index separation times that separation and their commutator. With left endpoints grouped into the density above it is polynomial in $\lambda$ and its constant term is $-i Q$. Subtract $-i(Q+\lambda P)$ and divide the difference by $-i\lambda$ to get the interaction for $E$. Equation (D2) gives $D$. Thus $\|Ev\|+\|Dv\|\le C\|Nv\|$ and $\|K\|\le C$. All domain arguments in (B3) hold uniformly: jumps now have width at most two for $L$ and the boundary of the length cutoff occupies at most two blocks.

For either sign set $R=(L\pm i\eta)^{-1}$ and $u=M\phi$ for a fixed finite vector $\phi$. Then
$$
 \|NR\phi\|\le C_\phi\eta^{-2}\qquad(0<\eta\le1)
$$
by (B3) with exponent one and exponential time integration. Write $g(\eta)=\|R u\|$, independent of the sign. As operators on $\mathcal D_\infty$,
$$
 RMR=R^2 M+\lambda^2 R^2 D R .
$$
Indeed $MR-RM=R[L,M]R$. Repeat the pairing of the commutator of $f_\delta(L)$ with $B$ in (B4)–(B5). The term $R^2 M$ gives the same positive integral endpoint $\delta g(\delta)^2$ up to the bounded endpoint at one and a unit-modulus factor. The errors after pairing against $u,\phi$ obey
$$
 |\langle u,RKLR\phi\rangle|\le C_\phi g(\eta),\quad
 |\langle u,RER\phi\rangle|\le C_\phi g(\eta)\eta^{-2},\quad
 |\langle u,R^2DR\phi\rangle|\le C_\phi g(\eta)\eta^{-3}.
$$
The commutator pairing itself stays bounded since $B\phi,B^\dagger u$ are finite and uniformly bounded. Hence for every $0<x\le1$
$$
 xg(x)^2\le C_\phi\left[1+\int_x^1
 g(\eta)(1+a\eta^{-2}+a^2\eta^{-3})\,d\eta\right].
 \tag{D4}
$$
Define $G_\delta=\sup_{\delta\le x\le1}\sqrt{x}\,g(x)$. The elementary bound $g(\eta)\le G_\delta/\sqrt\eta$ in (D4) yields
$$
 G_\delta^2\le C'_\phi
 [1+G_\delta(1+a\delta^{-3/2}+a^2\delta^{-5/2})].
$$
For $\delta=a^{2/3}$ with $a>0$ both coupling terms are bounded. Thus
$$
 \|(L_\lambda+i\delta)^{-1} M_\lambda\phi\|\le C''_\phi\, a^{-1/3}.
 \tag{D5}
$$
This estimate is on the indicated frequency scale. It gives no bound uniform down to arbitrarily small frequencies at fixed nonzero coupling.

## 3. Dressing on this scale

Take $\phi=W$ as a vector of the translation-sum space. Put
$$
 Y=(L_\lambda+i\delta)^{-1}M_\lambda W,\qquad
 Q_* = Q+\lambda P+\lambda^2 Z-\lambda^2Y .
$$
By (D1)–(D2),
$$
 L_\lambda(Q+\lambda P+\lambda^2 Z)
 =\lambda^2 M_\lambda W+\lambda^3([V,Z]-[P,W]).
$$
Therefore
$$
 \|Q_*-Q\|\le C a,\qquad
 \|L_\lambda Q_*\|
 \le C a^3+a^2\delta\|Y\|\le C' a^{7/3}.
 \tag{D6}
$$
Only a Hilbert-space vector is needed for $Q_*$, with no assumption of a uniformly bounded local density. Its extensive expectation is never used. Unitarity and integration of the derivative give, for all real dimensionless times $s$,
$$
 \|(e^{is L_\lambda}-I)Q\|\le C_0(a+|s|a^{7/3}).
 \tag{D7}
$$
For example, the infinite-temperature normalized autocorrelation of the translation sum has real part at least $1-C_0^2(a+|s|a^{7/3})^2/(2\|Q\|^2)$. Its squared norm per site at zero time is $\|Q\|^2=3/32$. This is a dynamical statement at zero bias. The [quench argument](solution.md) gives the separate finite-bias result.
