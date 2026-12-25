# PC-14073 · Exponential trapping for ordered quenches in the exact spin chain

[Physics Commons problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-014073/)

**Partial result, exact many-spin level.** For every fixed $0<\alpha<1$ there is an open cap of homogeneous product preparations about either ordered minimum whose polarization stays in the same cap up to a constant enlargement for times exponential in the chain length. This controls **local quantum states** as well as the signed macroscopic order. No mode truncation, level spacing hypothesis or assumed small-divisor estimate is used. For the high-field polar cap there is an all-time bound. These are confinement statements, without a claim of phase tracking or quasiperiodicity. They do not treat the general spin-wave equations or arbitrary nonresonant orbits.

For comparison see [Defenu, Lerose and Pappalardi](https://arxiv.org/abs/2307.04802), [Lerose et al.](https://arxiv.org/abs/2309.12504) and the conditional two-level result of [Qian, #3096](https://github.com/QingyunQian/OpenProblemHunter/blob/000bfb137f90d706e42b7263af930d50a1304e30/problems/PC-014073-long-range-ising-quench-stability/proof.md). The question asks about nonlinear stability beyond $L^{1-\alpha}$. Here the mechanism is an extensive energy barrier seen in the exact magnetization basis. A static energy estimate on the magnitude of the order alone would allow loss of its sign.

## Model and bounds

Take Pauli matrices and the periodic chain
$$
 H=-\frac J2\sum_{i,j}W_{ij}X_iX_j-h\sum_i Z_i,\qquad
 W_{ii}=0,\quad W_{ij}=d(i,j)^{-\alpha}/\sum_{j'\ne i}d(i,j')^{-\alpha}
$$
for $J>0$, $h\ge0$ and periodic distance $d$. Write $M=L^{-1}\sum X_i$. For $0<h<J$ put $z=h/J$, $r=\sqrt{1-z^2}$, $a=(r,0,z)$ and $e_0=-J(1+z^2)/2$. For a unit Bloch vector $u$ near $a$ start at the product with that polarization. Define
$$
 \Delta=\frac J2((u_z-z)^2+u_y^2),\qquad
 \eta_L=L^{-(1-\alpha)/(2-\alpha)} .
$$
For some constants $C,c,\delta>0$ depending only on the fixed Hamiltonian parameters, if $u_x>0$ and $\Delta\le\delta$, then for $|t|\le e^{cL}$,
$$
 1-\langle a\cdot\sigma_i\rangle_t\le C(\Delta+\eta_L),\qquad
 \Pr_t(M\le0)\le C/L .                                                     \tag{1}
$$
In particular the trace norm distance on any $k$ specified sites to the pure product of direction $a$ is at most $C\sqrt{k(\Delta+\eta_L)}$, by the commuting union bound on the local rank-one projectors and the trace distance bound against a pure state. The negative cap follows by symmetry. At $u=a$ the product approximation for fixed windows becomes exact uniformly on these exponentially long intervals. For fixed nonstationary tilts this bounds their amplitude, not their phase. The small-energy classical orbits on the sphere about this nondegenerate minimum are closed curves by conservation and the absence of other critical points in the punctured cap.

For $h>J$ the corresponding all-time estimate is
$$
 \sup_{t\in\mathbb R}(1-\langle Z_i\rangle_t)
 \le C\big(1-u_z+ \operatorname{Tr} W^2/L\big).                             \tag{2}
$$
The last term is of order $L^{-1}$ for $\alpha<1/2$, $(\log L)/L$ at equality and $L^{-2(1-\alpha)}$ above it.

## Operator coercivity

Write $A=H/L$. Divide the ring into contiguous blocks of sizes $k_b$ between $k$ and $2k$, where $k=\lfloor L^{(1-\alpha)/(2-\alpha)}\rfloor$ for large $L$. Put $p_b=k_b/L$ and let $X_b,Y_b,Z_b$ now denote the block averages. Let $w_{bc}=\sum_{i\in b,j\in c}W_{ij}/L$. Its row sums are $p_b$ and $w_{bc}\ge c_0 p_b p_c$ for distinct blocks by the lower bound on all nonzero entries.

Replacing $W$ by its block-pair average costs at most $C(k/L)^{1-\alpha}$ in the norm of $A$. Indeed the sum of absolute changes divided by $L$ bounds the cost up to $J/2$. Pairs of blocks within distance $8k$ have total mass at most $C(k/L)^{1-\alpha}$, the same before and after averaging. For farther blocks a displacement at most $4k$ changes the raw weight by at most $C k d^{-1-\alpha}$, whose sum for $d>8k$ gives the same bound after normalization. This includes the diagonal cells and the antipodal region.

Define the positive operators
$$
 T_b=1+2/k_b-X_b^2-Y_b^2-Z_b^2,\quad
 D=\sum_b p_b (X_b-M)^2.
$$
Positivity of $T_b$ is the total spin bound $S_b\le k_b/2$. The identity
$\sum w_{bc}X_bX_c=\sum p_b X_b^2-\frac12\sum w_{bc}(X_b-X_c)^2$
and $D=\frac12\sum p_b p_c(X_b-X_c)^2$ now give
$$
 A-e_0+C\eta_L\ \ge\
 c_1\left[D+\sum p_b\{(Z_b-z)^2+Y_b^2+T_b\}\right]=c_1 Q .                \tag{3}
$$
Only sums of squares enter, so noncommuting spin components create no product-order ambiguity. The product preparation has $\langle A\rangle=e_0+\Delta$ exactly.

For any unit vector $\xi$,
$$
 \|(M^2-r^2)\xi\|^2\le C(\langle Q\rangle_\xi+k^{-2}).                      \tag{4}
$$
Indeed $r^2-M^2=D+\sum p_b(T_b-2/k_b+Y_b^2+Z_b^2-z^2)$. For bounded positive operators their squares are bounded by a constant times themselves, and $(Z_b^2-z^2)^2\le4(Z_b-z)^2$. Apply the squared triangle bound and Jensen to vectors. In particular the compression of $A$ to $|M|\le r/2$ is bounded below by $e_0+2g$ for a fixed $g>0$ and all large $L$, since the left side of (4) is then at least $9r^4/16$.

## Preserving the branch

Put $P=1_{A\le e_0+g}$. We claim
$$
 \|1_{|M|\le r/4}P\|\le C e^{-c_2L}.                                       \tag{5}
$$
All statements are in operator norm. In the $X$ basis let $m$ be the number of positive spins so that $M=2m/L-1$. The interaction is diagonal and the field changes $m$ only by one. Thus a diagonal cutoff $\chi(m)$ with successive differences at most $1/w$ satisfies $\|[A,\chi]\|\le h/w$ by summing the individual flip bounds. If $\chi$ is supported inside $|M|\le r/2$, let $A_F$ be the compression there and $A_P$ the low spectral restriction. As a map from $P$ to the forbidden subspace, $B=\chi P$ solves
$$
 A_F B-B A_P=1_F[A,\chi]P.
$$
The spectral gap bounds its norm by $g^{-1}\|[A,\chi]P\|$, by integrating $e^{-sA_F}$ times the right side times $e^{s A_P}$ from zero to infinity. If $\chi$ equals one on a central interval of layers and tapers linearly to zero across $w$ layers on each side, the right support of the commutator lies inside the interval enlarged by $w+1$. Thus the norm of the projection of $P$ onto the initial interval is at most $h/(wg)$ times the norm for the enlarged interval. Choose a fixed integer $w>2h/g$ and iterate for order $L$ steps from $|M|\le r/4$ while staying in $F$. This proves (5) independently of the dimension of the low spectral subspace.

Let $B_-=1_{M\le0}$. Only central layers enter $[H,B_-]$, so $\|[H,B_-]P\|\le C L e^{-c_2L}$ by (5). Also the product law has $\operatorname{Var}(A)\le C/L$. In the expansion into terms, disjoint supports have zero covariance, and at any fixed site the total absolute interaction and field weights in $A$ are $O(1/L)$. Choose $\delta<g/2$ so small that $u_x\ge r/2$. Chebyshev gives $\|(1-P)\xi_0\|\le C L^{-1/2}$ and $\|B_-\xi_0\|\le C L^{-1/2}$, using the independent product measurement of $M$ for the latter. Integrating the commutator on $P\xi_0$ and bounding the discarded vector by unitarity gives
$$
 \|B_-\xi_t\|\le C L^{-1/2}+C |t|L e^{-c_2 L}.
$$
Taking $c<c_2$ gives the probability bound in (1). Equations (3)–(4) control $\langle(M-r)^2\rangle$ by $C(\Delta+\eta_L)$ because on the positive branch $|M-r|\le |M^2-r^2|/r$. Finally
$$
 2(1-r M-z\sum p_b Z_b)
 = D+(M-r)^2+\sum p_b\{Y_b^2+(Z_b-z)^2+T_b-2/k_b\}.
$$
Translation invariance and (3) finish the local bound.

## High field

Let $b_i=(X_i+iY_i)/2$, $n_i=b_i^\dagger b_i=(1-Z_i)/2$, $N=\sum n_i$ and $\tau=\operatorname{Tr}W^2$. The normal term satisfies $\langle b^\dagger W b\rangle\le\langle N\rangle$ since $\|W\|\le1$. The anomalous term satisfies
$$
 |\langle\sum W_{ij} b_i b_j\rangle|
 \le\sqrt{\langle N\rangle(\langle N\rangle+\tau)} .
$$
Apply Cauchy–Schwarz to the vector families $b_i\xi$ and $\sum_j W_{ij}b_j^\dagger\xi$, using $[b_i,b_j^\dagger]=\delta_{ij}(1-2n_i)$ and $W^2\le I$. Therefore
$$
 \langle H+hL\rangle\ge 2(h-J)\langle N\rangle-J\tau/2 .
$$
The initial expectation is at most $hL(1-u_z)$, proving (2). The orders of $\tau/L$ follow by summing the squared row weights.

Run `python check.py` with NumPy for direct small-volume checks of the spectral barrier mechanism and the polar operator bound. The proof of the large-volume statements uses (3)–(5), independently of these tests.
