# H7. An upper bound on canonical charge gaps at U = 8

This research note gives an analytic reduction and a finite integer certificate. The model, particle counts and normalizations follow [H7](https://openrsi.foundation/openrsi-physics/hubbard-2d/H7/). Set hopping to one. Use the nearest-neighbor square torus with $4\mid L$, $V=L^2$, $r=7/16$, $N=2rV$. Put
$$
H=T+8\mathcal D,\qquad T=-\sum_{i,j\sim i}c_i^\dagger c_j,\qquad
\mathcal D=\sum_x n_{x\uparrow} n_{x\downarrow}.
$$
Here $i$ denotes a site and a spin, and $j$ runs over its four neighbors of that spin. Each hopping direction occurs once. With $E(M)$ the minimum at total number $M$, define
$$
D_q=\frac{E(N+q)+E(N-q)-2E(N)}q,\qquad 1\le q=q_L=o(V).
$$

**Claim.** For every such sequence,
$$
\limsup_L D_q\le 4.99,\qquad
\limsup_L D_q\le 4.57\quad\text{if all sufficiently late }q\text{ are even or if }q\to\infty .
\tag{1}
$$
In particular the two-electron difference is at most **9.14** in the limit superior, and the whole-stripe difference divided by $L$ is at most **4.57**. All bounds are one-sided. They allow a positive gap.

**Energy input.** Use $\liminf E(N)/V\ge-K$ with $K=162613/200000$. This is the [H13 theorem](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H13-energy-lower/Solution.lean#L23764-L23768) with its [definition](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H13-energy-lower/Hubbard.lean#L148-L156). Its real, balanced-sector minimum equals the full canonical minimum. Indeed the Hamiltonian is real symmetric and invariant under spin SU(2). Every irreducible spin multiplet at an even electron count has integer spin, hence contains a zero spin projection vector. This observation applies at $N\pm q$ for even $q$ as well. We use H13 as a mathematical input. Its Lean build was not repeated.

## 1. Checking the earlier bound of 11.458

Write $\bar i$ for the other spin at the same site and set
$$
A_i=(1-n_{\bar i})c_i,\quad B_i=n_{\bar i}c_i,\qquad
T(X)=-\sum_{i,j\sim i}X_i^\dagger X_j.
$$
For this section only the lower-case letters denote **operators**
$$
d=\mathcal D/V,\quad t=T/(2V),\quad a=T(A)/(2V),\quad b=T(B)/(2V),\quad
R=\widehat N/(2V),\quad h=1-2R.
$$
$R,h$ are scalars in the current particle sector. For a family of odd tests $f_i$ of a single charge sign define
$$
M=\sum_i f_i^\dagger f_i,\qquad Q=(2V)^{-1}\operatorname{Re}\sum_i f_i^\dagger[H,f_i],
\qquad \operatorname{Re} X=(X+X^\dagger)/2.
$$
The local identities used below are
$$
\begin{array}{c|c|c}
 f & M/(2V) & Q\\ \hline
 A^\dagger+\lambda B^\dagger &h+d+\lambda^2(R-d)&
 -(1-\lambda)(t+a-b)+\lambda^2[-t+8(R-d)]\\
 c &R&-t-8d\\
 B &d&-t+a-b-8d
\end{array}
\tag{2}
$$
The mass identities use the two orthogonal occupancy projectors. For the commutators, the identities are linear in each onsite and bond term of $H$. Only tests at their endpoints contribute. Thus checking the onsite operator on the four-state space and one kinetic bond on the sixteen-state space proves the identities on every lattice by the CAR embedding. [check_local.py](check_local.py) does this by exact signed occupation matrices. It checks the two pure coefficients and their sum to identify the quadratic polynomial, and the specified rational combination separately. For example, the real part of the kinetic numerator for adding with $A^\dagger$ is $-T-T(A)+T(B)$, while with $B^\dagger$ it is $-T$. For removing with $B$ it is $-T+T(A)-T(B)$.

At fixed doublon count, the hopping $T(A)$ moves one single to an empty site. There are at most four moves per empty site. The hopping $T(B)$ moves a doublon to a neighboring single, with at most four moves per doublon. The empty-site count is $V(h+d)$. Hermitian absolute row sums give
$$
-2(h+d)\le a\le 2(h+d),\qquad -2d\le b\le 2d.
\tag{3}
$$

For the plus and minus trials take the first two rows of (2) with $\lambda=21/100$. On the current input sector let $S=M^{1/2}$. The trace-preserving channel with Kraus operators $f_i S^{-1}$ changes the electron count by one with the chosen sign. Its energy increment is the expectation of
$$
\Phi^*(H)-H=2V S^{-1}Q S^{-1}+\tfrac12 S^{-1}[S,[S,H]]S^{-1}.
\tag{4}
$$
This follows by expanding both commutators. No commutativity of $Q$ and $M$ is required.

For all sectors $N+j$, $|j|\le q$, eventually $3V/4\le N+j\le15V/16$. Both masses are at least $V/8$. On a hopping step the two eigenvalues $u,v$ of the diagonal $M$ differ by at most two since the doublon count changes by at most one. The absolute factor multiplying the hopping entry in the last term of (4) is
$$
\frac{(u-v)^2}{2\sqrt{uv}(\sqrt u+\sqrt v)^2}\le32/V^2 .
$$
There are at most $4V$ allowed hops per configuration. Hence this term has norm at most $128/V$. The minus branch has constant mass. The changes of $d$ under the respective dual channels are
$$
\frac{\lambda^2(R-d)}{V[h+d+\lambda^2(R-d)]},\qquad -\frac{d}{VR}.
$$
These follow from the changes of the doublon count on the allowed moves, and have magnitude at most $1/V$.

Bare $c_i$ and $c_i^\dagger$ trials have mass at least $3V/4$ and $\|[H,c_i^{(\dagger)}]\|\le12$. From either neighboring ground state the cost to reach the other number is at most 32. Thus $H/V\ge-K-o(1)-32q/V$ uniformly on the visited sectors. In the plus row of (2) put $t=H/(2V)-4d$ and use (3). In both rows the coefficient of $H$ is negative. Substitute the lower bound before congruence by $S^{-1}$, then replace $R$ by $r$ with uniform error $o(1)$. The resulting upper bounds for (4) are $F(d)+o(1)$ and $G(d)+o(1)$ where
$$
m(z)=1/8+z+\lambda^2(r-z),\quad
F(z)=\frac{(1-\lambda)(K/2+1/4+8z)+\lambda^2(K/2+8r-4z)}{m(z)},\qquad
G(z)=\frac{K/2-4z}{r}.
$$
Direct expansion gives
$$
28\,000\,000\,000\,m(z)[5.729-F(z)-G(z)]
=45917463-6614451872z+244710400000z^2>0.
$$
Its discriminant is negative and $m(z)>0$ for $z\ge0$. Use the affine majorant $5.729-G$ on the plus branch. The two branches start at the same ground state. At step $j$ their mean doublon fractions differ by at most $2j/V$, enough because $G$ is affine. On summing $q$ steps and dividing by $q$, the total error is $o(1)+O(q/V)$. The variational principle gives $\limsup D_q\le5.729$, hence $11.458$ for the two-electron difference.

## 2. A common set of moments for the two signs

We next improve the result by allowing finite-range filtered operators. The coefficients below are kept fixed as $L$ grows. Pass to a subsequence attaining the limit superior of $D_q$ and take further subsequences so that
$$
p=\lim_L [E(N+q)-E(N)]/q,\qquad m=\lim_L [E(N-q)-E(N)]/q
$$
exist. Both numbers are bounded in magnitude by 32 as above. Here $m$ is the cost of **removing** an electron. We need both signs on one set of limiting moments.

### Simultaneous concentration

A local average is a sum of translates of bounded even local operators divided by $V$, with range independent of $L$. All averages used preserve the total particle count. For a fixed finite list of Hermitian averages $X_i$ there exist normalized vectors $\phi_L$ in the $N$ sector such that
$$
\langle H\rangle_{\phi_L}-E(N)=o(1),\qquad
\|(X_i-x_i)\phi_L\|=o(1)
\tag{5}
$$
for some real $x_i$ after a subsequence. This is concentration in total energy excess, with no assumption on fluctuations of an initial eigenvector.

To prove it, set $\omega=V^{-1/4}$ and choose a real smooth compactly supported $g$ with $\int g^2=1$. Starting with a ground vector, successively apply $\omega^{-1/2}g((X_i-z_i)/\omega)$ with outcome measure $dz_i$ and Born weights. For each $X$ the averaged dual map on $B$ is
$$
\int |\widehat g(k)|^2 e^{ikX/\omega} B e^{-ikX/\omega}\,dk
$$
by spectral decomposition and Plancherel with the unitary Fourier convention. Evenness of the weight and Taylor expansion bound the norm change by $C_g\omega^{-2}\|[X,[X,B]]\|$. Local even terms on disjoint supports commute. Counting overlapping supports gives a double commutator of order $1/V$ for $B=H$ and $1/V^2$ for $B=(X_j-z_j)^2$ by the product rule. The centers stay bounded on outcomes of positive weight. Immediately after the $j$th step its squared deviation is $O(\omega^2)$. Later steps change its conditional average by $O(\omega^{-2}/V^2)$ per step. Energy excess is nonnegative on each final vector. The average of the sum of all squared deviations and the excess tends to zero. Select an outcome achieving a vanishing sum and pass to convergent centers.

For every fixed local average $X$ the vectors also satisfy $\langle[H,X]\rangle=o(1)$. For Hermitian $X$, vary by $e^{isX}$ with either sign of fixed $s$. The second derivative of the energy is bounded by $\|[X,[X,H]]\|=O(1/V)$. Use the variational lower bound and (5), then split non-Hermitian $X$ into its Hermitian parts.

### Passing from one test to $q$ particles

For each test family take $M,Q$ as in (2), and $B=M/(2V)$. Include all Hermitian coefficient averages of $B,Q$ in (5), using real polarization of a finite basis. Then (5) holds simultaneously for every fixed real coefficient vector. Add separate bare tests $\sqrt\eta\,c_i^{(\dagger)}$ of the chosen sign with $\eta>0$. Now $c_\eta V\le M\le C_\eta V$ on every visited sector. These are independent Kraus labels, so the masses and numerators add.

The last term of (4) still has norm $O_\eta(1/V)$. Indeed $\|[M,[M,H]]\|=O_\eta(V)$ by locality. On the sector the map $\mathcal L_S(Y)=SY+YS$ has inverse given by integrating $e^{-uS}Y e^{-uS}$ over $u\ge0$, of norm at most $1/(2\sqrt{c_\eta V})$. Since $\mathcal L_S$ commutes with the commutator by $S$,
$$
[S,[S,H]]=\mathcal L_S^{-2}([M,[M,H]]).
$$

Every fixed local average $X$ has $\|\Phi^*(X)-X\|=O_\eta(1/V)$, and the same holds for its square. In fact
$$
\Phi^*(X)-X=[S,X]S^{-1}+S^{-1}\sum_i f_i^\dagger[X,f_i]S^{-1},
$$
where $\|[M,X]\|=O_\eta(1)$, $[S,X]=\mathcal L_S^{-1}([M,X])$, and each $[X,f_i]$ has norm $O(1/V)$. The estimates for squares follow by expansion. These formulas use the restrictions of the same number-preserving observables on the input and output sectors. Thus after any $j\le q$ steps the mean square deviations in (5) are still $o(1)+O_\eta(q/V)=o(1)$. If the limiting mass and numerator are $b_*,u_*$ for the regularized tests, then the expectation of $B^{-1/2} Q B^{-1/2}$ converges uniformly to $u_*/b_*$. To verify this, replace each outside factor by $b_*^{-1/2}$ using Cauchy and the scalar Lipschitz bound for the function on the mass interval applied in the spectral measure of $B$. The middle factor is bounded. No operator Lipschitz assertion is needed.

Apply (4) $q$ times from $\phi_L$, divide by $q$, and use the variational principle. Take the volume limit at fixed $\eta$, multiply the inequality by the limiting mass, then send $\eta$ to zero. For every test on the common state the limiting quantities obey
$$
Q_+\ge p\,B_+,\qquad Q_-\ge m\,B_-.
\tag{6}
$$
This notation denotes scalar quadratic forms in the test coefficients. It includes zero limiting mass. The two output states need not be identical.


## 3. Filtered addition and removal

The bare tests in (6) give $m r\le -t-8d$ and $p(1-r)\le -t+8(r-d)$, using the limiting expectations of (2) with $R=r$. Since $t\ge-4r$, $m\le4$ and $p<14$. If $p<-10$ there is nothing left to prove.

There is an extra constraint for even increments. With $\eta^+=\sum_x(-1)^{x_1+x_2}c_{x\uparrow}^\dagger c_{x\downarrow}^\dagger$ and $\eta^-=(\eta^+)^\dagger$ one has
$$
[H,\eta^+]=8\eta^+,\qquad [\eta^-,\eta^+]=V-\widehat N.
$$
The kinetic part cancels on each bond since the endpoint signs are opposite. The other identities are onsite. Hence raising never kills a nonzero vector below half filling, by the difference of squared norms. Iterate from an exact ground state to get $E(N+q)-E(N)\le4q$ for even $q$ and large $L$. For odd $q$ use this for $q-1$ followed by the bare one-electron estimate. Thus $p\le4$ in either of the stronger cases of (1).

For removal use all translates, for both spins, of the field
$$
P_0(\epsilon/4)c+P_1(\epsilon/4)B,
\qquad \epsilon(k)=-2(\cos k_1+\cos k_2),
$$
where the polynomials are real of degree at most six and act by Fourier multiplication. For addition take adjoints. Here $B_i$ denotes the doublon field of (2). These tests have fixed finite range. Include also all finite-range moment averages below in the subsequence selection. Averages over translations, square symmetries, spin flip and complex conjugation are permissible **after** deriving (6), since the summed inequalities are linear and invariant. Equivalently, average the entries that occur in these inequalities.

Write $\int$ for normalized summation over momentum and spin, $(2V)^{-1}\sum_{k,\sigma}$, with a volume limit understood for the indicated moments. Use the unitary Fourier convention. Suppress the spin and use real parts of mixed entries. Define
$$
n=\langle c_k^\dagger c_k\rangle,\quad
\ell=\operatorname{Re}\langle c_k^\dagger B_k\rangle,\quad
z=\langle B_k^\dagger B_k\rangle,\quad
w=\operatorname{Re}\langle B_k^\dagger[H,B_k]\rangle.
$$
All spin averages can be taken first. By the CAR the two mass matrices are positive semidefinite,
$$
M_-=\begin{pmatrix}n&\ell\\\ell&z\end{pmatrix},\qquad
M_+=\begin{pmatrix}1&r\\r&r\end{pmatrix}-M_- .
$$
Indeed for the same spin the mixed and doubly projected anticommutators at sites $x,x'$ both equal $\delta_{xx'}n_{x,\mathrm{opp}}$. We have
$$
\int(n,\ell,z)=(r,d,d),\quad
\int\epsilon(n,\ell,z)=(t,y,b),\quad
a=t-2y+b,\qquad \int w=-2y-8d.
$$
The last identity follows from (2). The energy forms, under the filtered integrals, are
$$
Q_-=\begin{pmatrix}
-\epsilon n-8\ell&-\epsilon\ell-8z\\
-\epsilon\ell-8z&w
\end{pmatrix},
\quad
Q_+=\begin{pmatrix}
\epsilon(1-n)+8(r-\ell)&\epsilon(r-\ell)+8(r-z)\\
\epsilon(r-\ell)+8(r-z)&w-t+8r+2y+\epsilon j
\end{pmatrix}.
\tag{7}
$$
Here $C_{xy}=\sum_\sigma(c_{x\sigma}^\dagger c_{y\sigma}+c_{y\sigma}^\dagger c_{x\sigma})$ and $j=r-\langle C_{xy}^2\rangle/4$ with a uniform bond average.

For the first rows of (7), use $[H,c_k]=-\epsilon c_k-8B_k$. In the real mixed term the commutator may be transferred to the bare leg by the stationarity following (5), applied to the integrated product of the two fields with any fixed polynomial multiplier. In particular the off-diagonal element of $Q_+-pM_+$ is $(\epsilon-p)(r-\ell)+8(r-z)$. For the last diagonal entry the difference of the two real numerators is the integrated real expectation of $\{[B_k,H],B_k^\dagger\}$, because $\operatorname{Re}\langle B_k[H,B_k^\dagger]\rangle=\operatorname{Re}\langle[B_k,H]B_k^\dagger\rangle$ by taking the adjoint. Only the mixed entry above requires stationarity. Its real-space kernel is supported on the site and its four neighbors by graded locality. The site coefficient is $-t+8(r-d)-(-2y-8d)$ from (2). On a bond with Hamiltonian $-C_{xy}$, summing over its two orientations and both spins gives
$$
\sum_{i=(x,\sigma),(y,\sigma)}\{[B_i,-C_{xy}],B_{i'}^\dagger\}
=C_{xy}^2-\widehat n_x-\widehat n_y ,
$$
where $i'$ is the opposite endpoint with the same spin, $\sigma$ runs over both spins and $\widehat n$ counts both spins. The identity is verified in [check_local.py](check_local.py). Division by four gives the neighbor coefficient $-j$. Its transform is $\epsilon j$. No pointwise statement of stationarity for an individual Fourier mode is required.

## 4. Exact exclusion on the limiting moments

Use $T_i$ for Chebyshev polynomials of the first kind with argument $x=\epsilon/4$. Use moments $\int T_i f$ for $f=n,\ell,z$ through index 13 and $f=w$ through index 13 as well, with its final coefficient identically zero. Eliminate the four zeroth moments. The free moments $\int x^{2i}=\binom{2i}{i}^2/4^{2i}$ count closed square-lattice walks, since the two diagonal coordinates take independent signed steps. Odd moments vanish. There is no wrapping for these fixed degrees at large $L$.

Each variable has modulus at most 200. Indeed $|T_i|\le1$, $0\le d\le1$, $\|C_{xy}\|\le2$ and the mass entries are bounded by one. For $w$ use Cauchy and Parseval,
$$
\int \|[H,B_k]\phi_L\|^2
=\frac1{2V}\sum_i\|[H,B_i]\phi_L\|^2\le24^2.
$$
The onsite commutator has norm at most eight, and the four bonds contribute at most four each by the triangle inequality.

For a symmetric two-by-two array $F$ let $G(F)_{ai,bj}=\int T_iT_j F_{ab}$, ordered by field first, then $0\le i,j\le6$. The identities $2T_iT_j=T_{i+j}+T_{|i-j|}$ and $\epsilon T_i=2(T_{i+1}+T_{|i-1|})$ suffice. If $p\in[l,u]$ and $p+m\ge g$, the following six matrices must be positive semidefinite in the limit,
$$
G((1\pm x)M_-),\quad G((1\pm x)M_+),\quad
G(Q_--(g-u)M_-),\quad G(Q_+-lM_+).
$$
The first four follow from positivity of the masses, the last two from (6) and the lower bounds on the costs. For each pair of signs the verifier takes minus first.

The scalar nonnegative forms are $d,r-d,2(h+d)\pm a,2d\pm b$ with $h=1-2r$, then nine plaquette inequalities and finally $K+2t+8d$ from H13. Each plaquette row in [gap8.json](gap8.json) takes the dot product with $(1,r,d,t,a,b,j)$ and divides by $10^5$. To prove these cuts take one four-site square with its four edges counted once. Use the operators
$$
\left(I,\ \widehat N_\square/8,\ \mathcal D_\square/4,\
T_\square/4,\ T_\square(A)/4,\ T_\square(B)/4,\
\widehat N_\square/8-\sum_{\langle x,y\rangle\in\square}C_{xy}^2/16\right).
$$
Averaging over all placements gives the required expectations, since every edge belongs to two plaquettes. Multiply the unscaled operator by 16. The verifier constructs the signed Fock matrix on each of the 25 fixed-spin-count sectors and checks strictly positive leading minors by fraction-free elimination. This uses the ordinary plaquette, without extra periodic edges.

The certificate covers $[-10,4]$ with $g=457/100$ and $[4,14]$ with $g=499/100$. At the shared endpoint use the first bound. Each box contains an integer factor $R_i$ for each matrix or scalar $G_i$ above, in order. The sum
$$
\sum_i\operatorname{tr}(R_i G_i R_i^{\mathsf T})/10^{24}
=c_0+\sum_s c_s X_s
$$
must be nonnegative. There are $2+4\cdot13=54$ moment coordinates and the constant term. The exact check gives $c_0+200\sum_s|c_s|<0$ on every box. This contradiction proves (1). No floating-point property of a solver is needed. The checkers [verify_gap8.py](verify_gap8.py) and [cross_gap8.py](cross_gap8.py) use different polynomial representations, Fock orders and positivity tests. The minimum margin times $10^{12}$ rounded down is $16\,463\,771$.
