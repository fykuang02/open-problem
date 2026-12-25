# A low-frequency bound for commutators with the XXX energy current

Write $h_j=\mathbf S_j\cdot\mathbf S_{j+1}$, $\mathbf S=\boldsymbol\sigma/2$, and use the dimensionless Hamiltonian $H=\sum_j h_j$. The dimensionless energy current is
$$
 Q=i\sum_j[h_j,h_{j+1}]
   =\sum_j \mathbf S_j\cdot(\mathbf S_{j+1}\times\mathbf S_{j+2}).
$$
A different nonzero fixed normalization changes constants below. The relation between the XXX boost, Hamiltonian and third charge is classical. See [Grabowski and Mathieu, Eqs. (2.21)–(2.22), (4.6), (4.61)–(4.63)](https://arxiv.org/pdf/hep-th/9411045). We derive the two commutators needed here directly. The argument makes no completeness assumption about the higher charges or the zero-frequency sector.

## Statement and Hilbert space

Expand a finite-support traceless density in Pauli strings. Group strings equivalent by translation, adding coefficients within an orbit. Give the nonempty orbits unit norm and make distinct orbits orthogonal. The completion $\mathcal H$ has the inner product of extensive translation sums per site at infinite temperature. Indeed, on a sufficiently long ring, two individual strings contribute one to the normalized overlap of their translation sums divided by the ring length precisely when they belong to the same orbit. A finite vector means a finite linear combination of this basis. Write $N$ for the span of a string, i.e. rightmost occupied position minus leftmost occupied position plus one, acting as a diagonal operator. Occupied here means nonidentity.

On finite vectors let $L=\operatorname{ad}_H$ and $M=\operatorname{ad}_Q$, with $\operatorname{ad}_A F=[A,F]$. In both cases apply the commutator to a representative, then sum by orbit. Let $P_\delta=\mathbf1_{[-\delta,\delta]}(L)$ and $P_0=\mathbf1_{\{0\}}(L)$ for the self-adjoint closure specified below.

**Proposition.** For every finite $\phi$ there is a finite $C_\phi$ such that
$$
 \delta\|(L+i\delta)^{-1}M\phi\|^2\le C_\phi,\qquad
 \|P_\delta M\phi\|^2\le 2 C_\phi\delta
 \qquad (0<\delta\le1).                                      \tag{B1}
$$
In particular $P_0 M\phi=0$. Also $MP_0\phi=0$ and $P_0MP_0=0$ for the closed operator described below. This is a bound on the amount of spectral weight in intervals centered at zero. It does not imply a smooth spectral density.

## The boost relative to the output string

First work with individual strings on $\mathbb Z$, retaining all their positions. Tildes denote operators on this space. Write $X$ for multiplication by the position of the leftmost occupied site, $\widetilde J=\operatorname{ad}_{\sum_j jh_j}$, and put
$$
 \widetilde B=\widetilde J-X\widetilde L,\qquad
 \widetilde K=[X,\widetilde L].
$$
These formulas have finite sums on individual strings. Both operators are translation invariant. In $\widetilde B$ the coefficient of a bond in each matrix entry is its position relative to the left end of the **output**. This fixes the order of the factors below. They descend to $B,K$ on the orbit space. Descending an invariant matrix means applying it to one input and summing its output coefficients by orbit. On the finite core this preserves products and formal adjoints, since translating an input into a fixed position is equivalent to inversely translating the output.

Jacobi and $[H,\sum_j jh_j]=\sum_j[h_j,h_{j+1}]=-iQ$ give
$$
 [L,B]=-iM+KL,\qquad B^\dagger=B+K,\qquad K^\dagger=-K .
                                                               \tag{B2}
$$
Here $\dagger$ denotes the formal adjoint on the finite core. For the first identity use $[\widetilde L,X\widetilde L]=-\widetilde K\widetilde L$ before descending. No position operator on translation orbits is needed.

Also $[L,M]=0$ on the core. In fact, with $p_j$ the adjacent swap, $h_j=p_j/2-1/4$. In $[\sum p_j,\sum[p_k,p_{k+1}]]$ the four-site terms cancel by Jacobi and commutativity of disjoint swaps. The remaining terms are
$$
 [p_k+p_{k+1},[p_k,p_{k+1}]]=2(p_{k+1}-p_k)
$$
by the braid relation and $p_j^2=1$. Their sum vanishes as a derivation on each local string. All infinite interaction identities here mean equalities of derivations on finite-support operators.

## Domains, length cutoffs and resolvents

Let $\mathcal D_a=\operatorname{Dom}N^a$ for nonnegative integers $a$, with norm $\|N^a v\|$, and $\mathcal D_\infty=\bigcap_a\mathcal D_a$. We record the estimates ensuring that (B2) can be used between resolvents.

* A nonzero commutator of a range-$r$ Pauli monomial with a string requires at least one anticommuting site, which stays occupied. Hence an endpoint moves by at most $r-1$. For fixed finite-range interactions, each column has $O(N+1)$ terms of bounded size, and the same holds for rows by formal adjunction. Only $O(1)$ of these terms can change either endpoint, as the interaction must meet that endpoint or extend past it.
* Thus $K$ is bounded, and $L,M$ are symmetric block-banded matrices in $N$ with diagonal blocks of norm $O(N)$ and uniformly bounded off-diagonal blocks. This follows from the row and column sum bound, also after summing by orbit. Each is essentially self-adjoint on finite vectors by the direct sum of its finite Hermitian diagonal blocks plus a bounded symmetric operator. Denote their closures by the same letters. Both map $\mathcal D_{a+1}$ continuously into $\mathcal D_a$. The coefficients of $B$ have an extra factor at most $N+O(1)$, so $B,B^\dagger$ map $\mathcal D_{a+2}$ continuously into $\mathcal D_a$. Consequently the formal identities and adjunctions hold on $\mathcal D_\infty$ by truncation. No exponential of $B$ is used.

For clarity, compress $L$ to lengths $N\le m$, extending by zero, to obtain $L^{[m]}$. For $a\ge1$,
$$
 \|[N^a,L^{[m]}]v\|\le c_a\|N^{a-1}v\|
$$
uniformly in $m$, since only bounded jumps between adjacent length blocks occur. Integrating the commutator against the unitary evolution and inducting from $a=0$ gives
$$
 \|N^a e^{itL^{[m]}}v\|\le c'_a (1+|t|)^a\|N^a v\| .            \tag{B3}
$$
For finite $v$ these evolutions converge uniformly on compact time intervals in every $\mathcal D_a$. Indeed for $m'>m$ beyond its initial length, the Duhamel difference uses $(L^{[m']}-L^{[m]})e^{isL^{[m]}}v$, supported at the outer boundary $m+1$, with $\mathcal D_a$ norm at most a constant times $m^{-1}\|N^{a+1}e^{isL^{[m]}}v\|$. Apply (B3) on both sides of this insertion. The limit solves the evolution equation of the self-adjoint $L$ by convergence in $\mathcal D_1$, and hence equals $e^{itL}v$. Density extends (B3) to $\mathcal D_a$. In particular $e^{itL}$ preserves $\mathcal D_\infty$. For any fixed $\eta>0$ so do $R_\pm(\eta)=(L\pm i\eta)^{-1}$ by their exponentially damped time-integral representations. All these estimates allow integration on compact $\eta$-intervals away from zero in each graph norm. On $\mathcal D_\infty$, commutation of $L$ and $M$ now implies $R_\pm M=M R_\pm$ by applying $L\pm i\eta$ to both sides.

## A bounded test function and two estimates

For $0<\delta\le1$ use
$$
 f_\delta(x)=\arctan(x/\delta)-\arctan x
   =\int_\delta^1\frac{x}{x^2+\eta^2}\,d\eta,\qquad
 f'_\delta(x)=\frac{\delta}{x^2+\delta^2}-\frac1{1+x^2}.
$$
In particular $\|f_\delta\|_\infty\le\pi/2$. The integrand is the average of the two resolvents. Since $[R_\pm,B]=-R_\pm[L,B]R_\pm$, (B2) gives on $\mathcal D_\infty$
$$
 [f_\delta(L),B]=-i f'_\delta(L) M
   -\tfrac12\int_\delta^1\sum_{\pm} R_\pm(\eta) K L R_\pm(\eta)\,d\eta .
                                                               \tag{B4}
$$
The order $KL$ matters because $\|L R_\pm\|\le1$.

Put $u=M\phi$ and $g(\eta)=\|(L+i\eta)^{-1}u\|=\|(L-i\eta)^{-1}u\|$. Evaluate (B4) between $u$ and $\phi$. The absolute value of the commutator pairing is bounded by $(\pi/2)(\|u\|\|B\phi\|+\|B^\dagger u\|\|\phi\|)$. Thus
$$
 \delta g(\delta)^2
 \le A_\phi+D_\phi\int_\delta^1 g(\eta)\,d\eta,\quad
 A_\phi=\|u\|^2+\tfrac\pi2(\|u\|\|B\phi\|+\|B^\dagger u\|\|\phi\|),
 \quad D_\phi=\|K\|\,\|\phi\|.                                  \tag{B5}
$$
First use $g(\eta)\le\|u\|/\eta$. This gives $g(\delta)\le\delta^{-1/2}(A_\phi+D_\phi\|u\|\log(1/\delta))^{1/2}$. That bound is integrable at zero. Substituting it back into (B5) gives a finite uniform upper bound $C_\phi$ for $\delta g(\delta)^2$. The second inequality of (B1) follows since $\delta/(x^2+\delta^2)\ge 1/(2\delta)$ on $[-\delta,\delta]$.

Finally $P_0M\phi=0$ for every finite $\phi$ by (B1). For any $v\in\ker L$, $\langle v,M\phi\rangle=0$ for this entire core. Essential self-adjointness of $M$ puts $v$ in $\operatorname{Dom}M$ with $Mv=0$. Thus the conclusion covers the whole zero-frequency subspace, including possible conserved densities outside the finite-range hierarchy.
