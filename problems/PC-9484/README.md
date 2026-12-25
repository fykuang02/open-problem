# A permutation-independent obstruction for finite-temperature tensor states

[PC-9484](https://openrsi.foundation/openrsi-physics/commons/p/PC-009484/) asks for an exact finite-temperature eigenstate construction. This partial result rules out a class of constructions in a particular certified nonintegrable family. Consider periodic spin one-half chains
$$
 H_N=-\sum_j(J Z_j Z_{j+1}+h Z_j+\Gamma X_j),\qquad J h\Gamma\ne0.
$$
The absence of extra fixed-range conserved sums is proved in [Chiba](https://arxiv.org/abs/2307.16703), (1), (10) and the associated proof. Let $0<|\beta|<\infty$. The Gibbs energy per site stays separated from zero. Indeed $p_N=N^{-1}\log\operatorname{Tr}e^{-\beta H_N}\ge\log(2\cosh\beta\Gamma)$ by Jensen in the product $X$ basis, and $\beta p'_N\ge p_N(\beta)-p_N(0)>0$ uniformly for $N\ge3$.

**Obstruction.** No sequence of pure states represented on trees of uniformly bounded degree and uniformly bounded Schmidt rank on every tree edge can be locally thermal for this family. The leaves are the physical spins in **any** placement, and the tree and placement may change at each size. In fact one fixed window of even sites, depending only on the two bounds, contains a pair whose $ZZ$ discrepancy is bounded away from zero uniformly at large sizes. The offending pair may change with the state.

This includes bounded-bond open or periodic matrix products after any permutation, in particular folding the antipodal pairs into neighboring sites as in constructions inspired by [Chiba and Yoneta](https://arxiv.org/abs/2403.12330). Bounded blocks can be split into leaves at a constant cost. It includes fixed-depth local circuits on an antipodal product of Bell pairs, since folding turns a nearest-neighbor layer into bounded-range gates on a periodic ladder, with bounded multiplication of the bond dimensions at each layer. The assertion does not require the state to be an eigenvector or translation invariant. It leaves other chains and unbounded network ranks open.

## Spatial transfer at fixed nonzero temperature

Write $b=|\beta|$ and absorb the sign of $\beta$ into the couplings, then conjugate by a product of $Z$'s if needed so that $\Gamma>0$. Both changes preserve the desired description of the $Z$ correlations. On piecewise constant spins $s:[0,b)\to\{-1,1\}$ take the finite measure
$$
 d\nu(s)= e^{h\int s}\Gamma^k\,dt_1\cdots dt_k
 \quad(0<t_1<\cdots<t_k<b)
$$
summed over both initial signs and all even numbers $k\ge0$ of flips, including the two no-flip atoms. Define on $L^2(\nu)$
$$
 T(s,s')=\exp(J\langle s,s'\rangle),\qquad
 \langle s,s'\rangle=\int_0^b s(t)s'(t)\,dt,\qquad
 (Sf)(s)=s(0)f(s).
$$
Indeed expanding in insertions of $\Gamma X_j$ in imaginary time gives an even number of flips at every site by the trace. Sorting the sitewise lists recovers the global ordered integral up to null sets. The diagonal exponentials give exactly the displayed field and bond weights. Hence the partition function is $\operatorname{Tr}T^N$ and a pair insertion at distance $r$ gives numerator $\operatorname{Tr}(S T^r S T^{N-r})$. Absolute convergence follows from the factorial denominators of the ordered times.

The real symmetric kernel is bounded and bounded below by a positive constant. Thus $T$ is compact Hilbert–Schmidt with simple positive top eigenvalue $\lambda$ strictly dominant in modulus and a strictly positive normalized eigenfunction $\phi$. This also follows by maximizing the absolute Rayleigh quotient, since replacing a sign-changing function by its absolute value improves it strictly. For fixed $r\ge1$ the thermodynamic two-point limit is
$$
 C(r)=\langle S\phi,(T/\lambda)^r S\phi\rangle_{L^2(\nu)}.
$$
The trace limit follows from square summability of the eigenvalues and strict dominance.

## Why there are infinitely many correlation scales

The operator $T$ has no kernel for either sign of $J$. For $J>0$, expanding the exponential gives
$$
 \langle f,Tf\rangle=\sum_{k\ge0}\frac{J^k}{k!}
 \left\|\int f(s)s^{\otimes k}\,d\nu(s)\right\|^2
$$
for real $f$, with tensor norms over $L^2[0,b]$. If zero, $f$ annihilates polynomials in all linear coordinates of $s$. For finitely many orthonormal coordinates their joint range is bounded so polynomials are dense in the corresponding $L^2$ by compact approximation. A countable complete system generates the path Borel field modulo null sets, since these paths are identified as elements of $L^2[0,b]$ and are recovered almost everywhere by their coordinates. In particular the initial sign is recovered from right averages. Hence $f=0$. Equivalently the argument can be made directly on the pushforward law on $L^2$. For $J<0$ evaluate the positive-$|J|$ operator at $-s$. This reflection on output functions is invertible since reflection changes the measure by a bounded strictly positive density.

Every nonzero-eigenvalue eigenfunction has a continuous representative for the $L^1[0,b]$ path metric because the kernel is uniformly Lipschitz in the first path. Also $\phi$ is bounded below there. In contrast $S\phi$ has **no** continuous representative. At the constant positive path, an atom, its value is positive. For each small $\epsilon$ there is positive measure of paths starting negative with one flip before $\epsilon$ and the other after $b-\epsilon$. Those paths approach the same atom in the metric but the function is negative and bounded away from zero. Removing a null set does not cure this discrepancy.

Consequently $S\phi$ has infinitely many distinct nonzero eigenvalue projections. Squaring eigenvalue ratios, combining equal values, gives
$$
 C(2r)=\sum_{\ell} a_\ell q_\ell^r,\qquad
 0<q_\ell\le1,\quad a_\ell>0,\quad\sum a_\ell=1
$$
with infinitely many distinct $q_\ell$. Using even distances permits negative transfer eigenvalues.

For any two strictly increasing lists of nonnegative integers $p_i,v_j$ of equal length $k$ with $p_i+v_j>0$, the matrix
$$
 [C(2(p_i+v_j))]_{i,j=1}^k
 \tag{1}
$$
has positive determinant. Indeed a finite truncation on at least $k$ distinct points expands by Cauchy–Binet as a sum of products of positive weights and two strictly positive generalized Vandermonde determinants at increasing positive nodes. The sign follows for example by factoring out the ordinary Vandermonde and using nonnegative Schur polynomial coefficients. The full determinant is the limit and bounded below by any such truncation. In particular **any** two separated sets of $k$ even sites have a nonsingular cross-correlation matrix, on ordering by distance to their separating cut.

## From a fixed physical window to an arbitrary tree cut

Let the maximum degree be $\Delta\ge3$, rank bound $D$, and $k=D^2+1$. Mark $W=2\Delta k$ consecutive sites on the even sublattice of a fixed interval. A tree centroid for this marked weight has each incident component of weight at most $W/2$ (move toward any heavier component until none exists). Some incident edge thus separates two groups each containing at least $W/\Delta=2k$ marks. A tree Schmidt rank bound gives a cross-correlation rank bound $D^2$ on these groups: expand the bra and ket in Schmidt coordinates and each ordered pair of indices contributes an outer product of local matrix elements.

One group has at least $k$ marks in the first physical half of the window. If the other has at least $k$ in the second half, take those two sets. Otherwise the other has at least $k$ in the first half and the original group has at least $k$ in the second. In both cases the tree-state matrix on the selected sets is singular, whereas the Gibbs limit matrix is nonsingular by (1). There are only finitely many choices inside the fixed window. The minimum of their smallest singular values is some $\eta>0$. At large $N$ every corresponding finite Gibbs singular value is at least $\eta/2$, forcing a discrepancy of at least $\eta/(2k)$ in some entry. This contradicts convergence for all the fixed local pairs simultaneously. No macroscopic-distance thermal test has been used.

## Reproduction

Run `python -I -B -X utf8 check.py` with NumPy. [The test](check.py) checks Cauchy–Binet and examples of nonsingular minors with six time slices, for both interaction signs. [Output](output.txt) is illustrative. Infinitely many scales follow from the continuous-time argument.
