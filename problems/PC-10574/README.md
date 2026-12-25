# A lattice velocity resolution and Euler evolution in the tracial spin sector

For [PC-10574](https://openrsi.foundation/openrsi-physics/commons/p/PC-010574/) I obtain an operator construction with a specified restriction on tests and states. At the first ring harmonic the velocity grid has exactly equal squared weights $1/L$ at every size. The resulting normalized spin correlator at fixed nonzero harmonic $m$ and time $L\tau$ converges to $\sin(J\pi^2m\tau)/(J\pi^2m\tau)$. At every fixed positive harmonic the same construction streams in normalized Hilbert–Schmidt norm at times of order the circumference. Adjoint tests supply negative harmonics. This treats equilibrium fluctuations at infinite temperature. It leaves open a pointwise Hermitian spinon occupancy interpretation and nonlinear hydrodynamics in general ensembles.

[Bulchandani and Ha](https://arxiv.org/pdf/2407.08727) give the kinetic prediction and discuss a possible microscopic Lax correspondence. The [quantum Calogero result](https://arxiv.org/pdf/2609.03018) cautions against identifying eigenvalues after freezing without proof. See also the [spin-chain Dunkl construction](https://arxiv.org/pdf/2606.20168). I use a complex exchange matrix on the ring. The key extra steps are a one-sided Fourier commutator, an estimate for its collective correction and a simple-path resolvent identity giving the exact uniform first-harmonic weights and the same limiting velocity law at all fixed positive harmonics.

## Operators and claims

Put $\theta=\pi/L$, $z_i=\exp(2i\theta i)$ where the index in the exponent labels the site, $F=\mathrm{diag}(z_i)$, and denote the swap by $P_{ij}$. Let $R$ be the row with entries $\sigma_i^z$ and $e$ the column of identities. Set
$$
 K_{ij}=a_{ij}P_{ij},\quad a_{ij}=2\theta z_j/(z_i-z_j),
 \qquad M_{ij}=-d_{ij}P_{ij},\quad d_{ij}=\frac{\mathrm i J\theta^2}{2\sin^2(\theta(i-j))}
 \quad(i\ne j).
$$
Choose $K_{ii}=0$ and $Me=0$. Since $a_{ji}=\overline{a_{ij}}$, $K$ is Hermitian. Auxiliary matrix products retain the order on the spin space. The signed operator measure and its modes are
$$
 s_i(f)=\sigma_i^z(f(K)e)_i,\qquad Q_m(f)=L^{-1/2}RF^m f(K)e .
$$
The integral $s_i(1)$ is twice the longitudinal spin. The measure is supported in $[-\pi,\pi]$. For continuous $f$, the site formula is a limit of operators of bounded range in the tracial norm $\|A\|_2^2=2^{-L}\mathrm{Tr}(A^\dagger A)$, uniformly as $L$ grows. It need not be Hermitian for real $f$.

Write $Q_n=Q_m(k^n)$ at fixed $m>0$, with $k$ the velocity label before multiplication by $J/2$. On setting $D_m=[H,\cdot]/(Jm\theta)$, the result is
$$
 D_1 Q_1(f)=Q_1(k f)\quad\text{(subscripts on functions denote harmonics)},\qquad
 \|D_m Q_n-Q_{n+1}\|_2=O_{m,n}(L^{-1/2}(1+\log L)^n).
$$
Here and below $D_1 Q_1(f)$ uses harmonic one. In particular the exact first harmonic resolves into eigenoperators at frequencies $J\theta k$. For every polynomial $p$, fixed harmonic $m>0$ and fixed scaled time $\tau$,
$$
 \lim_{b\to\infty}\limsup_{L\to\infty}
 \left\|Q_m(p,t=L\tau)-
 Q_m\left(p\sum_{a=0}^b\frac{(\mathrm i J\pi m\tau k)^a}{a!}\right)\right\|_2=0 .
$$
This is the weak velocity-test formulation of $\partial_\tau s+(Jk/2)\partial_x s=0$ for $x=i/L$, with spatial test $\exp(2\pi\mathrm i m x)$. At zero harmonic every moment is conserved. For negative harmonics take the adjoints of the positive modes with conjugate tests. This convention gives the usual real spin field upon velocity integration. A fixed choice of the complex row formula for **both** signs of $m$ is not asserted to stream. The estimates below also allow completion in continuous velocity tests **after** the fluctuation limit.

## Finite ring identities

Dropping an additive constant, $\mathrm i H=\sum_{i<j}d_{ij}P_{ij}$. The swap law gives $\dot R=-RM$ and $\dot K=[M,K]$. To check the latter, diagonal terms sum an odd cotangent times the even inverse square on a ring. In entry $ij$ the two terms involving only $ij$ cancel. For each third site $l$, expand the two commutators and use
$P_{ij}P_{il}=P_{jl}P_{ij}=P_{il}P_{lj}$. Equality reduces to
$$
 d_{il}(a_{lj}-a_{ij})=d_{jl}(a_{il}-a_{ij}),
$$
which follows by inserting $(z_i-z_j)^2=-4z_i z_j\sin^2(\theta(i-j))$. Consequently
$$
 \dot Q_m(f)=L^{-1/2} R[F^m,M] f(K)e,\qquad [F,M]=\mathrm i J\theta FK .
$$
The second identity uses the same sine formula. These prove the zero and first harmonic statements, including arbitrary spectral projectors.

## A simple-path formula for the exchange resolvent

Here is a direct proof of the spectral grid which also determines **all** first-harmonic weights. Write $A=(a_{ij})$ for the scalar matrix with zero diagonal, $V$ for the set of sites, and $w$ for a complex spectral parameter. For a subset $S\subset V$ let
$$
 \mathcal D_S(w)=\sum_{M} w^{|S|-2|M|}
         \prod_{\{i,j\}\in M}(-a_{ij}a_{ji}),
$$
where $M$ runs over matchings of $S$, including the empty matching. For a path $\gamma=(x_0,\ldots,x_s)$ of **distinct** sites, denote by $a_\gamma$ and $P_\gamma$ the ordered products of the edge coefficients and swaps, respectively, from left to right. Length-zero paths have both products equal to the identity. I claim
$$
 [(w-K)^{-1}]_{ij}=
 \frac{1}{\mathcal D_V(w)}
 \sum_{\gamma:i\to j}\mathcal D_{V\setminus\gamma}(w)\,
                              a_\gamma P_\gamma .                         \tag{A}
$$
Paths in this formula have no repeated sites, so only the length-zero path contributes on the diagonal.

To prove (A), call the numerator $N_{ij}$ and multiply $N$ on the right by $w-K$. A term from $NK$ appends a final step to a simple path. There are three possibilities.

1. The new endpoint $j$ was unvisited. This gives a simple nonempty path $\gamma$ ending in $j$, with factor $\mathcal D_{S\cup\{j\}}$ where $S=V\setminus\gamma$.
2. The new step immediately reverses the preceding step. The two swaps cancel. For the remaining path $\gamma$ ending in $j$ this yields the factor $\sum_{b\in S}a_{jb}a_{bj}\mathcal D_{S\setminus\{b\}}$.
3. The new step closes a longer suffix $j,b_1,\ldots,b_q,j$ with $q\ge2$. The swap product on that suffix is the cycle $(b_1\,b_2\,\ldots\,b_q)$ fixing $j$. Rotating the list of $b$'s leaves this permutation, the preceding path, and the unvisited set unchanged. The sum of the scalar coefficients over these rotations vanishes. In fact, relative to the cycle product on the $b$'s, the sum is
$$
 \sum_{(b,b')}\frac{a_{bj}a_{jb'}}{a_{bb'}}
 =2\theta z_j\sum_{(b,b')}
       \left(\frac{1}{z_b-z_j}-\frac{1}{z_{b'}-z_j}\right)=0 ,
$$
with $(b,b')$ successive along that cycle.

Splitting a matching according to the partner of $j$ gives
$$
 \mathcal D_{S\cup\{j\}}=w\mathcal D_S-
            \sum_{b\in S}a_{jb}a_{bj}\mathcal D_{S\setminus\{b\}} .
$$
Thus the first two cases cancel the $wN$ term for each nonempty remaining path. For a length-zero remaining path the first case is absent, leaving $\mathcal D_V I$. This proves (A) as a rational identity.

In fact $\mathcal D_S=\det(wI-A_{SS})$. In the permutation expansion any cycle of length at least three cancels by exactly the same insertion identity. To group permutations unambiguously, choose the least site in all cycles of length at least three and vary its insertion point in its own cycle with all other data fixed. The surviving transpositions and fixed points give the matching sum. In particular with $G=(wI-A)^{-1}$ the prefactor for each path in (A) is
$$
       \mathcal D_{V\setminus\gamma}/\mathcal D_V
                     =\det G_{\gamma,\gamma}
$$
by the complementary principal minor identity, or by Schur complementation.

The scalar circulant has eigenvectors $(z_i^p)_i$ and eigenvalues
$\lambda_p=\theta(1-L+2p)$, $0\le p<L$. Pairing opposite displacements gives the eigenvalue at $p=0$. For $0\le p<L-1$ use $a_{ij}(z_j/z_i-1)=-2\theta z_j/z_i$ off the diagonal and sum the nonconstant harmonic to get $\lambda_{p+1}-\lambda_p=2\theta$. Hence (A) proves the asserted grid for $K$, since a Hermitian matrix has a resolvent pole at every eigenvalue. The aligned spin sector realizes the entire grid.

## Exact first-harmonic weights

Put $r_w(k)=1/(w-k)$ and $T_m(w)=\langle Q_m(1),Q_m(r_w)\rangle$ with the tracial inner product. For any path in (A) let $C$ be its site set, $c=|C|$, and $x$ its first site. Its swap product is one cycle on $C$, taking the last site to $x$. The normalized spin trace of $\sigma_j^z\sigma_x^z P_\gamma$ equals $2^{1-c}$ for $j\in C$ and zero otherwise. Indeed a basis configuration contributing to the trace must be constant on $C$, and a spin outside it has zero mean. Thus the path contributes
$$
 \frac{2^{1-c}}{L}\det G_{C,C}
      \left(\sum_{j\in C}z_j^{-m}\right) z_x^m a_\gamma .                 \tag{B}
$$

For $m=1$ all paths of positive length cancel. Close the ordered list into a directed cycle and group all choices of starting point. The full cycle product, the minor and the spin sum stay fixed. The remaining sum over the omitted edges $(y,x)$ is
$$
          \sum_{(y,x)}\frac{z_x}{a_{yx}}
            =\frac{1}{2\theta}\sum_{(y,x)}(z_y-z_x)=0 .
$$
Only length-zero paths remain. Therefore
$$
        T_1(w)=\frac{1}{L}\operatorname{Tr} G
              =\frac1L\sum_{p=0}^{L-1}\frac{1}{w-\lambda_p}.
$$
Taking residues and using orthogonality of the distinct eigenoperators of $D_1$ proves
$$
 \left\|Q_1(\mathbf 1_{\{\lambda_p\}})\right\|_2^2=\frac1L
       \quad(0\le p<L).
$$
In particular the spin correlation at this harmonic is exactly
$L^{-1}\sum_p \exp(\mathrm i J\theta\lambda_p t)$.

To compare with the empirical Eq. (81) of Bulchandani and Ha, use $q=2\pi/L$, $k_p=-\pi+2\pi p/L$ and $e_0(k)=J(k^2-\pi^2)/4$ on this interval. Then $e_0(k_p+q)-e_0(k_p)=J\theta\lambda_p$. The grid is symmetric, so the sum can be written with cosines. The spin normalization $S^z=\sigma^z/2$ introduces another factor $1/4$. This proves the finite-ring formula in that convention.

## Locality of the site operator

For a translation-covariant column $Y$ the mean squared tracial norm over sites bounds any individual entry by equality. Applying $K$ increases the root mean square by at most $\pi$. Thus we may approximate $K^n e$ by induction. Suppose $Y_j$ is already of fixed range $r$ around $j$ with uniformly bounded tracial norm. In $(KY)_i$ retain sites at periodic distance at most $A>2r$ and use
$P_{ij}=\tfrac12\sum_{\alpha=0}^3\sigma_i^\alpha\sigma_j^\alpha$
with $\sigma^0=I$ in the tail. Replace $\sigma_j^\alpha Y_j$ by its normalized trace there. This gives only on-site terms. In the remainder, entries at two tail sites separated by more than $2r$ have zero cross trace by centering. Cauchy–Schwarz and $\sum_{\mathrm{dist}>A}|a_{ij}|^2=O(1/A)$ bound the error by $O_r(A^{-1/2})$. The induction starts with $e$. Uniform polynomial approximation handles continuous tests by the grid bound. This notion does not require absolute summability of the cotangent.

## Euler correction

For fixed $n$ each entry of $K^ne$ is a sum over translated walks with $n$ steps. A fixed sequence of displacements has operator norm at most one before scalar coefficients, support on at most $n+1$ vertices, and the sum of absolute coefficients is at most $(C(1+\log L))^n$ since $|a_{ij}|=\theta/|\sin(\theta(i-j))|$. The same applies after on-site multiplication at the starting point. For any such column $Y$ and fixed nonzero integer $c$,
$$
 \left\|\sum_j z_j^c Y_j\right\|_4=O_n(\sqrt L(1+\log L)^n)
$$
in normalized Schatten norm for $L>|c|$. For each walk subtract its tracial mean, which drops out of the sum. In the fourth moment of the translated sum each surviving quadruple has no isolated support. Its overlap graph has at most two components. After choosing one free translation per component, each link in a spanning forest allows at most $(n+1)^2$ relative translations. The products are bounded by 16, proving the estimate by summing with the triangle inequality.

Expand
$$
 D_m Q_n=\frac{1}{m\sqrt L}\sum_{a=0}^{m-1} RF^{m-a}K F^a K^ne.
$$
Moving $K$ to the right gives the leading term $Q_{n+1}$ plus finitely many terms proportional to
$\theta L^{-1/2} RF^b B F^c K^n e$,
where $b,c\ge1$, $b+c=m$, $B_{ij}=P_{ij}$ off diagonal and zero on the diagonal. Indeed $[F,K]=2\theta BF$. Write $B$ as the full Pauli sum above minus twice the auxiliary identity. Each full term is a product of two Fourier sums with nonzero harmonics. Hölder with the fourth-moment bound gives the stated error. The diagonal subtraction is smaller by the same estimate on a single sum. In particular $\|Q_n\|_2=O_n((1+\log L)^n)$ before further improvement.

## Bounded limiting moments and finite times

The error cannot simply be iterated under the unbounded scaled generator. Instead $D_m$ is self-adjoint in the trace inner product. Moving it from one side to the other at fixed moment orders costs $o(1)$ by the preceding estimates. Hence
$$
 \langle Q_a,Q_b\rangle=\langle Q_0,Q_{a+b}\rangle+o(1).
$$
For fixed $n=a+b$, (C) below identifies the spin moment on the right.

## Every fixed positive harmonic has the same limiting spin moments

The simple-path formula gives a quantitative comparison. For fixed $m\ge1$ and each fixed $n\ge0$,
$$
 \langle Q_m(1),Q_m(k^n)\rangle
            =\frac1L\sum_{p=0}^{L-1}\lambda_p^n+O_{m,n}(L^{-1}).          \tag{C}
$$

To see this, first fix $C$ and the start $x\in C$. The sum of $a_\gamma$ over all orders of the remaining sites is $\prod_{y\in C\setminus\{x\}}a_{xy}$. After removing the common numerator $(2\theta)^{c-1}\prod_{y\ne x,\ y\in C} z_y$, this is the identity for products of inverse differences along a path. Induct on $c$ by choosing the second site $y$ and using the partial fractions of $\prod_{y\in C\setminus\{x\}}(u-z_y)^{-1}$ at $u=z_x$.

Next sum (B) over starts. The total contribution of $C$ becomes
$$
 \frac{\theta^{c-1}}{L}\det G_{C,C}
     \left(\prod_{y\in C}z_y\right)
     \left(\sum_{j\in C}z_j^{-m}\right)
     h_{m-c}(z_C),                                                      \tag{D}
$$
where $h_s$ is the complete homogeneous symmetric polynomial of degree $s$, taken as zero for $s<0$. Indeed the relevant divided difference is
$\sum_{x\in C}z_x^{m-1}/\prod_{y\in C\setminus\{x\}}(z_x-z_y)=h_{m-c}(z_C)$,
by expanding the same partial fractions on the full set $C$ at infinity. Only $c\le m$ contributes.

Take $|w|=R>\pi$. The circulant $G$ has constant diagonal $g$, norm at most $(R-\pi)^{-1}$ and $\sum_{ij}|G_{ij}|^2=O_R(L)$. For each fixed $2\le c\le m$,
$$
     \sum_{|C|=c}|\det G_{C,C}-g^c|=O_{c,R}(L^{c-1}).
$$
Every nonidentity determinant term contains two off-diagonal factors. Bound their product by half the sum of squared absolute values, bound the other factors by the norm, and sum over the remaining $c-2$ indices. As the other factors in (D) besides the prefactor are bounded at fixed $m$, replacing the minor by $g^c$ costs $O_{m,R}(1/L)$ in total.

For the constant-minor part, sum the Laurent polynomial in (D) over ordered distinct indices and divide by $c!$. Removing distinctness costs $O_m(L^{c-1})$ before the prefactor. The unrestricted sum vanishes for $L>m$. In every monomial each site except the chosen $j$ has a strictly positive power at most $m$, and there is at least one such site. Its independent root-of-unity sum is zero. This proves $T_m(w)=T_1(w)+O_{m,R}(L^{-1})$ uniformly on the circle. Extracting the coefficient of $w^{-n-1}$ gives (C).

Together with the generator-transfer estimate, (C) gives for every polynomial $p$
$$
 \lim_{L\to\infty}\|Q_m(p)\|_2^2
                  =\frac{1}{2\pi}\int_{-\pi}^{\pi}|p(k)|^2\,dk .
$$
Thus the limiting velocity-test space is the uniform $L^2$ space in $k$. In particular, for every fixed nonzero harmonic the spin correlation at time $L\tau$ converges, by the time-evolution estimate, to
$$
 \frac{1}{2\pi}\int_{-\pi}^{\pi}\exp(\mathrm i J\pi m\tau k)\,dk
             =\frac{\sin(J\pi^2m\tau)}{J\pi^2m\tau},
$$
with value one by continuity at zero.


## Finite Euler times

Finally differentiate the degree-$b$ approximant in the time claim. At fixed $b$ the generator defect vanishes in the large-ring limit except for the missing highest derivative term. Integrating the defect using unitarity bounds the limiting error by
$\|p\|_\infty (|J\pi m\tau|\pi)^{b+1}/(b+1)!$.
This proves the evolution claim without exchanging the two limits.

## Polarized product equilibria

The same result for the spin correlator holds with an overall factor $1-r^2$ if the state is a product with probabilities $p,1-p$ of the $\sigma^z$ eigenvalues $+1,-1$, $r=2p-1$. Work with the inner product $\operatorname{Tr}\rho X^\dagger Y$ and center the spin at each site in $R$. At nonzero harmonics modulo $L$, $Q_m(1)$ is unchanged. The state commutes with $H$ and the row equation still holds since the column sums of $M$ vanish. In (B) the factor $2^{1-c}$ becomes
$$
 w_c=p^c(1-r)^2+(1-p)^c(1+r)^2
$$
by the same constant-spin condition on the cycle. In particular $w_1=1-r^2$. The rotation cancellation is unaltered and the weights are exactly $(1-r^2)/L$. In (D) use $(2\theta)^{c-1}w_c/L$ as prefactor. Its fixed-$c$ size gives the same error estimate and only the singleton contributes in the limit.

For clarity, there is no tracial Hölder step needed in this extension. For a product of two centered nonzero Fourier sums in the generator defect, expand its squared state norm directly. Every term is an ordered product of four centered translated local factors for fixed walks. Any factor on a support disjoint from the others makes the product expectation zero by independence. The same forest count gives $O_n(L^2)$ quadruples per four fixed walks, and the operator norm bound on each ordered product is unchanged. Summing scalar coefficients gives the previous defect estimate. For the single-sum bounds use two factors. The state norm of a column is controlled by $\|K\|$ under left multiplication as before, and the locality argument uses the product expectation to center tail terms. Self-adjointness of $D_m$ and isometry of time evolution hold by stationarity. Negative harmonic spin correlations follow by adjoints, since the evolved longitudinal spins commute with $\rho$. At either fully polarized endpoint the centered spin correlator vanishes identically.

Thus the $S^z$ result at fixed nonzero harmonic and Euler time has prefactor $(1-r^2)/4$ multiplying the sinc function. With $r=\tanh\tilde h$ this is the fixed-harmonic version of Eq. (79) of Bulchandani and Ha. This extension uses a product ensemble with a chemical potential for magnetization. It does not require a magnetic term in the evolution Hamiltonian.

## Checks and boundaries

Run **python -I -B -X utf8 check.py** with NumPy. Dense spin matrices through six sites check the signs, grid, projector evolution and the nonzero second-harmonic defect at finite size. The test also compares every first-harmonic weight with $1/L$ and evaluates (D) independently at $m=2$, $w=4\mathrm i$. The proof leaves open identification of individual Bethe species and uniform control as the Fourier index grows with size.
