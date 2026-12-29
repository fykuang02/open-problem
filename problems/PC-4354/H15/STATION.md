# H15 · Momentum stationarity in the canonical ground space

For the [Hamiltonian and pair normalization](README.md), in the two-dimensional limit at total density $\rho=7/8$ we obtain
$$
 \boxed{ A_{00}<0.37820,\qquad A_{0\pi}<0.16173. }
$$
The axial bound is for **site-centered** pairs and includes $(\pi,0)$ after rotation. Both estimates hold for sequences of allowed momenta tending to the indicated mode. Exact $(0,\pi)$ requires an even second period, and exact $(\pi,0)$ requires an even first period. We use exact ground states at fixed total number, either unrestricted in spin or with balanced counts, on compatible rectangles with both lengths diverging. Degenerate ground spaces are allowed. The same result applies to fixed-count states with mean energy above those minima by $o(V)$. An upper cap on energy alone would not justify stationarity.

We first work on periodic rectangles. Opening boundaries or changing hopping phases only on boundary seams costs $o(V)$ in operator norm. The periodic Hamiltonian on the same states then meets the same excess-energy hypothesis. Omitting the corresponding bonds in the pair operator costs $o(1)$ in norm. This also covers cylinders when **both** dimensions diverge. The [fixed-width results](WIDTHS.md) are separate.

## 1. A common supporting chemical potential

Write $F_R(n)$ for the minimum energy per site in mixed states on an open rectangle $R$ with **mean** density $n\in[0,2]$. The Hamiltonian commutes with both particle counts. Dephasing in both preserves the constraints and energy. Thus $F_R$ is a continuous convex polygonal function, the lower convex hull of the finite set of count-sector minima.

If $R'$ is tiled by translates of $R$, deleting intertile bonds changes energy per site by at most $C(L_1^{-1}+L_2^{-1})$ for $R$ of sides $L_1,L_2$. This counts both diagonal directions. The decoupled minimum per site equals $F_R(n)$. Restrict to each tile and use convexity for one inequality, and take a product of count-diagonal tile optimizers for the other. The even tile states admit a product in the fermionic algebra, or one can order the modes tile by tile. Comparing any two shapes through a common multiple proves **uniform** convergence to a finite continuous convex function $e(n)$. Reinserting periodic seams has the same vanishing cost.

At exact counts the lower bound follows by relaxing to the mean. For the reverse bound fix a square tile of side divisible by four. Write its optimizer at $\rho$ as a finite mixture of sharp two-count eigenstates. Average with their spin interchanges so the mean per spin is $7/16$. Tile the large rectangle up to leftover strips. For $J$ complete tiles and mixture weights $\lambda_i$, use $\lfloor J\lambda_i\rfloor$ copies of each species. At compatible balanced sizes the missing count for each spin equals the discarded fractional counts plus $7/16$ of the area of the strips. It is an integer between zero and the number of unfilled sites, so both deficits can be filled by an occupation vector. At sizes compatible only with the total count, use the analogous total deficit with capacity two per site. At most a fixed number of complete tiles are unfilled at fixed tile size. Their area and that of the strips are negligible in the large rectangle limit. The product has zero hopping expectation across tiles. First take that limit and then let the tile side diverge. Both exact minima converge per site to $e(\rho)$.

Choose **any** $\mu\in\partial e(\rho)$, which exists and is finite at this interior density. This is independent of the free multiplier $m_0$ in [the four-field inequality](NAMBU.md). For $G_\mu=H-\mu N$, uniform convergence gives
$$
 \frac{\min\operatorname{spec}G_\mu}{V}
 \longrightarrow\min_{0\le n\le2}\big(e(n)-\mu n\big)
 =e(\rho)-\mu\rho .
$$
The minimum on the left is over the whole Fock space. On a canonical sequence as in the theorem the energy deviation has norm $o(V)$ on the state after subtracting its mean. Indeed the variance is bounded by the sector spectral width $O(V)$ times the mean excess. For the periodic comparison use the periodic sector minimum. A mixed fixed-count state can be purified in the same physical count sector, tensoring all operators with the ancillary identity. This leaves the relevant expectations, commutator norms and spectral minima unchanged. Use the fixed-height charge superposition and spin average of [NAMBU, Section 1](NAMBU.md#1-from-a-second-moment-to-a-one-point-function) on a subsequence realizing the amplitude, assumed positive. At each fixed height the new state still has limiting energy density $e(\rho)$ and limiting mean density $\rho$. In particular
$$
 \delta_V=\langle G_\mu\rangle-\min\operatorname{spec}G_\mu=o(V).
 \tag{1}
$$
This step permits variations that change particle number. No finite-volume grand-canonical eigenvector assumption is made.

## 2. What can be imposed at each momentum

Let $q$ be an allowed pair momentum, possibly volume dependent. Put
$$
 Z_k=c_{k\uparrow}c_{q-k,\downarrow},\qquad
 X=\sum_k \alpha_k Z_k,\qquad Y=X+X^\dagger,\qquad |\alpha_k|\le1 .
$$
The pairs of single-particle modes are disjoint as $k$ ranges over all momenta, including at $2k=q$ because the spins then differ. For a pair $a,b$ the commutators of $\alpha ab+\bar\alpha b^\dagger a^\dagger$ with $a,b$ are $\bar\alpha b^\dagger,-\bar\alpha a^\dagger$, respectively. The second commutators are $|\alpha|^2 a,|\alpha|^2 b$. Hence on a local creator or annihilator both the first and the second commutator have norm at most one, by Fourier unitarity and the CAR. Applying the product rule twice to a length-$l$ monomial gives a bound $l^2$. The Hamiltonian and the number term are sums of $O(V)$ such monomials of length at most four with bounded coefficients. Consequently
$$
 \|[Y,[Y,G_\mu]]\|\le C_\mu V
$$
uniformly in $q$ and in all the phases and magnitudes of the coefficients.

The expectations of $e^{\pm itY}G_\mu e^{\mp itY}$ are bounded below by the same full minimum. Taylor's formula with integral remainder and (1) give, for $t>0$,
$$
 \frac{|\langle[Y,G_\mu]\rangle|}{V}
 \le \frac{\delta_V}{Vt}+\frac{C_\mu t}{2}.
$$
Choose the phases so $\alpha_k\langle[G_\mu,Z_k]\rangle=i|\langle[G_\mu,Z_k]\rangle|$. The commutator with the adjoint contributes the same imaginary part, so $|\langle[Y,G_\mu]\rangle|=2\sum_k|\langle[G_\mu,Z_k]\rangle|$. Taking the volume limit first and then $t\downarrow0$ proves
$$
 \boxed{\frac1V\sum_k |\langle[G_\mu,Z_k]\rangle|\longrightarrow0.} \tag{2}
$$
This allows every bounded momentum multiplier. Individual discrete momenta need not be stationary at finite size.

In the [four-field convention](NAMBU.md#2-the-exact-anticommutators), $M_{a,2+b}=\langle u_{q-k,\downarrow,b}u_{k\uparrow,a}\rangle$. Put $z_k=\epsilon_k+\epsilon_{q-k}$. From $[G_\mu,c_{k\sigma}]=-(\epsilon_k-\mu)c_{k\sigma}-8u_{k\sigma,1}$ one obtains exactly
$$
 \langle[G_\mu,Z_k]\rangle
 =\sum_{a,b=0}^1 (z_k-2\mu+8(a+b)) M_{a,2+b}(k).
 \tag{3}
$$
Reversing the order of the two projected annihilators changes the sign. The summed anticommutator vanishes because the coefficient is symmetric in $a,b$ and the anomalous block $dT$ is antisymmetric. At $(0,\pi)$ the sum $z_k=-4\cos k_1$ gives the check
$(8-2\mu)d=4\sqrt2\langle B_q\rangle+o(1)$ after averaging. Dropping $d$ would lose a possible axial order parameter.

A consequence independent of the numerical bounds is that if there are two distinct supporting slopes at $\rho$, the amplitudes vanish. Apply (2) at both slopes to the **same** fixed-height state and subtract, using $[N,Z_k]=-2Z_k$. The mean of $|\langle Z_k\rangle|$ tends to zero. The form factors are bounded, so the charge-superposition argument forces zero pair amplitude. We do not assume or establish a corner of $e$.

## 3. Three trial energies for the same Hamiltonian

The supporting line gives $e(\rho)\le e(n)+\mu(\rho-n)$ for each trial density $n$. We use
$$
 E(\mu)=\min\{-0.798620+\mu/8,\ -0.662600,\ -0.465875-\mu/8\}.
 \tag{4}
$$
These are upper bounds derived from states at $3/4,7/8,1$, respectively. The two open-strip estimates are proved in [STRIP](STRIP.md), including the new $16\times4$ contraction with diagonal hopping. Each strip has definite particle counts, hence zero expected hopping between product copies. The periodic-width-four estimate is excluded here.

For half filling adapt the [H3 Slater argument](../H3/submission/wang/TRIAL.md) as follows. On large even periodic squares write $K_1$ for the nearest-neighbor adjacency, $K_2$ for diagonal adjacency and $S_0$ for the checkerboard sign. Fill the negative spectra of $-K_1\pm M_0 S_0$ for the two spins with $M_0=357/100$. Since $K_1S_0=-S_0K_1$, write $W=(K_1^2+M_0^2)^{1/2}$. The projectors are
$$
 P_\pm=\tfrac12(I+K_1W^{-1}\mp M_0 S_0W^{-1}).
$$
Each has trace $V/2$ by sublattice parity and translation invariance of $W^{-1}$. As $K_2$ connects the same sublattice and has zero diagonal,
$\operatorname{Tr} K_2(P_++P_-)=0$ **even with the H15 diagonal hopping**. Let $r=M_0\operatorname{Tr}(W^{-1})/V$. The product determinant has local densities $(1\mp r S_{0,xx})/2$, giving interaction energy $2-2r^2$ per site. Its total energy density is
$$
 -\operatorname{Tr}(W)/V+M_0r+2-2r^2
 \le 2+M_0^2/8-\operatorname{Tr}(W)/V .
$$

In the limit let $h=2(\cos k_1+\cos k_2)$, $u_0=1-M_0^2/36$ and $u=u_0-h^2/36$. Then $0\le u\le u_0<1$. The normalized integral of $h^{2j}$ is $\binom{2j}{j}^2$ by counting closed walks (choose $2l$ horizontal steps and sum $\binom{2j}{2l}\binom{2l}{l}\binom{2j-2l}{j-l}$). In $\sqrt{1-u}=1-\sum_{j\ge1} b_j u^j$, $b_1=1/2$ and $b_{j+1}=b_j(2j-1)/(2j+2)$. Integrate through $j=36$ by the binomial formula and subtract at most $b_{37}u_0^{37}/(1-u_0)$ more. Multiplying by six lower bounds the limiting normalized trace of $W$. The rational test gives energy below $-0.465875$.

## 4. Stationarity in the two positive cones

Use the matrix $K$ in [NAMBU, Section 3](NAMBU.md#3-a-dual-inequality). In each off-diagonal block add
$$
 p(k)\bigg[(z_k-2\mu)J+8\begin{pmatrix}0&1\\1&2\end{pmatrix}\bigg]
 \tag{5}
$$
with $J$ the all-ones matrix and $p$ any real trigonometric polynomial. Denote the result by $K_\mu$. Its extra contribution to the averaged trace against $M$ is $2\,\mathrm{Re}\,\mathrm{av}_k\,p(k)\langle[G_\mu,Z_k]\rangle=o(1)$ by (2) and (3). For $q_L\to q$ use the actual $q_L$ in the operators. Replacing its dispersion and form factor by the limiting ones in the matrix costs $o(1)$ uniformly since $p$ is bounded, the change is $O(|q_L-q|)$ and $\operatorname{Tr} M\le2$.

For any continuous periodic real symmetric field $Y_\mu\succeq0$ with $Y_\mu+K_\mu\succeq0$, both orders of the covariance give $\operatorname{Tr}(K_\mu M)\ge-\operatorname{Tr}(Y_\mu S)$. Here $S$ denotes the anticommutator matrix in NAMBU. Apply this first at fixed charge height, take the volume limit in the Riemann sums and then send the height to infinity. Writing bars for normalized integrals gives
$$
 A_q\le\frac{E(\mu)+C(Y_\mu)}{\sqrt2\,s},
 \qquad C(Y)=
 \frac{9(\bar Y_{00}+\bar Y_{22})+7(\bar Y_{11}+\bar Y_{33})}{16}
 +|c-\bar Y_{03}+\bar Y_{12}|-\frac74+\frac{m_0}8 .
 \tag{6}
$$
The unknown onsite expectation $d$ is bounded only after summing its coefficient over the entire zone. The parameter used to generate a trial $Y$ has no status as the actual $d$.

For $\mu\le-1.5$ or $\mu\ge3.7$ equation (4) gives $E(\mu)\le-0.9275$. Use $p=0$ and recompute the two ordinary [NAMBU certificates](verify_nambu.py) with zero-based row indices 2 and 5 at this energy. For the remainder (4) changes slope at exactly $1.08816$ and $1.5738$. On every subinterval of the certificate fix **all** the multipliers, including $p$, at the same values at both ends. Then $K_\mu$ and the chosen energy cap are affine in $\mu$. Interpolate the two endpoint witnesses linearly. Both cones are preserved and the absolute value in (6) is convex. The larger of the two endpoint bounds holds throughout. The endpoint tests are algebraic. We invoke stationarity only at a true supporting slope, which need not be an endpoint. The checker verifies the interval cover and rejects a segment straddling a change of slope. Adjacent segments can have different multipliers and must each pass both endpoint tests.

## 5. Exact interpolation of the momentum polynomial

The [checker](verify_station.py) stores integers in millionths, first $s,m_0,b,a,c,g$ in the notation of NAMBU, then a numerical seed and the coefficients of $p$. Write $C_{ij}=\cos(ik_1)\cos(jk_2)$. For the uniform row use $C_{ij}-C_{ji}$ for $i>j\ge0$, $i+j\le5$, ordered first by $i$ then by $j$. For the axial rows use $C_{ij}$ with $j=0,2,4$ then $i=0,\ldots,5-j$, **including the constant**. Products use the cosine addition formula in both coordinates. Every frequency of (5) has coordinate degree at most $D=6$.

Take $n=128$, $m=n-D=122$, $\theta_j=\pi j/n$, $0\le j<2n$. For integer $l$ set $a_l=(m-|l|)_+$ and $b_l=\sum_t a_t a_{t-l}$. The weights
$$
 w_j(x)=\frac{1}{2n b_0}\left(\sum_l a_l e^{il(x-\theta_j)}\right)^2
$$
are nonnegative because the inner sum is $|\sum_{t=0}^{m-1} e^{it(x-\theta_j)}|^2$. Their sum is one and each has normalized integral $1/(2n)$. Expanding the square and using discrete orthogonality gives
$$
 \sum_j w_j(x)\cos(l\theta_j)=\frac{b_l}{b_0}\cos(lx)
 \quad(0\le l\le D).
$$
Indeed the square has degree $2m-2$ and $2m-2+D<2n$, so no other frequency aliases. All required $b_l$ are positive.

Multiply each $C_{ij}$ coefficient of $K_\mu$ by $b_0^2/(b_i b_j)$ to form $K^\sharp$. Tensor products of the weights interpolate the exact $K_\mu$ from samples of $K^\sharp$. At these samples certify $Y_j\succeq0$ and $Y_j+K^\sharp_j\succeq0$, now using a two-coordinate index. Interpolating $Y_j$ with identical weights gives a continuous periodic witness, and its integral is exactly the arithmetic mean. Evenness in each coordinate permits folding to $129^2$ nodes with multiplicities $1,2,\ldots,2,1$ per axis. This is a proof for the entire zone, independent of finite momentum mesh alignment.

## 6. Integer enclosures and replay

The four scalar polynomials sampled are $\epsilon_k,\epsilon_{q-k}$ and
$$
 v=s\sqrt2 f(k)+p(k)(z_k-2\mu),\qquad w=8p(k)
$$
where $\sqrt2 f=x-y$ or $x$ with $x=\cos k_1,y=\cos k_2$. The anomalous entries, before adding the constant matrix $R$, are $v,v+w,v+w,v+2w$.

* Undo the polygon expansion of [the old grid routine](verify_nambu.py) exactly. For any harmonic use the same folded cosine table with the multiplied index modulo $2n$. The outward half-angle intervals give cosine errors at most $100/S_0'$ with $S_0'=10^{12}$ and both arguments of a product bounded by one in modulus.
* The sum of absolute rescaled coefficients per polynomial is checked to be at most 200. At most 81 coefficients are each rounded down on scale $B=10^{12}$. After integer evaluation the scalar is floored on scale $U_0=10^8$. Hence the scalar error is at most $\epsilon=40000/S_0'+81/B+1/U_0$. The constant matrices have exact integer units. The largest entry error is $3\epsilon$, hence the operator error is bounded by $12\epsilon<64/U_0$.
* Write $k$ for the integer approximation to $U_0 K^\sharp$ and $y$ for a candidate integer symmetric matrix. Check $y+64I\succ0$ and $y+k\succ0$ with integer Sylvester tests. The actual witness is $(y+64I)/U_0$. The trace sum in the checker includes both diagonal shifts per pair of indices. It computes the absolute cross term **once** after weighted summation. For the two tails the ordinary polygon checker retains its own eight-unit safety margin.
* With $r=(E+C)/s$ rational, test $r>0$ and $r^2<2A_{\rm cap}^2$. The printed strict upper endpoint in millionths is $1+\lfloor\sqrt{\lfloor10^{12}r^2/2\rfloor}\rfloor$. The recorded maxima are 378197 at $\mu=1.5738$ for the uniform mode and 161724 at $\mu=0.75$ for the axial mode. The slightly looser thresholds in the theorem allow for variation in numerical proposals.

There are four distinct uniform endpoint tests and 34 axial tests over 18 axial intervals, counting shared endpoints with different multipliers independently. In total there are $38\cdot129^2+2\cdot257^2=764456$ pairs of cone checks. Run in this directory with Python 3.10 or later.

~~~text
python -IBO verify_station.py
python -IBO verify_station.py --save witness.bin.gz
python -IBSO verify_station.py --replay witness.bin.gz
~~~

The first command regenerates and verifies all candidates. The next two are an optional write and independent integer replay. The gzip payload concatenates the ten row-major upper-triangle entries of each candidate $y$ as little-endian signed 64-bit integers in verifier traversal order. Replay imports no NumPy, recomputes all node matrices, and checks the entire file. No stored eigenvalue, positivity claim or numerical optimizer output is trusted. [Stationarity output](station_output.txt) records the inequalities. These commands use the two strip energy bounds as inputs. The [complete runner](check_all.py) also checks the strips. The analytic limit and interpolation arguments require review separately.
