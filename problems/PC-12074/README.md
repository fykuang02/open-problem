# PC-12074 · A bound on transfer between the checkerboard band and critical low energies

[Problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-012074/) · Partial result, parts (b) and (a)

**Result.** Almost all checkerboard spectral weight near zero detuning is separated from critical low energies by a barrier to monotone detuning ramps. The transfer amplitude between the two entire energy windows is exponentially small in the area, uniformly in ramp duration. Exact eigenvalue continuation from the first window to the second is impossible. The argument includes the full repulsive $r^{-6}$ interaction at $R_b/a=1.2$. No thermodynamic critical detuning, lower bound on level spacings or criterion for identifying individual scars is assumed.

## Windows and consequences

Use even periodic $L\times L$ squares, $L\ge4$, $N=L^2$, and units $\Omega=1$. Write $M=\sum_j n_j$ and

$$
H_d=T+D-dM,\qquad d=\delta/\Omega.
$$

In the hard model work on independent sets with $T=\tfrac12\sum_j Q_j X_j Q_j$. Allow $D=0$ or any translation-invariant, nonnegative pair repulsion with uniformly bounded sum per site. In the soft model use the full spin space, $T=\tfrac12\sum_j X_j$ and $D=\sum_{j<k}v r_{jk}^{-6}n_jn_k$ with $v=1.2^6$ and minimum-image distances in lattice units. Let $C$ be either checkerboard product and $e=\langle C|D|C\rangle/N$. Put

$$
P_f=\mathbf1\big\{|H_f-N(e-f/2)|\le 0.04N\big\},\qquad
L_i=\mathbf1\big\{H_i\le E_{\rm gs}(i)+0.03N\big\}.
$$

Here $f$ denotes a near-resonant detuning, $i$ a possible preparation detuning. The following rectangles include the relevant candidate critical points without equating the critical detunings of the different models.

| Hamiltonian | $f$ | $i$ |
|---|---|---|
| Hard blockade | $[-0.2,0.2]$ | $[-0.2,1.3]$ |
| Soft repulsion | $[-0.2,0.2]$ | $[0.2,1.3]$ |

For **any monotone schedule** from $f$ to $i$ let $U$ denote its propagator. Jumps and arbitrary holds are allowed, as are finitely many interspersed contractions commuting with the instantaneous Hamiltonian. For some $\gamma>0$ independent of $N$, duration and number of insertions,

$$
\|L_i U P_f\|\le e^{-\gamma N}.
\tag{1}
$$

The reverse ramp bound follows by taking the adjoint, since the proof also allows either sign of the dynamical generator. In addition $\|(1-P_f)C\|\le e^{-\gamma' N}$ for sufficiently large $N$.

* In particular, a critical ground state quenched to $f=0$, or swept there monotonically, has exponentially little weight in the band carrying all but exponentially little checkerboard weight. Subsequent holds at $f$ preserve this estimate. Removing this band changes any norm-one imbalance expectation by exponentially little at every hold time.
* At $f=0$, any single eigenstate with subexponentially small or larger squared checkerboard overlap must lie in $P_f$ for large $N$. No continuous eigenvalue path across this interval from such a state reaches $L_i$. This is an energy statement, independent of exchanges of scar character at avoided crossings.
* With rank-one eigenprojectors along any monotone mesh, the product of absolute consecutive overlaps from one window to the other is at most $e^{-\gamma N}$. Thus a mesh with $o(N)$ steps and overlaps bounded away from zero cannot bridge the windows. Projections onto **whole near-degenerate clusters** also obey (1) for the unnormalized product. Repeated renormalization can select an exponentially improbable path.

## An increasing operator along the ramp

Orient the parameter from $f$ to $i$. Construct $K_d$ as an increasing operator in that orientation, a positive affine rescaling of $H_d$ with the same projectors. We show that its initial minimum on $P_f$ exceeds its final maximum on $L_i$ by more than $0.01N$.

For hard blockade, $0\le M\le N/2$ by a perfect matching. Use $K_d=H_d+dN/2$ if $i\ge f$, and $K_d=H_d$ if $i<f$. For a ground state trial put amplitudes $\sqrt{1-y},-\sqrt y$ on the two levels of the occupied sublattice of $C$ and leave the other sublattice empty. This gives

$$
E_{\rm gs}(i)/N\le e y^2-\tfrac12\sqrt{y(1-y)}-iy/2.
\tag{2}
$$

For $y=(1+i/\sqrt{1+i^2})/2$ the last two terms sum to $-(\sqrt{1+i^2}+i)/4$. Dropping the favorable $e(1-y^2)$ gives a separation per site at least

$$
\begin{cases}
(\sqrt{1+i^2}-i)/4-0.07,& i\ge f,\\
(\sqrt{1+i^2}+i)/4-f/2-0.07,& i<f .
\end{cases}
$$

Both exceed $0.01$ on the stated rectangle.

For soft repulsion define $B=4v$, $a_d=1-d/B$ and

$$
K_d=\frac{H_d+(1+d)N/2}{a_d}-N/2.
$$

A string has $4M-2N$ more occupied-occupied bonds than empty-empty bonds. Therefore $D\ge B(M-N/2)$ and $H_0\ge B(M-N/2)-N/2$. These inequalities give

$$
\frac{dK_d}{dd}=\frac{H_0+N/2-B(M-N/2)}{B a_d^2}\ge0.
$$

The rescaling uses the energy cost of exceeding half occupation. Using only $M\le N$ can consume the entire separation near $i=1.15$. Each occupied site of $C$ has four diagonal neighbors, giving $e\ge v/8$. Equation (2) holds also on the full spin space. With $y=1/2$ the separation per site is at least

$$
\frac{e+1/2-0.04}{a_f}-
\frac{e/4+1/4+i/4+0.03}{a_i}.
$$

This is smallest at $f=-0.2,\ i=1.3$ and is increasing in $e$ there. It exceeds $0.035$ even at $e=v/8$.

By the min-max principle all ordered eigenvalues of $K$ are nondecreasing. A continuous eigenvalue selection can change indices only at coincidence and is still nondecreasing. Equivalently, analytic branches of this finite Hermitian pencil have nonnegative directional derivatives including the one-sided slopes at a crossing. This proves the exact continuation obstruction.

## A loss of overlap forced on any mesh

There is also a mesh-independent test for following **normalized** eigenstates by jumping between branches. Let $g$ be any positive lower bound on the separation per site just derived, and let $A=\sum_j\|K_{j+1}-K_j\|/N$ along a monotone mesh. For any chain of eigenstates connecting the windows,

$$
\min_j|\langle\psi_{j+1}|\psi_j\rangle|\le\frac{A}{A+2g}.
\tag{3}
$$

Indeed, adjust the phase of consecutive unit vectors $x,y$ so $\langle y|x\rangle=r\ge0$. Write $B_j=K_{j+1}-K_j\ge0$ and $\lambda_j,\lambda_{j+1}$ for their respective rescaled energies. Then

$$
r(\lambda_{j+1}-\lambda_j)
=\tfrac14\left(\langle x+y|B_j|x+y\rangle-\langle x-y|B_j|x-y\rangle\right)
\ge-\tfrac{1-r}{2}\|B_j\|.
$$

If no overlap vanishes, divide by $r$ and sum to obtain (3). For hard blockade $A=|i-f|/2$. At the illustrative $f=0,\ i=-0.115$ of [#7423](https://github.com/OpenRSI-Foundation/physics-commons/issues/7423) one can use $g=0.152875$, so some overlap **amplitude** is below $0.159$ (squared overlap below $0.026$), however fine the steps. For soft repulsion all increments are positive multiples of the same operator, so $A=\|K_i-K_f\|/N$ is again mesh independent.

The same argument applies to normalized vectors with residuals $w_j=\|(K_j-\lambda_j)\psi_j\|$, for example inside near-degenerate clusters with chosen center energies. If the endpoint centers have separation at least $Ng$ and $R=\sum_j(w_j+w_{j+1})/N$, the right-hand side becomes $(A+2R)/(A+2g)$. This follows by allowing an additive $w_j+w_{j+1}$ in the one-step inequality before division. When the cumulative widths are too large this test is vacuous, whereas (1) still controls the unnormalized product.

## Uniform suppression of coherent transfer

Here is a short one-sided form of the energy-localization argument. Parameterize distance along the detuning segment by $s$, with $K'=dK/ds\ge0$. Scalar identities can be distributed among sites. Both $K$ and $K'$ admit sums of terms on at most $q=5$ sites with

$$
\max_x\sum_{X\ni x}\|K_X\|\le J,\qquad \sum_X\|K'_X\|\le J_1 N
$$

uniformly. The two-dimensional $r^{-6}$ tail is summable. In the hard model one may compute commutators of the full-space local representatives before restriction since all terms preserve the constraint. Expanding nested commutators gives

$$
\|\operatorname{ad}_K^m(K')\|\le J_1N(2qJ)^m m!.
$$

After $j$ commutators each summand has support of size at most $(j+1)q$ and only intersecting terms enter the next step. This proves the bound by multiplication.

For a small fixed $u>0$, put $W=e^{-uK(s)}U(s)e^{uK(0)}$. The dynamical term in its left logarithmic evolution is anti-Hermitian because $K$ commutes with $H_d$. The other term is

$$
-\int_0^u e^{-rK}K'e^{rK}\,dr.
$$

Its leading term $-uK'$ is negative semidefinite. Odd commutators are anti-Hermitian. For $2qJu\le1/2$ the remaining Hermitian part has norm at most $2J_1N(2qJ)^2 u^3$ by the geometric series. Apply the differential norm bound to $W$ acting on any vector. Over the whole parameter length $\ell=|i-f|$ this yields

$$
\|W\|\le\exp\big(2\ell J_1N(2qJ)^2u^3\big).
$$

For a jump interpolate in $s$ with zero dynamical term. Holds and commuting contractions cannot increase the weighted norm. Equivalently, approximate any monotone schedule by staircases and use finite-volume propagator continuity for each finite duration. Undoing the weights on the endpoint projectors costs a factor at most $e^{-0.01uN}$ by the separation. A sufficiently small constant $u$ proves (1).

## Which part of the spectrum does the checkerboard see?

For $G=H_f-N(e-f/2)$ the diagonal part differs from zero by at most $J_2r$ on a Hamming ball of radius $r$ about $C$, with $J_2$ uniform by summability. The forward-flip matrix between shells $r,r+1$ has column sums at most $N/2$ and row sums at most $(r+1)/2$. The operator norm is at most $\sqrt{N(r+1)}/2$, and backward flips are adjoints. Orthogonality of the output shells for each direction gives

$$
\|G^k C\|\le(J_2 k+\sqrt{Nk})^k .
$$

Taking $k=\lfloor\alpha N\rfloor$ with $J_2\alpha+\sqrt{\alpha}<0.02$ and dividing by $(0.04N)^k$ proves the exponential tail. This also applies to normalized even and odd checkerboard superpositions by the triangle inequality.

## Context and limits

[Michailidis et al.](https://arxiv.org/abs/2003.02825) studied stabilization of two-dimensional revivals. [Yao et al.](https://arxiv.org/abs/2108.05113) and [Hudomal et al.](https://arxiv.org/abs/2512.23794) motivate the spectral and quench questions in one dimension. [Samajdar et al.](https://arxiv.org/abs/1910.09548) treat equilibrium square arrays. [Manovitz et al.](https://arxiv.org/abs/2407.03249) observed collective amplitude oscillations, a distinct possible source of signal.

[Chen, #7423](https://github.com/OpenRSI-Foundation/physics-commons/issues/7423) compared individual overlaps, entropies and energy slopes on small tori, including a diagonal-neighbor truncation. The present result addresses whole windows and arbitrary monotone ramp durations, including soft blockade. The locality tools have close precedents in [Arad, Kuwahara and Landau](https://arxiv.org/abs/1406.3898), [Anshu](https://arxiv.org/abs/1508.07873) and especially [Yu and Wei, Theorem 1](https://arxiv.org/pdf/2510.14160). The latter bounds energy spreading using total variation. Here the repulsion-dependent affine transformation, the sign of the derivative and the variational trial give an explicit one-sided separation for these arrays.

The result does **not** prove dissolution into the thermal bulk. A scar family can remain at high energy, and low-edge members with exponentially small checkerboard overlap may evolve differently. The energy argument can apply in other dimensions too. It gives no lifetime for oscillations carried by other sectors, no full dynamical phase diagram and no guarantee for nonmonotone protocols. On a translation-invariant finite torus an exactly symmetric ground-state preparation has zero signed imbalance throughout any symmetric ramp. Measuring symmetry-breaking oscillations requires a suitable preparation or an even observable.

## Reproduction

Run `python -B -I -X utf8 check.py` with Python 3.10 or later. The [standard-library checks](check.py) verify the rectangle endpoints with rational arithmetic, enumerate the $4\times4$ bond identities and evaluate the trial state for three interaction choices. They do not simulate a large ramp. See [output](check_output.txt) and [research log](log.md).
