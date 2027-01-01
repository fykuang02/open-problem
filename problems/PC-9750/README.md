# PC-9750 · An acoustic lower bound and finite-time cutoff for the two-copy cage susceptibility

**Partial result.** For the $r^{-4d}$ glass, even a single stable harmonic basin forces a growing *unnormalized* clone susceptibility in dimensions three and four, once enough long waves have equilibrated. I derive this directly from the inverse-power Hessian and a bound on the energy per particle. Neither a crystal lattice nor a Debye density of states is assumed. A smooth nonlinear basin admits a related lower bound under an explicit condition on its selection cost. These results do not decide which preparations undergo a Gardner transition.

[Scalliet, Berthier and Zamponi](https://arxiv.org/pdf/1706.04112#page=3) discuss clone distances in soft glasses and the local rearrangements in their temperature scan. [Toninelli et al.](https://ludovicberthier.github.io/divers/PhysRevE.71.041505.pdf#page=5) analyze elastic contributions to dynamical four-point observables. [Charbonneau et al.](https://arxiv.org/pdf/1808.02767) investigate possible critical flows. The question addressed here is how much size growth in a clone measurement can arise without any basin splitting.

## Which susceptibility?

Work conditionally on the prepared reference and take independent identical clones. Use unwrapped displacements with the common translation mode removed. For a fixed selected set of $m$ particles let $X,Y$ be their displacement vectors after subtracting the common conditional mean, and $C$ the covariance of $X$. Write
$$
 \Delta=m^{-1}\|X-Y\|^2,\quad
 \chi=m\operatorname{Var}\Delta
 =\frac{2}{m}\operatorname{Var}\|X\|^2+\frac{4}{m}\operatorname{tr}C^2 .
$$
The mixed terms with $X\cdot Y$ vanish by centering and independence. In fact the second contribution is the integrated squared cross-covariance of individual displacement components. It is measured by
$$
 \frac1m E\big[((X_1-X_2)\cdot(X_3-X_4))^2\big]=\frac4m\operatorname{tr}C^2
$$
using four independent clones, with no need to estimate the mean. For Gaussians $\chi=8\operatorname{tr}C^2/m$.

I take $m\ge c_0 N$ for $N$ particles, including the option to select a fixed fraction by size. The variance here is at one observation time. Averaging over references adds a nonnegative between-reference variance if one pools observations. A normalization by the mean local variance $m^{-1}\sum_i\operatorname{Var}|X_i-Y_i|^2$ preserves the lower-bound scaling if this positive denominator stays bounded above. An upper bound after normalization also requires a lower bound on it. I make no equivalence claim for time averages over very long trajectories.

## Harmonic theorem

Fix $d\ge3$ and $N\asymp L^d$ in a periodic cube of side $L$. For reference positions $R_i$ take pair energy $V$ given by the sum of $\varepsilon(\sigma_{ij}/r)^{4d}$, over unordered pairs and periodic images, with $\varepsilon>0$ and $\sigma_{ij}$ bounded above and away from zero. The same argument works with unique nearest images at the reference in the harmonic problem. Suppose $V(R)\le E_0N$ and the Hessian $H$ is positive definite on the zero-center-of-mass subspace. Let $P$ project onto that subspace.

Sample two independent overdamped harmonic clones from zero displacement with drift $-H u$ and noise $\sqrt{2T}P\,dB$ at fixed positive $T$ and unit mobility. Put $\xi=\min(L,\sqrt t)$, including equilibrium by taking $t=\infty$. For all sufficiently large $\xi$,
$$
 \chi\ \ge\ c T^2 F_d(\xi),\qquad
 F_3(x)=x,\quad F_4(x)=\log x,\quad F_d(x)=1\quad(d\ge5). \tag{1}
$$
Constants may depend on dimension, density bounds, the selected fraction and potential bounds. In particular the result concerns each fixed dimension. It supplies no uniform large-$d$ estimate.

### 1. Cheap long-wave displacements

There is a subset $S$ of $M\ge cN$ of the selected labels with mutual periodic distances at least a fixed $r_0>0$. Indeed edges between selected reference sites within $r_0$ cost at least a positive constant each and hence number $O(N)$. Remove vertices of degree larger than twice the average and take a greedy independent set in the remainder.

For $k=2\pi n/L$ define complex vectors in particle-coordinate space, using a fixed unit vector $e$,
$$
 a_i(k)=e\,e^{ik\cdot R_i},\qquad u_i(k)=1_{i\in S}\,a_i(k)/\sqrt M.
$$
With $p=4d$, the top eigenvalue of a single radial pair Hessian in its difference coordinate is $p(p+1)v(r)/r^2$ by two derivatives. The phase difference is bounded by $|k|r$ for every periodic image, and centering has no effect on differences. Therefore
$$
 \langle Pa,H Pa\rangle\le p(p+1) E_0 N |k|^2.
$$

The selected plane waves are a bounded frame in the following one-sided sense. There are constants $k_0,C$ independent of size such that
$$
 \sum_{|k|\le k_0}|\langle u(k),v\rangle|^2\le C\|v\|^2 \tag{2}
$$
for every $v$. To see this put a bump of integral one supported on a ball of radius $r_0/3$ at each selected site in $S$, with coefficient $e\cdot v_i$. The translates are disjoint. Parseval on the torus gives the bound since the Fourier transform of the bump has modulus at least $1/2$ on a sufficiently small band and $L^d/M$ stays bounded. Applying (2) to the constant unit vector with components $e/\sqrt N$ shows that only a bounded number of frequencies have $|\sum_{i\in S}e^{ik\cdot R_i}|>M/4$. For the others
$$
 |\langle u(k),Pa(k)\rangle|\ge 3\sqrt M/4 . \tag{3}
$$

### 2. Inverting the covariance

The full harmonic covariance on the centered subspace is
$$
 K_t=T H^{-1}(I-e^{-2tH}) .
$$
Its compression to the selected labels is $C$. By $1/(1-e^{-x})\le1+1/x$ for $x>0$, $K_t^{-1}\le T^{-1}(H+I/(2t))$ there. Applying Cauchy–Schwarz with this inverse to (3), and extending $u$ by zero where appropriate, gives
$$
 \langle u(k),C u(k)\rangle\ge c T/(|k|^2+1/t) .
$$
Summing squares and using (2) on an eigenbasis of $C$ gives
$$
 C_1\operatorname{tr} C^2\ge\sum_{|k|\le k_0}\langle u(k),C u(k)\rangle^2
 \ge c T^2 \sum_{\rm good} (|k|^2+1/t)^{-2}.
$$
Indeed each squared expectation is bounded by the expectation of $C^2$ since $u$ has unit norm. Dyadic frequency annuli from $K/\xi$ up to $k_0$, with $K$ a sufficiently large constant, contain at least $c(Lr)^d$ good frequencies at radius $r$ by elementary lattice counting after deleting the bounded exceptional set. The contribution per particle per annulus is at least $cT^2 r^{d-4}$. Summation proves (1).

## When the bound is sharp and how to filter it

Suppose additionally $H\ge h Q$ on the centered subspace for fixed $h>0$, where $Q=B^\mathsf{T}B$ is a connected unit-weight graph Laplacian acting on each displacement component and $B$ takes its edge differences. Assume the graph has $O(N)$ edges and sorted positive Laplacian eigenvalues obey $\lambda_j(Q)\ge c (j/N)^{2/d}$. A periodic cubic grid meets this counting hypothesis by its sine dispersion. It is an **extra** mechanical hypothesis for a disordered sample. Then
$$
 \chi\le \frac{8}{m}\operatorname{tr} K_t^2
 \le \frac{C T^2}{N}\sum_{j=1}^{d(N-1)}
 \min\{t^2,(N/j)^{4/d}\}\le C' T^2 F_d(\xi).
$$
The first step uses compression. The next uses eigenvalue ordering, and the last follows by splitting the sum at $N t^{-d/2}$ when that is at least one.

For the full set of labels measure also $\Delta_B=N^{-1}\|B(X-Y)\|^2$. The covariance satisfies $B K_t B^\mathsf T\le (T/h) I$ by inversion on the centered subspace and the projection identity for $B Q^+ B^\mathsf T$ with $Q^+$ the pseudoinverse. Consequently
$$
 N\operatorname{Var}\Delta_B=\frac8N\operatorname{tr}(B K_t B^\mathsf T)^2
 \le 8d(T/h)^2 .
$$
Here the bound uses rank at most $d(N-1)$. The filtered statistic should use a fixed neighbor graph of the preparation. Under these assumptions a size scan in three dimensions gives order $\min(L,\sqrt t)$ at fixed temperature for the ordinary statistic while its edge counterpart stays bounded. In four dimensions the corresponding growth is logarithmic. In dimensions above four both are bounded. An unbounded edge response would falsify this uniform harmonic comparison. This test need not detect every collective mode.

## Smooth anharmonic selection of a basin

Here is a conditional extension of the lower estimate. Keep the same reference, use the smooth periodic image sum, and let the displacement $u$ in the centered linear subspace have density proportional to
$$
 \exp[-\Psi(u)],\qquad \Psi(u)=V(R+u)/T+J(u).
$$
$J$ is a smooth basin selection cost. Assume finite fourth moments, valid integrations by parts below (in particular no uncancelled boundary flux), $E V(R+u)\le C N$ and $E\|u\|^2\le C N$. For $a_i(k,u)=e\,e^{ik\cdot(R_i+u_i)}$ suppose
$$
 E\langle Pa(k,u),J''(u) Pa(k,u)\rangle
 \le C N(|k|^2+\zeta^2)
$$
in the small band. This assumption keeps track of possible pinning. For instance a quadratic restraint of curvature $\zeta^2$ satisfies this last inequality, but the uniform cage bound as pinning decreases is a separate assumption. A sharp basin boundary is not covered.

Let $v=Pa(k,u)$ and $S_v=\operatorname{div}v-\nabla\Psi\cdot v$ on the centered subspace. Integration by parts gives $E S_v=0$, $E[(u-Eu)S_v]=-Ev$ and
$$
 E|S_v|^2
 \le E\|Dv\|_F^2+ E\langle v,\Psi'' v\rangle
 \le C N(|k|^2+\zeta^2).
$$
For the first inequality integrate $-\bar v\cdot\nabla S_v$ once more. The derivative term is the expectation of $\sum_{ij}\partial_i\bar v_j\,\partial_j v_i$, bounded by the squared Frobenius norm. For the second, the unprojected field has squared derivative norm $N|k|^2$, and the pair estimate applies at the **current** positions. Both identities with complex fields follow by taking real and imaginary parts.

By the cage assumption $\|Ev-Pa(k,0)\|\le C\sqrt N |k|$. Reduce the band by a fixed factor so that (3) still holds with $\sqrt M/2$ for $Ev$. Cauchy–Schwarz against $S_v$ yields $\langle u(k),C u(k)\rangle\ge c/(|k|^2+\zeta^2)$, where $u(k)$ is the same fixed reference test vector as earlier and $C$ is now the selected covariance of the nonlinear law. The four-clone term alone gives the lower bound $c F_d(\min(L,1/\zeta))$ for large effective length, interpreting $1/0$ as infinity. Constants here include the dependence on $T$.

## What remains

The examples below use the Gaussian grid as a control. The inverse-power lower bound concerns disordered configurations but assumes positive harmonic stability or the stated equilibrium selection hypotheses. A fixed observation time cannot by this argument establish size divergence, and boundedness under a filter would not prove the absence of a Gardner phase. A comparison along a matched cooling protocol must test equilibration, mechanical comparison and the local normalization separately. No transition temperature, hierarchy of sub-basins or actual crossover dimension for Gardner order is established.

## Research record

[PC-9750](https://openrsi.foundation/openrsi-physics/commons/p/PC-009750/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy checks two- and four-clone identities, 36 disordered inverse-power curvature bounds and Gaussian spring controls in dimensions three through five. The grid is a control, not an actual glass preparation.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
