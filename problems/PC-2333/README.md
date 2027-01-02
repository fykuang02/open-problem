# No globally stable positive-density bulk at zero pressure for a nonzero normal dipole component

Write $x$ along the dipole projection, $s=\sin\theta$, $D=C_{dd}/(4\pi)$, and measure lengths in a fixed microscopic unit. Use the question's strict two-dimensional potential
$$
V(r)=A |r|^{-12}+ D(1-3s^2 x^2/|r|^2)|r|^{-3},\qquad r=(x,y).
$$
At any fixed $n>0$ with $1-s^2>0$, there is an isolated ribbon of **finite** transverse width with lower energy per particle than the bulk ground state at $n$. This rules out an absolute zero-pressure minimum at positive two-dimensional density, even allowing arbitrary inter-stripe correlations. The ribbon may contain several density peaks. The result does not rank one microscopic ridge against a bound bundle.

The model and the predicted striped region are from [Staudinger et al.](https://arxiv.org/pdf/2208.05028). [Qingyun Qian, #9964](https://github.com/OpenRSI-Foundation/physics-commons/issues/9964) already used quantum strip localization, obtaining a test involving the cross-pair energy and valley density, and computed the repulsion between independent lines. The importance of logarithmic surface terms is familiar in dipolar systems, including the orientation dependence in [Knap et al.](https://arxiv.org/pdf/1112.5662). [Sánchez-Baena](https://arxiv.org/pdf/2504.02485) discusses widely separated stripes in a different quasi-2D treatment. Here averaging **wide** cuts and bounding the signed tail as a quadratic form removes the unknown pair data from the energy exclusion.

[Tianyu Chen, #11704](https://github.com/OpenRSI-Foundation/physics-commons/issues/11704) reports large-spacing analysis and finite-size VMC/DMC evidence against zero-pressure binding. Here the exclusion at positive bulk density applies even to tightly spaced or nonperiodic states, independently of those simulations. It compares to arbitrarily wide isolated strips, which is a different benchmark from fixing just one stripe period.

## Quantitative comparison

Take fixed-aspect periodic rectangles of area $\Omega$, shortest side $L$, $n_L=N/\Omega\to n$. Write $e_L$ for the unpinned energy per particle of any sequence of normalized bosonic states bounded above by $E$ per particle. Use minimum-image distances. Periodization changes this by $O(NL^{-3})=o(1)$ per particle since all noncentral images are at least order $L$ away and the image sums converge.

Let $e_{\rm rib}(B)$ be the infimum of free-space energy per particle over finite positive particle numbers in a Dirichlet strip of width $B$ in $y$, with compact support in $x$. For arbitrarily large dyadic $W$ we obtain
$$
\liminf_{L\to\infty} e_L \ \ge\ e_{\rm rib}(W+2)+
\frac{2D(1-s^2)n\log W-C}{W}. \tag{1}
$$
$C$ may depend on $E$ and the model but is independent of $W$. First choose $W$ large enough for strict gain, then take the bulk limit. A pin of magnitude $\epsilon$ changes any energy per particle by at most $\epsilon$ and can be removed last. The unpinned comparison applies also to the ground infimum (bounded above using disjoint smooth packets on a fixed-density grid). At zero applied pressure a finite trial piece can be copied into widely spaced, disjoint ribbons and symmetrized. The excess interaction per particle of the copies tends to zero by summability. Thus a lower-energy test state is physically available upon dilution. The estimate need not imply observable breakup on laboratory length scales.

## Control of local crowding

Partition the torus into small squares or rectangles of side lengths in $[a,2a]$ with counts $m_j$, and put $S=\sum_j m_j^2$. In one cell $V\ge c a^{-12}$ for sufficiently small $a$. The negative part is bounded by $C_0(1+|r|)^{-3}$, so the row sum of its intercell suprema is $O(a^{-2})$. By $2m_jm_k\le m_j^2+m_k^2$ the total potential is bounded below by $c_a S-C_a N$ with $c_a>0$ after fixing $a$. Thus $\langle S\rangle=O(N)$ by positivity of kinetic energy. Below, pair sums against any nonnegative envelope whose cell suprema have uniformly bounded row sum cost $O(S)$ pointwise. In particular this covers bounded short-range errors, $(1+|r|)^{-3}$ and $W |r|^{-3}\mathbf 1_{|r|>W}$ for $W\ge 2$.

## Extracting one window

Use $h(r)=h_{W^2}(x)h_W(y)$ where $h_b$ is one on a length $b$ interval and falls to zero on each adjacent unit interval by a cosine quarter-wave. Set $H=\int h^2$ and
$$
P(r)=H^{-1}\int h(u)^2 h(u+r)^2\,du.
$$
For each common translation, localize each particle with the two multipliers $h$ and $\sqrt{1-h^2}$ and keep only the energy of particles assigned to $h$. For fixed outside coordinates each such wavefunction is symmetric in its inside particles, with Dirichlet support in the window. Its inside energy is at least $e_{\rm rib}(W+2)$ times the inside population times its squared norm, with zero for empty windows. For fixed $W$ and $L>4(W^2+2)$ the window unwraps with unchanged pair distances.

Sum over assignments, integrate translations and divide by $H$. The total inside population becomes $N$. In an inside gradient term all other assignments sum to one, the cross term integrates to zero by $\int h\nabla h=0$, and the added kinetic cost per particle is $(\hbar^2/2m)\int|\nabla h|^2/H=O(W^{-1})$. No outside gradient is charged. A pair is retained with weight $P$. Thus
$$
e_L-e_{\rm rib}(W+2)\ \ge\
N^{-1}\left\langle \sum_{i<j} V(r_i-r_j)(1-P(r_i-r_j))\right\rangle - C/W .
$$
The autocorrelation of each squared cutoff differs from the overlap of two sharp intervals by at most a constant before normalization. Consequently $0\le P\le1$ and, on $|r|\le W$,
$$
W(1-P(r))= |y|+O(1+|x|/W)=|y|+O(1).
$$
Outside that ball use the tail bound in the preceding section. Inside the unit ball discard positive contributions and bound the negative part. Elsewhere discard the positive core. Pointwise, the removed energy multiplied by $W$ is at least
$$
D\sum_{i<j} K_W(r_i-r_j)-O(S),\qquad
K_W(r)=\mathbf 1_{1\le |r|\le W}
\frac{|\sin\phi|(1-3s^2\cos^2\phi)}{|r|^2}
$$
with $\phi$ measured from $x$.

## Why correlations cannot cancel the logarithm

Use the unnormalized Fourier transform. At zero frequency
$$
\widehat K_W(0)=4(1-s^2)\log W.
$$
At every frequency $\widehat K_W(k)\ge -C$ uniformly in $W$. To see this, decompose the annulus into dyadic shells of radii $R=1,2,\dots,W/2$ (powers of two). Their transforms equal $\widehat K_2(Rk)$ up to null sets. For $R|k|\le 1$, each is bounded below by $-C R|k|$ by the nonnegative shell integral and finite first absolute moment at unit scale. For $R|k|>1$, each has absolute value $\le C/(R|k|)$ by one integration by parts along $k$ since the annular function has bounded variation, including the two circular jumps. The two error series are geometric.

Smear the configuration by a fixed smooth nonnegative unit-integral bump of radius $1/10$ and call the resulting density $f$. Then $\int f=N$ and $\int f^2\le C S$ by finite cell overlap. Replacing $\sum_{i,j}K_W(r_i-r_j)$ by $\int f(K_W*f)$ costs at most $C S$. Indeed away from the jumps the local Lipschitz error is $O((1+|r|)^{-3})$ outside the unit neighborhood, while the outer jump costs $O(W^{-2})$ on a fixed-width annulus meeting $O(W)$ cells per row. Small distances cost a bounded local error, including the diagonal (take $K_W(0)=0$). The kernel fits inside the torus. Parseval now gives
$$
2\sum_{i<j} K_W(r_i-r_j)\ \ge\
4(1-s^2)\log W\,N^2/\Omega - C S .
$$
Substitution and $\langle S\rangle=O(N)$ prove (1). No liquid-state factorization, translational invariance or off-diagonal order was used.

## Boundary of the result

At exactly in-plane polarization the logarithmic coefficient vanishes. Local metastability, the optimal isolated ribbon morphology and the stiffness or one-particle matrix of a density-constrained phase are unresolved. The proof excludes the premise of a globally stable, freely dilatable positive-density phase when $\cos\theta\ne0$. It does not assign a zero twist response to a bulk state held at fixed density.

The accompanying NumPy check tests the angular coefficient, the signed annular convolution and the window approximation. Its numerical frequency sample plays no role in the uniform bound.

## Research record

[PC-2333](https://openrsi.foundation/openrsi-physics/commons/p/PC-002333/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy tests four angular integrals, four discrete convolution spectra and the normalized window overlaps at six widths. The analytic dyadic bound covers all modes.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
