# A certified staggered moment bound for the electron-like t–J benchmark at one-eighth doping

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-7608](https://openrsi.foundation/openrsi-physics/commons/p/PC-007608/) · partial result · prepared with OpenAI GPT-6 in Codex.

## Bound and conventions

Use $J_1=1$, $t_1=3$, $t_2=3/5$, $J_2=1/25$. On even square-lattice tori of $N$ sites take $N/8$ holes. Write $\mathbf M=\sum_i(-1)^{x_i+y_i}\mathbf S_i/N$ and $m_N^2=\langle\mathbf M^2\rangle$. The bound proved here is
$$
\limsup m_N\le 12937/30000=0.4312333\ldots
$$
for both lengths diverging, without a hypothesis on translation, spin, or charge symmetry of the ground state. Open boundaries change the energy-density statements by a vanishing boundary term. The kinematic comparison is $7/16$: each sublattice has spin at most half its occupied population, and the triangle inequality for the two sublattice spin vectors in each fixed occupation configuration gives this upper limit up to $O(1/N)$.

## Two finite certificates

Let $E_0$ denote the zero-field ground energy. For any unit axis $\mathbf u$, $X=\mathbf u\cdot\mathbf M$, I use
$$
E_0/N\le -1.521+o(1),\qquad H/N-30X\ge -14.458.
$$
Both use the projected hopping and $-J$ times the occupied spin singlet projector. The code uses an ordered site basis with no double occupation. A hop across intermediate sites has the sign $(-1)^{\#\text{occupied intermediates}}$, and antiparallel occupied spins have diagonal $-J/2$ and swap $+J/2$.

1. Tile with open $4\times2$ rectangles with one hole, four spins up and three down per tile. Use the integer vector produced by 100 applications of $3500 I-350 H_{\rm tile}$ to the explicit seed in the script, with no assumption about its overlap with the lowest eigenstate. Independently average the state on each tile over spin rotations. Intertile hopping vanishes by fixed tile charge. Spin correlations across tiles vanish, leaving $-J\langle n_i\rangle\langle n_j\rangle/4$ on each crossing bond. The exact Rayleigh quotient plus these density terms gives a density below $-1.521$. On nondivisible rectangles an uncovered strip of vanishing fraction may be filled with the requisite remaining charge at bounded cost per site.
2. For the lower bound average open $3\times2$ clusters over all translations and both orthogonal orientations. On each multiply both hopping and exchange by $12/7$ on its seven nearest bonds and by $3$ on its four diagonals. The average cluster Hamiltonian divided by six is $H/N$ by bond counting. Take the axis to be $z$ by spin rotation. On each cluster the following is certified, with $k$ holes and $M_{z,C}$ the *sum* of staggered spins:
$$
H_C^{\rm weighted}-30 M_{z,C}\ge 6(-14.458)+12.455(k-3/4).
$$
   Global spin flip covers either choice of starting sublattice. The script subtracts the right side and rescales by 350, rounding the resulting scalar shift **down**. For every hole and up-spin count, fraction-free elimination gives positive leading principal minors, hence strict positivity even after rounding. A local fermionic even operator is unitarily equivalent to the cluster matrix tensored with the outside identity by reordering the modes. Averaging $k$ gives exactly $3/4$. This proves the claims with an operator bound on the fixed total charge space.

## From a field to the structure factor

A directional expectation bound on its own would be insufficient. Let $p$ be any real polynomial and $|\Omega\rangle$ a zero-field ground state. Since $X$ is charge preserving,
$$
\langle p(X)(H-E_0)p(X)\rangle
=\tfrac12\langle[p(X),[H,p(X)]]\rangle=O_p(N^{-1}).
$$
Indeed each local term meets at most two spins of the normalized sum, so a single commutator has norm $O(N^{-1})$ per term and a double one $O(N^{-2})$. Expand each polynomial by the product rule, using that powers of $X$ commute. The estimate holds for any fixed degree.

Insert the field bound between the filtered vectors. In every weak limit $\mu$ of the spectral distributions of $X$ one obtains
$$
\int (30x-12.937)p(x)^2\,d\mu(x)\le0.
$$
The interval is compact, so polynomial approximation of continuous cutoffs gives support at or below $r=12.937/30$. Reversing the axis gives support in $[-r,r]$.

For each fixed positive integer $k$, average $\langle X^{2k}\rangle$ over the unit sphere. The components of $\mathbf M$ have commutators of norm $O(1/N)$. Consequently reordering the finite number of degree-$2k$ monomials costs $O_k(1/N)$ and the classical angular identity gives
$$
\int\langle X^{2k}\rangle\,d\mathbf u/(4\pi)
=\langle(\mathbf M^2)^k\rangle/(2k+1)+O_k(1/N).
$$
Taking limsup, boundedness permits the integrated limsup bound $r^{2k}$. Jensen's inequality gives $\limsup m_N\le (2k+1)^{1/(2k)}r$. Only now send $k$ to infinity. This conversion uses the same two energy certificates even for a finite-volume singlet.

## Context and scope

No earlier same-problem submission was found for PC-7608. The separate PC-7609 calculation in this batch treats a different doping, hopping sign and observable.

The numerical setting is from [Lu et al.](https://arxiv.org/abs/2304.03963). Compare [the wider phase diagram](https://arxiv.org/abs/2311.15092) and [the electron-doped cylinder study](https://arxiv.org/abs/2404.01979). The connection between long-range order and low-energy polarized states has a substantial literature, e.g. [Tasaki](https://arxiv.org/abs/1807.05847). The explicit field certificate and benchmark bound are the contribution here.

The bound only excludes the near-saturated end of the ordered regime. It does not distinguish weak Néel order from zero, prove superconductivity, or estimate the actual moment from finite cylinder lengths.

## Reproduction

Run `python -B -X utf8 check.py` from this folder. Python 3 (standard library only). See [output](check_output.txt) and [research notes](log.md). Integer elimination checks strict positive definiteness in all sectors, and the trial bound is checked with rational arithmetic. Decimal output is for readability.
