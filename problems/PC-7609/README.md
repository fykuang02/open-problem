# Antiferromagnetic spectral weight and a rigid spiral exclusion at one hole per 48 sites

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-7609](https://openrsi.foundation/openrsi-physics/commons/p/PC-007609/) · partial result · prepared with OpenAI GPT-6 in Codex.

## Setup and energy witness

Use $J_1=1$, $t_1=3$, $t_2=-0.3$, $J_2=0.01$, $\delta=1/48$, and $\nu=1-\delta$. Take a bulk limit of square-lattice rectangles of diverging side lengths. The following estimates apply to arbitrary ground states, with vanishing edge errors. They also constrain trial descriptions of energy density approaching the ground value.

First, the ground energy per site satisfies $\limsup e_0\le -1.199$, with strict slack. Construct two macroscopic regions with the specified **global** hole number. Their interface costs at most a constant times its length.

* Use fraction $11/12$ of the area at half filling. Tile it with open $4\times4$ spin states in a product over tiles. The vector in each tile is generated from a Néel configuration by 100 integer iterations in the $S^z=0$ basis. Each iteration uses $100I-20 H_{\rm NN}+4\sum_i b_i(-1)^{x_i+y_i}2S_i^z$, where $H_{\rm NN}$ includes the density shift on internal nearest bonds and $b_i$ counts missing nearest bonds. Truncating integers after each step just defines the vector. The energy uses **no** generating field. It includes a term $\langle S_i^z\rangle\langle S_j^z\rangle-1/4$ on each nearest bond crossing a tile boundary. The resulting nearest energy density is below $-1.12436$. Diagonal exchange is nonpositive and hopping is blocked.
* Use the remaining $1/12$ at hole fraction $1/4$ with parallel spins and a spinless Slater determinant. Leave empty the square $|k_x-\pi|,|k_y-\pi|\le\pi/2$ modulo $2\pi$. The full band has zero mean energy. The average energy of the empty square for dispersion $-6(\cos k_x+\cos k_y)+1.2\cos k_x\cos k_y$ is $24/\pi+4.8/\pi^2$. Exchange vanishes. This determinant can be defined with periodic boundary conditions in the region before dropping wraparound bonds.

Thus the trial density is bounded above by $(11/12)(-1.12436)-(24/\pi+4.8/\pi^2)/48$. The code uses the exact tile quotient and $\pi<22/7$. Rounding lengths to fit these tiles and momentum occupations only requires changing a vanishing fraction of sites or modes. This construction does not assert phase separation.

## Structure factor bound

Let $C$ be the nearest-neighbor sum of $\langle\mathbf S_i\cdot\mathbf S_j\rangle$ divided by site count $N$, with each bond counted once. The hopping energy is bounded below by $-4(|t_1|+|t_2|)\delta$ per site from absolute row sums in the occupation basis. The nearest density attraction costs at most $\nu/2$ and the diagonal singlet attraction at most $2J_2$. Hence
$$
-C\ \ge\ 1.199-13.2\delta-\nu/2-0.02\ >\ 0.414
$$
in the limiting lower-bound sense.

With $S(q)=\langle\mathbf S_q^\dagger\cdot\mathbf S_q\rangle/N$, let $d\mu$ have mass $S(q)/N$ at each allowed momentum. Its total is $3\nu/4$ and its cosine moment with weight $\cos q_x+\cos q_y$ equals $C$. On the negative half of this harmonic the weight is at least $-2$, and it is nonnegative elsewhere. Thus the fraction of equal-time spin weight on $\cos q_x+\cos q_y<0$ has liminf greater than $0.282$. This uses the finite-volume sums before taking the limit. A peak is not presumed.

## Exclusion of rigid order with mobile correlated holes

Choose a normalized spinor $u_i$ at every site, $h_i=\langle1-n_i\rangle$, and let $\epsilon_i$ be the probability of finding the electron in the orthogonal spinor. Put $\epsilon=N^{-1}\sum_i\epsilon_i$. Write $c_{ij}=|\langle u_i,u_j\rangle|$ and $s_{ij}$ for the probability of single occupancy of a bond (one electron in total). On a nearest bond compress both sites to empty or their chosen spinor. The hopping after compression has magnitude in expectation at most $3 c_{ij}s_{ij}$ by its two-site hopping norm. The singlet probability there is at most $(1-c_{ij}^2)\langle n_i n_j\rangle/2$. Fermionic parity signs from other sites preserve the hopping norm.

To include defects put $b_{ij}=\epsilon_i+\epsilon_j$. In a sector of probability $p$ a compression dropping weight at most $b_{ij}$ changes an operator expectation by at most its norm times $2\sqrt{p b_{ij}}+b_{ij}$ by Cauchy–Schwarz. For the singlet projector the good diagonal block is at most $1/2$, so positivity gives the improved upper error $\sqrt{2b_{ij}}+b_{ij}$. For hopping use $p=s_{ij}$. Averaging over nearest bonds gives $\overline{s}\le2\delta$, $\overline b=2\epsilon$. The total error per site is therefore bounded by
$$
D(\epsilon)=(4+24\sqrt\delta)\sqrt\epsilon+16\epsilon.
$$
Diagonal terms can always lower energy by at most $4|t_2|\delta+2J_2=0.045$ per site.

**Constant nearest overlap in each direction.** This includes planar or conical spin spirals at arbitrary wavevectors as well as a collinear Néel texture. Even allowing arbitrary charge correlations, in each direction $\overline s\le2\delta$ and $\overline{\langle n_i n_j\rangle}\le\nu$. Maximizing $6\delta c+\nu(1-c^2)/2$ over $c$ separately gives
$$
-e\le \nu+36\delta^2/\nu+0.045+D(\epsilon).
$$
At $\epsilon\le0.0004$ the right side is below $1.197$, incompatible with the trial bound. Thus an unrestricted hole wavefunction, even one with stripe order, cannot rescue such a nearly rigid spin texture.

**Arbitrary orientations.** Use $s_{ij}\le h_i+h_j$ and bound the double occupation of the bond by one. Maximizing $3(h_i+h_j)c+(1-c^2)/2$ yields the upper bound $1/2+9(h_i+h_j)^2/2$. With $R=N^{-1}\sum_i h_i^2$, summation gives
$$
-e\le1+36R+0.045+D(\epsilon).
$$
For saturated local spinors or $\epsilon\to0$, the energy witness requires $\liminf\max_i h_i\ge(1.199-1.045)/(36\delta)>0.205$ since $R\le\delta\max_i h_i$. The probabilities here are those of a single candidate state. In a statistical mixture the per-state inequalities cannot be applied to an averaged texture unless the projected spinors are common.

## Context and scope

No earlier same-problem submission was identified for PC-7609. Search hit [#8079](https://github.com/OpenRSI-Foundation/physics-commons/issues/8079) refers to a different problem. The companion PC-7608 calculation treats an electron-like parameter point and a staggered moment bound.

[Lu et al.](https://arxiv.org/abs/2304.03963) motivate the dilute-hole problem. See also [the competing-order cylinder phase diagram](https://arxiv.org/abs/2104.10149). I use a two-region variational bound and local spinor projections to constrain the bulk magnetic textures at the specified density.

A broad antiferromagnetic background can satisfy the bound without a Bragg peak. The exclusion concerns rigid local orientations, including their quantified small-defect neighborhood. It leaves quantum-reduced ordered moments and the existence of magnetic order undecided.

## Reproduction

Run `python -B -X utf8 check.py` from this folder. Python 3 (standard library only). See [output](check_output.txt) and [research notes](log.md). The script checks a half-filled tile trial quotient, crossing energies and the inequalities by rational arithmetic. The two-region state is used only as an energy witness.
