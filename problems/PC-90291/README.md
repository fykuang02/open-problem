# PC-90291. Strong-coupling Peierls order at any fixed phonon-to-hopping ratio

**Result.** For the [spinful half-filled bond-phonon SSH chain](https://openrsi.foundation/openrsi-physics/commons/p/PC-090291/) put
$$
 J=4g^2/\omega,\qquad a=t/J,\qquad \nu=\omega/J .
$$
The thermodynamic expectation of $D_L=L^{-1}\sum_j(-1)^j B_j$ selected by $h\downarrow0$ has lower limit at least $2/3$, uniformly in the choice of ground state, whenever
$$
 0<\nu\le2^{-40},\qquad 2^{20}\nu^2\le a,\qquad a^2\le 2^{-36}\nu . \tag{1}
$$
In particular **every** fixed $0<\omega/t<\infty$ works if $g/t$ is sufficiently large and finite. For example take $\omega=t$ and $g/t=2^{19}$. This sufficient region is far from an estimate of a critical coupling.

[Huai-Ming Yu and Qingyun Qian, #3648, pinned proof](https://github.com/hmyuuu/OP/blob/1e464c01a90fd61f06d74ccd30e8e8d5e2bb01c1/problems/PC-090291-quantum-ssh-peierls-dimerization/proof.md) already proves the requested existence, for $a\le 2^{-26}$ and $\nu/a\le 2^{-23}$. I use the reflection, path and half-filling results in that proof with the changes specified below. The new step separates the magnitude and the sign of a dimer. The cost of sign control here scales as $\nu^2/a$. This removes the upper restriction on $\omega/t$. Compare the [static Peierls problem](https://doi.org/10.1103/PhysRevLett.59.1309).

## 1. Common framework and precise dependencies

Write $f=h/J$, $\epsilon_j=(-1)^j$, $u_j=a+f\epsilon_j$. I use the auxiliary periodic spin Hamiltonian from §§1–2 of #3648,
$$
 \mathcal H(f)=\sum_j[-(\nu^2/4)\partial_j^2+(x_j-u_j)^2-\nu/2-x_j C_j],\quad
 C_j=\sum_{\sigma=1,2}(S^+_{j,\sigma}S^-_{j+1,\sigma}+S^-_{j,\sigma}S^+_{j+1,\sigma}).
$$
Here $x_j=u_j-\sqrt{\nu/2}\,(b_j+b_j^\dagger)/\sqrt2$ and $S^+=|1\rangle\langle0|$. Use the unrestricted spin trace $Z_f$ at inverse temperature $\beta=L/\nu$, along multiples of eight. Specifically the following results there are used.

* The limiting ground energy density $e(f)$ agrees with that for the half-filled electronic model, with the all-even limit. This uses the bounded single-seam energy comparison, the squared one-species trace and spin reversal in one species, not a classical-phonon approximation. The arguments up to (9) require fixed $a,\nu>0$ and no small ratio $\nu/a$. In particular $Z_0\ge e^{\beta L(1/2+a)}$.
* The zero-field path law has the oscillator bridge representation (6)–(8), positive by the square of the real one-species trace. A one-time position observable has the quantum Gibbs marginal. As in §§4–5, a reflection-invariant failure test on three successive bonds throughout a time slab $T=1/\nu$ has the chessboard bound (13) on each tiling by tiles of spatial period four. The estimate uses the unmodified zero-field measure. The hopping coefficients on the spatial reflection plane are integrated with oscillator mean $a\ge0$ and positive covariance. Neither the measure nor the reflection plane is changed by testing absolute values on the **interior** bonds.
* I use the bridge range bound (15), the contour count from (17) to (18), and the second-moment estimate of §6. Their constants do not require $\nu/a$ small. Below I recheck the step giving (17), where the old ratio restriction enters.

## 2. A potential bound independent of the sign-selection scale

For the consecutive pair $(x_{i-1},x_i)$ let $d_i$ be its distance to $\{\pm e_1,\pm e_2\}$. For $L\ge8$ the estimate needed here is
$$
 \sum_j[(x_j-a)^2-x_jC_j]
 \ \ge -(1/2+a+2^{12}a^2)L+a^2\sum_jx_j^2+2^{-12}\sum_i d_i^2. \tag{2}
$$
Indeed the free spin hopping in each number sector is free fermion hopping with a possible seam sign for each species. For either signed one-particle adjacency $A$ the two-species energy is bounded below by minus the larger trace norm over signs. With $R_i=\|(|A|-I)e_i\|$, (11) and its subsequent geometric estimate in #3648 give
$$
 \sum_j x_j^2-\operatorname{Tr}|A|=-L/2+\tfrac12\sum_i R_i^2,
 \qquad \sum_i d_i^2\le 2^{10}\sum_i R_i^2 .
$$
For clarity the latter follows from $|\|(x_{i-1},x_i)\|-1|\le R_i$, $|x_{i-1}x_i|\le R_{i-1}+R_{i+1}+R_{i-1}R_{i+1}$ by expanding two columns of $|A|$, and $d_i\le9(R_{i-1}+R_i+R_{i+1})$ by separating radii below $1/2$ or a neighbor error above one. In the remaining case the larger absolute coordinate is at least $1/(2\sqrt2)$, so the smaller is at most $2\sqrt2$ times their product. Now $x_{i-1}+x_i\le1+\sqrt2 d_i$, $\sum x_j^2\le L+\sum d_i^2$ and $\sqrt2 a d_i\le2^{-13} d_i^2+2^{12}a^2$. Use $a^2\le 2^{-13}$ to conclude (2).

## 3. Order of the magnitudes

Call a triple good if its three **absolute values** stay within sup distance $\delta=1/32$ of a fixed alternating triple 010 or 101 during the whole slab. Reverse order preserves this predicate. Put $r=\delta/2$. If a tile fails, either a path has range at least $r$, or the two internal squared pair distances sum to at least $r^2$ at every time. Indeed at a time when both distances are less than $r$ the nearest absolute pairs must agree on the common entry, and taking absolute values cannot increase the path range.

There are $L^2/4$ tiles on one tiling. As in (12) of #3648 the spin trace and (2) cost at most $4^L\exp(\beta L(2^{12}a^2+\nu/2))$ after the partition lower bound. The remaining path weight includes $a^2\sum x_j^2$ and $2^{-12}\sum d_i^2$ integrated over time. Distinct tiles of the tiling use disjoint internal pairs and disjoint bond-slab labels. On a failed tile absorb the pair cost by the constant $e^{-2^{-12}r^2/\nu}$ plus the three range indicators. Integration over time-constant offsets costs at most $(aL)^{-L}\le1$ eventually, leaving independent centered bridges. Each collection of $m$ specified range events costs at most $(6e^{-r^2/(16\nu)})^m$ by (15). Expanding the product gives
$$
 \Pr(\text{all tiles fail})^{4/L^2}
 \le 4^{4/L}e^{2+2^{14}a^2/\nu}
       (e^{-2^{-24}/\nu}+18e^{-2^{-16}/\nu})<2^{-1024}.
$$
Indeed $2^{-24}/\nu\ge 2^{16}$ and $2^{14}a^2/\nu\le2^{-22}$. Chessboard dissemination and selection of a largest residue class therefore give probability at most $2^{-256|A|}$ for failures on any specified set $A$ of the overlapping tests.

The sign $\eta_{j,k}$ of $\epsilon_j(|x_j|-|x_{j+1}|)$ on good tiles is constant in the slab and agrees between adjacent good tiles. Give failed tiles label $+1$. By the torus contour count of #3648, §6, disagreement with a fixed reference label $\eta$ has probability below $2^{-50}$. Its proof uses only that each contour edge touches a failed tile, so the absolute-value labels satisfy the same hypotheses. Write an overline for the uniform bond-time average. The cited second-moment comparison gives $\mathbb E\overline{x^2}\le64$ for these fixed parameters and large $L$. With $P=2^{-49}$, averaging the adjacent difference and applying Cauchy–Schwarz on the exceptional set gives
$$
 \mathbb E[\eta\,\overline{\epsilon |x|}]
 \ge (1/2-\delta)(1-P)-8\sqrt P . \tag{3}
$$

## 4. Uniform control of negative bonds by localization and a spin gauge

Let $\rho$ be the auxiliary quantum Gibbs state at zero field and $E_L$ its ground energy. Then $\operatorname{Tr}\rho\mathcal H(0)-E_L=o(L)$ at $\beta=L/\nu$. Indeed $Z_0(1)\le C^L$ by a confining oscillator comparison, $E_L\le0$, and convexity of $\log Z_0(\beta)+\beta E_L$ bounds the excess per site by $\log C/(\beta-1)$.

Choose a Lipschitz angle $\alpha(x)$ equal to zero for $x\ge0$, $\pi/2$ for $x\le-\delta$, and linear in between. Take the product partition of unity $P_S(x)$ with factors $\sin\alpha(x_j)$ on a subset $S$ of bonds and $\cos\alpha(x_j)$ elsewhere. Then $\sum_S P_S^2=1$ and $\sum_S|\partial_j P_S|^2\le\pi^2/(4\delta^2)$. For each $S$, after localizing, reflect the coordinates of $S$ and conjugate the spins by site signs on both species. These signs can be chosen so $C_j$ changes sign precisely on $S$ except possibly at one fixed seam, by propagation along the cut chain. Thus the hopping is unchanged away from the seam. At that seam the energy difference is bounded by $4|x_L|$ since $\|C_L\|\le2$. The scalar potential changes by $4a x_j$ on each reflected bond, a gain on the negative support of its sine. The reflections preserve the kinetic form.

Sum the ground-state variational inequalities for the transformed subnormalized states $P_S\rho P_S$. The product rule and $\sum_S P_S\partial_j P_S=0$ bound the total kinetic cost by $L\nu^2\pi^2/(16\delta^2)$. One obtains
$$
 4a\sum_j\langle(-x_j){\bf1}_{x_j\le-\delta}\rangle
 \le \operatorname{Tr}\rho\mathcal H(0)-E_L+
 L\nu^2\pi^2/(16\delta^2)+4\langle|x_L|\rangle .
$$
The seam term is $O(1)$ by translation and the second-moment bound. All comparisons are on the oscillator form domain. Using the one-time path marginal and stationarity therefore gives
$$
 \limsup_L\mathbb E\overline{(-x)_+}
 \le\delta+\frac{\pi^2\nu^2}{64 a\delta^2}.
$$
Combining with (3) and (1) gives $\liminf_L\mathbb E|\overline{\epsilon x}|>1/3$ even allowing a loss twice this negative-part bound.

## 5. Field selection

One-site translation makes $\overline{\epsilon x}$ symmetric. In the transformed coordinates the only $f$ dependence is in the wells, so
$$
 Z_f/Z_0=e^{-\beta Lf^2}\mathbb E\cosh(2f\beta L\overline{\epsilon x}).
$$
By Jensen the limiting ground energy drop per site is at least $2f/3-f^2$ for $f>0$. Here the free energy per site differs from its ground value by $O_f(1/\beta)$ by the same confining comparison as in §4. The common thermodynamic limit from §1 transfers the drop to all even electronic rings. In the original coordinates the perturbation is $-fLD_L$, so the variational principle applied to any ground state at $f>0$ gives the claimed lower limit. For arbitrary fixed $\gamma=\omega/t$ take $\nu=\gamma a$ and then $a>0$ sufficiently small in (1).

## Reproduction

Run `python -IB check.py`. The script checks the numerical slack with rational bounds and exhaustively tests the seam rule and local angle cost on small rings. No phonon truncation enters the proof.
