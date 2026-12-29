# H1 · Pair spectra and the energy cost of changing density

**Feng-Yuan Kuang · Huazhong University of Science and Technology · 30 December 2026.** Partial results for [PC-4354, H1](https://openrsi.foundation/openrsi-physics/hubbard-2d/H1/). It remains open whether the uniform pair weight stays positive or vanishes in the thermodynamic limit. This is an analytic study with finite algebra checks. It contains no numerical extrapolation.

## Model

Take a periodic square, $V=L^2$, $4\mid L$, $L\ge8$, and in particular the sequence $16\mid L$ specified for stripe-compatible periodic squares. Use $t=1$, no diagonal hopping, zero applied field and
$$
 H=-\sum_{\langle xy\rangle,\sigma}(c^\dagger_{x\sigma}c_{y\sigma}+c^\dagger_{y\sigma}c_{x\sigma})+8\sum_x n_{x\uparrow}n_{x\downarrow},
 \qquad N=\rho V,\quad \rho=7/8.
$$
Write $\mathcal N$ for the number operator. Let $E=E_L(N)$ be the minimum at fixed **total** count. Denote the canonical thermodynamic energy per site by $e(n)$ at electron density $n$. Following the [collection convention](https://openrsi.foundation/openrsi-physics/hubbard-2d/),
$$
 \Delta_x=\frac1{4\sqrt2}\sum_{|a|=1}\eta_a
 (c_{x\uparrow}c_{x+a,\downarrow}-c_{x\downarrow}c_{x+a,\uparrow}),
 \quad B_q=\frac1V\sum_x e^{iq\cdot x}\Delta_x,\quad P_q=\langle B_q^\dagger B_q\rangle.
$$
Here $\eta_a=1$ horizontally and $-1$ vertically. The question concerns $P_L=P_{q=0}$. All estimates on weights apply to every density matrix on the canonical ground space, including in the presence of degeneracy and broken translation symmetry. The linked-vector criterion below is posed for specified pure ground vectors. The balanced sector has the same ground energy at this even $N$ by spin symmetry.

## Main results

**1. Unconditional concentration in total energy.** Choose *any* supporting slope $\mu$ of $e$ at $\rho$. For every unit canonical ground vector $\psi$, uniformly in grid momentum,
$$
 \|(H-E+2\mu)B_q\psi\|^2+
 \|(H-E-2\mu)B_q^\dagger\psi\|^2
 \le \frac{8C_\mu(48L+8)+4\sqrt{C_\mu D_\mu/2}}{V}.
$$
Here $C_\mu=813/200+\sqrt{1+(4-\mu)^2}/2$ and $D_\mu=3072(10+|4-\mu|)^3$. This gives a vanishing second moment for the unnormalized pair-removal and addition spectra at the physical chemical potential. The weights themselves might vanish. No assumption is made about finite-volume convexity or a sign of the canonical gaps.

**2. A necessary condition using order at just one density.** If $p=\limsup P_L>0$ for even one sequence of ground states, $e$ has a unique supporting slope $\mu$ at $\rho$ and
$$
 0\le\limsup_{h\to0}
 \frac{e(\rho+h)-e(\rho)-\mu h}{h^2}
 \le \frac{C_\mu}{8p}<\frac{29}{32p}.
$$
Importing three earlier energy bounds improves the final comparison to $3/(4p)$. No hypothesis on pair order at nearby densities is needed. In particular even a differentiable equation of state with a divergent one-sided quadratic quotient would exclude uniform order. This is stronger than testing only a corner. No such divergence or corner is established here.

**3. Arbitrary orbitals and the far-separation diagnostic.** If the two one-sided slopes at $\rho$ differ, then
$$
 \max_q P_q=O(L^{-1}),\qquad
 \lambda_{\max}(\Gamma)=O(L),\qquad |Q_L|=O(L^{-3/4}).
$$
Here $\Gamma$ is the full two-particle density matrix on unordered spin-orbital pairs. The $Q_L$ convention averages over all origins with the periodic Euclidean mask and normal Wick subtraction. For a prescribed origin without translation symmetry, the corresponding bound is $O(L^{-1/2})$. The energy and tangent tests also extend to arbitrary normalized pair orbitals with different explicit constants. [TRIALS](TRIALS.md) treats states with a nonzero variational energy error.

**4. Equivalent spectral test for uniform order.** Fix any sequence of unit canonical ground vectors $\psi_L$ and any supporting slope $\mu$. The following are equivalent.

* $\liminf_L \|B_0\psi_L\|^2>0$.
* There is a constant $a>0$ such that for every integer sequence $1\le R_L=o(L)$ there are, at all sufficiently large sizes, a common slope $s_L\to-2\mu$, half-widths tending uniformly to zero, and unit vectors $w_j$ in the corresponding spectral windows about $E+js_L$ at counts $N-2j$, $|j|\le R_L$. They obey $w_0=\psi_L$ and $|\langle w_{j+1},B_0 w_j\rangle|\ge a$ at **every** adjacent link.

For the forward direction take any fixed lower bound $p>0$ on the weights eventually. Write $d_\mu=E-\mu N-\min\sigma(H-\mu\mathcal N)$. By [the exact-count bound, Eq. (2)](ENERGY.md), $\alpha=\sqrt{(1+d_\mu)/V}=O(L^{-1/2})$. [TOWERS](TOWERS.md) gives $a=\sqrt p/3$ and widths $O_p((R_L/L)^{2/3})$, with an extra $O_p(L^{-1/2})$ allowed at $j=\pm1$. One may instead prescribe $s_L=-2\mu$ exactly when $R_L=o(\sqrt L)$, with widths $O_p(|j|/\sqrt L+j^2/V)$. Conversely the link from 0 to 1 alone gives $\|B_0\psi_L\|^2\ge a^2$. Both implications hold on subsequences. The windows need not contain the ground energy of their destination sectors. Their centering and links are essential to the forward statement. The argument does not identify low-energy variational order with exact ground-state order.

## Proof and checks

1. [Exact-count surface bound](ENERGY.md) uses two copies and one active rectangle to control the distance to the finite convex envelope.
2. [Commutator estimates](CONSTANTS.md) reduce the local interaction to three spatial orbitals for all $q$.
3. [Response and single-density test](RESPONSE.md) prove the spectral and tangent bounds, including the optional use of H3 and H13.
4. [Linked spectral windows](TOWERS.md) construct a regularized partial isometry, measure a common energy increment and restore the prescribed ground vector.
5. [Full two-particle matrix](FULL.md), [far correlations](FAR.md) and [variational energy errors](TRIALS.md) extend the test to the three settings described above.

Run `python -IBO verify.py` in this directory with Python 3.10 or later. [The verifier](verify.py) uses integers and rational numbers only. It checks the six-mode anticommutators, the polynomial over $\mathbb Z[\sqrt5]$, the root bound, the Fourier polynomial identities and scalar comparisons. A separate six-spin-orbital example tests complex conjugation, the Majorana normalization and all 144 single-slot replacements. It does not verify the analytic proofs, reconstruct the earlier energy inputs or decide H1.

Optional independent checks use `python -IBO audit_matrix.py` with SymPy (tested with 1.14.0) and `python -IBO audit_clifford.py` with the standard library. The first tests both signs of a matrix bound by positive principal minors and recovers the Fourier moments by Laurent coefficients. The second checks every quadratic coefficient of the Majorana identities for a general complex pair function on six spin orbitals.

See the [check output](check_output.txt), [review and work log](log.md), and [selected research excerpts](trace/session.jsonl).

## Relation to earlier work

[Tasaki and Watanabe, Eqs. (10)–(11) and Supplement A](https://arxiv.org/pdf/2105.10692) relate order to canonical charge gaps and bound changes of slope assuming uniform order on a density interval. [Aizenman, Lieb, Seiringer, Solovej and Yngvason, Sec. IV](https://arxiv.org/pdf/cond-mat/0403240) give a single-density quadratic bound by projection and rotation in a particle-hole symmetric hard-core Bose gas. The present calculation treats the doped fermion system at a generally nonzero supporting slope and controls both unnormalized outgoing spectra in the original state.

For the low-energy sequence compare [Koma and Tasaki, Theorems 2.3–2.4](https://arxiv.org/pdf/cond-mat/9708132) and [Tasaki, Theorem 3.1](https://arxiv.org/pdf/1807.05847). Here the physical nearest-neighbor pair operator does not obey the on-site spin algebra, and the starting state only minimizes the Hamiltonian at one count. The construction uses linked spectral subspaces and a prescribed source. No priority claim is made.

Related calculations in this project include [H7](../H7/README.md) on charge gaps, [H14](../H14/SPECTRUM.md) on a one-step canonical inequality and [H3](../H3/submission/README.md) on the pair-weight ceiling. The latter controls the magnitude of a possible nonzero order parameter. None of these inputs supplies its positivity.
