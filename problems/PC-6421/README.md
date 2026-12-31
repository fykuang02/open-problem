# A volume-uniform Carnot gap with an unbounded local density contact

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-6421](https://openrsi.foundation/openrsi-physics/commons/p/PC-006421/). Related threads include [#9364](https://github.com/OpenRSI-Foundation/physics-commons/issues/9364).

Use the initially uncorrelated cycle of [the engine paper](https://arxiv.org/abs/1701.01914) and the canonical one-dimensional cold gas of [Qian, #9364](https://github.com/QingyunQian/OpenProblemHunter/blob/ff6d17481787c40fb079f9d60aa0c799f2d2c291/problems/PC-006421-solution/proof.md). On a periodic interval of large integer length $L$ take $N$ spinless fermions at bounded density, with Hamiltonian $\sum_i-\partial_i^2+\sum_{i<j}v(x_i-x_j)$ for any fixed smooth even nonnegative finite-range pair potential, periodically extended. Fix positive temperatures. In the interaction picture of the non-cold systems allow
$$
 V(t)=\sum_{\alpha=1}^m D_\alpha(t)\otimes d\Gamma(f_\alpha),
 \qquad d\Gamma(f)=\sum_{i=1}^N f(x_i),
$$
with real smooth multiplication functions in a fixed interval, and uniformly bounded, self-adjoint, piecewise norm-continuous coefficients on the spectators, vanishing at the endpoints. No uniform bound on $\|V\|$ is assumed. In particular $\|d\Gamma(f)\|$ can grow linearly in $N$ even for strictly local $f$, by putting orthogonal wave packets near its maximum. This coupling is not covered by the finite bounded field polynomials of #9364.

**Bound.** For each fixed integer $p\ge1$ and all integers $R\ge R_0$,
$$
 \eta_C-\eta\ge\frac{T_c}{2Q_h}
 \frac{[Q_c-C_p(1+\tau)e^{C_p\tau} R^{-p}]_+^2}{C^2 R^{5/2}}. \tag{1}
$$
Constants may depend on the gas, density bound, cold temperature and contact data, independently of $N,L$ and otherwise of the drive. The hot side is required to have the finite heats and entropies of the cycle. Choosing $R$ to make the error at most $Q_c/2$ gives a positive gap. At fixed $\tau$ and small $Q_c$ the lower bound on $Q_h(\eta_C-\eta)$ has power $2+5/(2p)$, arbitrarily close to two. The constants are not uniform in $p$.

## 1. Weighted forms under a density contact

I use the canonical moment estimate (2) and localized energy expansion in §§2–4 of #9364, as well as [Lemm, Lu and Singh, Propositions 2.6, 2.8 and Lemma 6.8](https://arxiv.org/pdf/2611.11655). The latter estimates concern the isolated gas. Here is the extra propagation argument needed for the driven gas.

Write $\sum_j\chi_j^2=1$ for their smooth cell partition with supports of radius one. The isometry $\mathcal L_1 u=(\chi_j u)_j$ takes values in the direct sum of periodic cells of length four. Put $\mathcal L=\Gamma(\mathcal L_1)$ and $b_{jk}=a(\chi_j e_{jk})$ with $e_{jk}$ normalized cell Fourier functions, $\lambda_k=(\pi k/2)^2$. Their one-body weight and its lift have the form
$$
 w_{jk}=\frac{(1+\lambda_k)^{s+1}}{1+d(j,l)^2+\lambda_k},
 \quad K_{s,l}=\mathcal L_1^* w\mathcal L_1,\quad A_{s,l}=d\Gamma(K_{s,l})
$$
with periodic distance and positive integer $s$. Initially $\sup_l\langle A_{s,l}\rangle\le C_s$ by #9364, using the canonical momentum bound at order $s+1$ and translation invariance. Free cold propagation increases each form by at most $e^{C_s|t|}$ by Proposition 2.6.

For each contact $f$, choose smooth real $f_j$ on the larger cell agreeing with $f$ on the support of $\chi_j$ and zero near the rim, with uniform derivative bounds and vanishing outside the finitely many relevant cells. Then $\mathcal L_1 f=(\oplus f_j)\mathcal L_1$. Uniformly in $j,l$ one has
$$
 \sqrt{w_{jk}/w_{jk'}}\le C_s(1+|k-k'|)^{s+2}.
$$
This follows by comparing numerator and denominator separately. Rapid Fourier decay and the Schur test show multiplication by $f_j$ is bounded in the weighted norm. Consequently
$$
 |\langle u,i[f,K_{s,l}]u\rangle|
 \le C_s\langle u,K_{s,l}u\rangle
$$
by Cauchy–Schwarz on the enlarged cells. Second quantization preserves both signed form inequalities. Tensoring each commutator with $D_\alpha(t)$ costs only its operator norm, by the spectral theorem. Thus on the fixed sector the contact-alone evolution has the same exponential form bound, by differentiation and Gronwall. The calculation is valid first on smooth vectors since the fixed-sector contact is bounded on the Sobolev form domain (uniformity of that separate boundedness is unnecessary).

Alternating isolated and contact evolutions gives for all $0\le t\le\tau$
$$
 1+\sup_l\operatorname{Tr}\rho(t) A_{s,l}\le C_s e^{C_s\tau}. \tag{2}
$$
Indeed on each fixed sector the bounded perturbation product formula for step drives and norm approximation in integrated time give strong convergence, and lower semicontinuity passes the form bound. The cost multiplies over time intervals whose lengths sum to $\tau$ for each evolution. No factor exponential in $N$ enters.

There is also a second moment bound $\|V(t)\rho(t)^{1/2}\|_2\le C e^{C\tau}$, with Hilbert–Schmidt norm. In position space the squared contact is bounded in form by a constant times the squared count in a fixed interval. By the one-dimensional exclusion estimate (3) in #9364 at derivative order one this count squared is bounded by a constant times one plus the kinetic form on the interval. In detail, for count $n$ the local kinetic lower bound is $cn^3-Cn$ by Neumann levels and antisymmetry. Sum sectors and use $n^2\le C'(1+cn^3-Cn)$ for large $n$, absorbing bounded $n$ separately. The local kinetic form is controlled by finitely many $A_{1,l}$ since the sum of squared gradients of $\chi_j u$ dominates the squared gradient of $u$ pointwise and $w_{lk}=1+\lambda_k$ for $j=l$. This proves the claimed bound.

## 2. Localize the distant observable

Use the cold cell energies $h_j$ of #9364, §4. The kinetic term is the cell Fourier energy with the partition gradient correction subtracted. The pair term is split by $\chi_j^2(x)\chi_i^2(y)$ and summed over finitely many nearby $i$. This gives $H=\sum h_j$. Let $h_{j,m}$ retain Fourier indices of modulus at most $m\ge1$. These are self-adjoint sums of monomials of degree two or four in the $b$ fields and their adjoints with absolute coefficient sum at most $C m^4$. The kinetic sum costs $O(m^3)$ and each remaining coefficient is bounded. In particular $\|h_{j,m}\|\le C m^4$.

For any fixed $q\ge1$, at both endpoints,
$$
 |\langle h_j-h_{j,m}\rangle|\le C_q e^{C_q\tau}m^{-q}. \tag{3}
$$
Indeed (2) gives occupation at most $C_s e^{C_s\tau}(1+k^2)^{-s}$. In a quartic expectation apply Cauchy–Schwarz to the two annihilation pairs, bounding each pair norm by the smaller of its two individual occupation square roots by anticommutation. Thus each index provides an occupation to power $1/4$. One large index supplies a summable tail of order $m^{1-s/2}$, and the other sums are bounded for $s>2$. The quadratic terms, including the diagonal kinetic cost, obey (3) as well with $s=2q+6$.

For $d_j$ the distance from the contact center, sufficiently large, Prop. 2.8 implies for any fixed integer $k\ge1$, $s=2k+4$,
$$
 |\Delta\langle h_{j,m}\rangle|
 \le C_k\tau e^{C_k\tau}m^{4+4s}(1+d_j)^{-k}. \tag{4}
$$
To see the point of the localization choice, let $\alpha$ be isolated cold evolution. The increment from the initial equilibrium value is the integral of $i\langle[V(t),\alpha_{\tau-t}(h_{j,m})]\rangle_{\rho(t)}$ by Duhamel. Apply Prop. 2.8 to the **cell fields** at radius $\lfloor d_j/3\rfloor\le L/4$. All their centers are within a fixed distance of $j$. For an individual field the Sobolev norm cost is at most $C_s m^s$. For products telescope with approximants to the left of the defect and freely evolved original fields to the right. Each right field has form norm at most $C_s m^s e^{C_s\tau}$ for $1+A_{s,l}$ by Lemma 6.8 and Prop. 2.6 applied on both sides. The left approximants have ordinary norm at most one. Prop. 2.8 applies also to the unnormalized state with the right factors inserted by homogeneity and reduction to the cold gas. Together with (2) and the coefficient sum this gives a localized self-adjoint even polynomial in approximants $O$ satisfying
$$
 \|(\mathcal L\alpha_{\tau-t}(h_{j,m})-O\mathcal L)\rho(t)^{1/2}\|_2
 \le C_k e^{C_k\tau}m^{4+4s}(1+d_j)^{-k}.
$$
For adjoints use the same local cutoff evolution as in (6.47) of the cited paper. One can equally symmetrize after estimating the adjoint defect. For sufficiently large distance the enlarged cell support avoids the contact cells.

Under $\mathcal L$ the contact intertwines **exactly** with $\widetilde V$ using $d\Gamma(\oplus f_j)$ in place of each $d\Gamma(f)$. These operators commute with $O$ by disjoint support, including in the sense of the unitary group of each density, so no domain condition on the approximate cell fields is needed beyond this commutation. The approximant contributions cancel in the commutator expectation. Bound the remaining two terms by twice the defect norm times $\|V(t)\rho(t)^{1/2}\|_2$, using the bra or ket respectively. This proves (4). Placing the defect on the density itself would require an approximation for an unbounded field sum.

## 3. All fixed powers

Choose $k=2p+6$, $q=16(p+2)$ and $m=\lceil(1+d_j)^{1/16}\rceil$ in the exterior. The net power of distance in (4) is $-k+(4+4s)/16=-p-7/4$. Equation (3) costs power $-p-2$. Thus summing absolute errors over $d_j>R$ costs at most $C_p(1+\tau)e^{C_p\tau}R^{-p}$. In the interior choose the common cutoff $\lceil R^{1/16}\rceil$. The sum $K_R$ of truncated interior cell energies has norm at most $C R^{5/4}$ and the total interior truncation error is $O_p(e^{C_p\tau} R^{-p-1})$. These bounds remain true when the interior covers the box.

Finally the initial product, return of working entropy, and Gibbs identities imply
$$
 (\eta_C-\eta)Q_h/T_c=\beta_c Q_c-\beta_h Q_h
 \ge D(\rho'_c\|\rho_c)\ge \tfrac12\|\rho'_c-\rho_c\|_1^2
$$
with natural logarithms. The omitted terms are hot relative entropy and final total mutual information. Number conservation keeps the cold state in its canonical sector. Trace duality with $K_R$ proves (1). This argument does not extend the isolated one-dimensional locality theorem to higher dimensions.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
