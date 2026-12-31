# Accessing a relevant charge density through finite-range spin perturbations

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-7289](https://openrsi.foundation/openrsi-physics/commons/p/PC-007289/) · [Work log](log.md) · [Check](check.py) · [Output](check_output.txt)

Research note for expert review. OpenAI Codex assisted with the comparison, derivation, writing and checks.

A conditional obstruction for PC-7289 concerns a **charge density**, even when every visible charged scalar is irrelevant. The issue is whether a microscopic spin perturbation can reach this direction when there is no exact microscopic charge. I give a rank test using products of two separated local observables and one commutator with the unperturbed Hamiltonian. It requires a scaling assumption on these products and a regular fixed-point basin. Neither is guaranteed just by emergent supersymmetry.

## Setting and hypotheses

Take a translation-invariant finite-range bounded spin interaction $H$. Suppose its vacuum infrared theory is a unitary relativistic CFT in spacetime dimension $D\ge3$ with independent commuting continuous internal currents $J^a$, $1\le a\le m$, including an R current for the supersymmetry application. Use a positive definite current two-point matrix $G$ in a common charge normalization. The Hamiltonian problem has no restriction to fixed charge. Allow every fixed finite interaction range, with strength measured by the sum of local term norms incident at a site.

Assume the following.

1. There are bounded local complex probes $A_i$ with leading fields $b_i O_i$, $b_i\ne0$, where $O_i$ are unit-normalized scalar primaries of dimensions $\Delta_i$ and charge columns $q_i\in\mathbb R^m$. Work at zero lattice momentum or remove a known single momentum phase from the separated products. The currents are uniform.
2. The coefficients of the current primaries in separated probe products match the continuum OPE in the following two-scale sense. Project first at distances asymptotically large relative to a **fixed** separation $r$, then let $r$ grow. For
$$
 A_i^\dagger(0) A_i(\tau,r e_1)
$$
the current coefficients in this projection, multiplied by $r^{2\Delta_i-D+1}$ and expressed as functions of $t=\tau/r$, converge in value and first derivative at $t=0$ to those of $|b_i|^2 O_i^\dagger(0)O_i(t,e_1)$. The projection separates primaries from descendants. Only the equal-time jet is needed, with Euclidean derivative $[H,A_i]$. This is a matching hypothesis about matrix elements, with no need to construct imaginary-time evolution at macroscopic time on the infinite lattice. It is stronger than knowing the two-point exponent of $A_i$.
3. At $H$ the basin of the stated vacuum fixed point lies locally in a continuously differentiable critical surface whose defining scaling fields include the nonredundant uniform density sources. Their differentials on local Hamiltonian perturbations are the corresponding zero-momentum density coefficients, up to a fixed invertible change of coordinates. This is the usual regularity assumption behind linearized tuning arguments. In particular one cannot project away total charges or identify the vacuum problem with a finite-density one by a time-dependent rotation.

**Conclusion.** The number of independent microscopic tuning directions is at least $\operatorname{rank}[q_1,\dots,q_p]$. When these charges span the current space the perturbations reach a pure R direction in the current projection, even if there are also flavor currents. One visible charged scalar suffices for the one-current obstruction, with no upper bound on its dimension. No exact microscopic realization of the R generator is assumed.

## Proof

The conformal ingredient is the current Ward identity and the scalar-scalar-vector three-point structure (see [Simmons-Duffin](https://arxiv.org/abs/1602.07982) for conformal and OPE background). In conventions with the temporal component continued to the Hermitian density, the coefficient of that density at separation $(\tau,\mathbf x)$ is, up to a fixed nonzero real normalization,
$$
 (G^{-1}q_i)_a\,\tau(\tau^2+|\mathbf x|^2)^{(D-2-2\Delta_i)/2}.
$$
To see the charge factor, insert a current at $y$ with scalar insertions at $x,0$. The unique vector structure is proportional to
$$
 \frac{(y-x)_\mu/|y-x|^2-y_\mu/|y|^2}
 {|y-x|^{D-2}|y|^{D-2}|x|^{2\Delta_i-D+2}}.
$$
Flux through a small sphere about $x$ fixes the coefficient by $q_i$ times the scalar two-point normalization. Expanding at large $|y|$ gives the inversion tensor acting on $-x$ divided by $|y|^{2D-2}|x|^{2\Delta_i-D+2}$. Matching to the current two-point function gives the inverse matrix $G^{-1}$. Factors of $i$ from the Euclidean current convention cancel on conversion to the Hermitian charge generating $[Q_a,O_i]=q_{ia}O_i$.

The time component vanishes for a purely spatial split. Instead form the actual Hermitian spin density
$$
 B_{i,r}(x)=\tfrac12\big[
 A_i^\dagger(x)[H,A_i(x+r e_1)]
 -A_i(x)[H,A_i^\dagger(x+r e_1)]\big].
$$
Take $r$ large enough that the supports on opposite ends, including the interaction neighborhood, are disjoint. The second term with its minus sign is then the adjoint of the first. For nonzero single momentum use opposite compensating phases on these adjoint terms. Each commutator uses only finitely many interaction terms. The per-site strength of the translate sum is bounded independently of $r$ since its support is the union of two fixed-size patches, with only their distance varying.

Differentiating the displayed current coefficient at $\tau=0$ gives $r^{D-2-2\Delta_i}G^{-1}q_i$ times the common constant. Charge conjugation of the probe flips that sign, so the Hermitian combination retains the result. Here conjugation means taking the adjoint, without assuming a charge-conjugation symmetry of the model. By hypothesis 2 the density projection of the translate sum is therefore
$$
 r^{D-2-2\Delta_i}\left(c |b_i|^2 G^{-1} q_i+o(1)\right),\qquad c\ne0 .
$$
Choose a nonvanishing minor after dividing each column by its power of $r$. Continuity keeps it nonzero at all sufficiently large **finite** $r$. Fix one such range before sending the strength to zero. A tiny projection can affect crossover scales but cannot turn a nonzero differential into zero. The rank bound now follows from hypothesis 3 and the implicit function theorem on this finite-dimensional perturbation slice.

A conserved current has dimension $D-1$ since its integrated charge is dimensionless. A uniform Hamiltonian density source thus has scaling exponent one. An R charge with $[Q_R,\mathcal Q]\ne0$ shifts the energies connected by a supercharge $\mathcal Q$ unequally under a pure R chemical potential. A flavor charge acting trivially on supercharges does not have this last property. For superconformal current multiplets see [Córdova, Dumitrescu and Intriligator](https://arxiv.org/abs/1612.00809). The test is relevant to candidates with continuous R symmetry such as the class motivated by the [fractionalized critical point of Wu et al.](https://arxiv.org/abs/2510.07383). I have not verified the matching hypotheses in that model.

The conclusion excludes an open basin for the specified fixed point under the stated assumptions. It does not prove that a scalar mass is generated or exclude a flow to another supersymmetric theory. Cases with no continuous R symmetry, no visible charged probes, a fixed short microscopic range cutoff, or failure of the derivative matching require other arguments.

The check tests the Hermitian combination and its distinction from a total time derivative in a finite spin example, and the charge-rank calculation with mixed currents. It cannot test the scaling assumptions.

## Sources and reproduction

Run `python -B -X utf8 check.py` here with assertions enabled. Only the Python standard library is needed.
