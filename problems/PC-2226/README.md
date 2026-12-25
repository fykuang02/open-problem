# PC-2226 | A clean-chain obstruction from a translated defect multiplet

Partial result for [Physics Commons PC-2226](https://openrsi.foundation/openrsi-physics/commons/p/PC-002226/). I show an instability of the full-spectrum localized-integral description in infinite volume. For the class specified below a generic perturbation of a **fixed finite range** destroys any common bound on the localization of complete changes of basis as the perturbation goes to zero. The proof allows entirely different diagonalizing bases after perturbation. It needs neither a many-body level-spacing hypothesis nor a spectral gap around the defect energy.

## Assumptions and theorem

Use a spin chain on $\mathbb Z$ of on-site dimension $d\ge2$, with the norm closure of the finite matrix algebras as observable algebra. A localized change of basis is a star automorphism $\alpha$ such that images and inverse images of every one-site norm-one observable can be approximated within $C e^{-r/\xi}$ in norm on the interval of radius $r$ about the site. Arbitrary finite-depth circuits qualify. We use the same definition for any spatial translate.

Suppose a translation-invariant finite-range Hamiltonian $H$ has a translation-covariant localized change of basis $\alpha$ taking a diagonal interaction $D$ to $H$, in the sense of the commutator derivations. We use $\alpha$ to take product-basis operators to physical operators. The diagonal terms of $D$ are translation invariant, of finite range or exponentially summable in diameter. For example it suffices that $\sum_{X\ni0} e^{c\,{\rm diam}(X)}\|D_X\|<\infty$ for some $c>0$.

Fix a product background with the same label $0$ everywhere and measure energy differences relative to that background. On configurations differing from it on a finite set, all differences are well-defined absolutely convergent sums. Assume

* The configurations obtained by replacing one $0$ by the label $1$ have a common energy difference $e_*$.
* Among all finite modifications, these are the **only** configurations with difference $e_*$.

The second condition concerns exact equality only. It can hold even at an interior energy density with accumulation of other excitation energies at $e_*$.

Take a Hermitian matrix $v$ on $[-r,r]$ and perturb by $V=\sum_j T^j v$, with $T$ translation. For every sufficiently large fixed $r$, outside a proper real linear subspace of these matrices the following holds.

**Theorem.** For any fixed $C,\xi<\infty$, every sufficiently small $0<|\lambda|$ precludes a localized change of basis with those constants whose one-site diagonal projectors are all mapped to conserved observables of $H+\lambda V$. The proposed changes of basis may break translation covariance and may be discontinuous in $\lambda$.

In particular even a sequence of arbitrarily small nonzero couplings with a common localization bound is excluded. One can take the exceptional directions to be the kernel of a single hopping matrix element.

## 1. The first-order operator on the infinite translated orbit

Work in the product representation with orthonormal basis all finite modifications of the reference word. Let $P$ project onto the closed span of the one-defect words $|j\rangle$, canonically $\ell^2(\mathbb Z)$. The unperturbed commutator has matrix elements
$$
 [D,Q]_{xy}=(E_x-E_y)Q_{xy}
$$
for exponentially localized $Q$, by absolute convergence. Thus if $Q$ commutes with $D$ it reduces $P$. No isolated spectral projection obtained by a contour integral is needed.

Put $w=\alpha^{-1}(v)$ and write $\omega_0$ for the background product state. The compression
$$
 B=\sum_{j\in\mathbb Z}P\big(T^jw-\omega_0(w)\big)P
$$
converges strongly on the defect space along symmetric partial sums. It is a bounded translation-invariant convolution with exponentially decaying coefficients. Indeed $w$ is a sum of interval terms $w_s$ of radii $s\ge r$ with exponentially small norms after the initial radius. To obtain these terms, expand the fixed finite matrix in one-site matrix units, approximate the factors and telescope successive interval approximations. One can use normalized partial trace onto each interval for the approximations, losing a factor of at most two. For a single interval term the centered compression is supported on defect positions in that interval. The sum over any subset of translations has norm at most $2(2s+1)\|w_s\|$, by summing the squared interval restrictions of the input and output in the bilinear form. Each fixed-radius sum converges on finitely supported inputs and hence strongly. The tail of the radius sum converges uniformly in norm. The hopping at separation $k$ requires $2s\ge|k|$, proving the decay.

The functional $v\mapsto\langle1|B|0\rangle$ (here $|0\rangle$ is the defect **at site zero**) is nonzero for all sufficiently large ranges. In product coordinates take $w^*$ equal to $|10\rangle\langle01|+|01\rangle\langle10|$ on two adjacent sites. Its hopping is one. The physical image $\alpha(w^*)$ can be truncated to finite intervals, and after applying $\alpha^{-1}$ their compressions converge to this hopping. To detail the locality estimate for this last step, the image of an interval observable $A$ of radius $s$ under either change of basis has error at most
$$
 C'\|A\| e^{-d'/\xi}
$$
on enlarging the interval by $d'$ in one dimension. Its commutator with any unitary on one exterior site is bounded by twice $\|A\|$ times the error in pulling back that unitary away from the interval. Average over such unitaries successively on the exterior and sum the geometric tails on both sides. Thus the exponentially small outer shells of $\alpha(w^*)$ of radius $s$ contribute at most $O((s+1)e^{-c's})$ to the compression after pulling back, by the preceding bound on sums of translated intervals. This proves the approximation claim with range fixed before taking $\lambda\to0$.

For a direction outside the kernel, $B$ has no eigenvectors. Its Fourier multiplier is a nonconstant real analytic function on the circle, so every level set has measure zero.

## 2. Compactness and the obstruction to a complete set

Suppose to the contrary that there is a sequence $\lambda_n\to0$, $\lambda_n\ne0$, with changes $\beta_n$ obeying the same bounds. On a countable set of one-site matrix units, images and inverse images are precompact in norm by the uniform tails and finite-dimensional local compactness. Pass to a common diagonal subsequence. Its limits extend multiplicatively and isometrically from local operators to the whole algebra. They are inverses by pointwise norm convergence and isometry, so the limit is again an automorphism $\beta$.

For each one-site diagonal rank-one projector $p$ in the product basis put $Q_n=\alpha^{-1}\beta_n(p)$ and $Q=\alpha^{-1}\beta(p)$. They have common exponential tails, by first localizing to half a target radius and then using the interval estimate in Section 1. The conservation equation in product coordinates reads
$$
 [D,Q_n]+\lambda_n\sum_j[T^jw,Q_n]=0 .
$$
Both commutators converge in norm to their counterparts for $Q$. For the second, truncate $Q_n$ and $T^jw$ to disjoint intervals of radii a third of their separation to bound each distant commutator by a common exponential. For the first, telescope the shells of $Q_n$ and use the bound $C(s+1)\|A\|$ on the commutator of $D$ with an interval observable $A$ of radius $s$, following by summing the interaction norms meeting the interval. Truncated shells converge by normalized partial trace. These bounds also justify the change of coordinates for the derivations.

Consequently $[D,Q]=0$, and $Q$ reduces $P$. Moreover $P[D,Q_n]P=0$ **exactly** for every $n$. Divide the compressed conservation equation by $\lambda_n$ before taking the limit. We obtain
$$
 0=P\sum_j[T^jw,Q]P=[B,PQP]
$$
on the defect space, by the strong convergence in Section 1 and reduction of $P$.

Now $PQP-\omega_0(Q)P$ is compact, since for every finite interval approximation the corresponding centered compression is finite rank. A nonzero self-adjoint compact operator commuting with $B$ would have a nonzero finite-dimensional invariant eigenspace, which would give an eigenvector of $B$. Thus $PQP$ is scalar. Since it is the restriction of a projection to a reducing space this scalar is zero or one.

Apply this to **every** one-site diagonal projector along the same subsequence. All defect words then have exactly the same definite labels for the new diagonal basis. In particular all of their vector states agree on the image of the local algebra under $\alpha^{-1}\beta$. Indeed each finite tensor product of diagonal matrix units has the prescribed expectation, and an off-diagonal matrix unit has zero expectation by its incompatible initial and final labels. This image is norm dense beyond finite supports, by surjectivity. The original one-site label test distinguishes two defect words, a contradiction.

## 3. An interacting example and the scope of the instability

For three on-site labels $0,1,2$ let $n_j^a$ denote their diagonal projectors and put
$$
 D=\sum_j\left(n_j^1-\sqrt2 n_j^2+\sqrt3\,n_j^1 n_{j+1}^1\right).
$$
An excitation energy of exactly one requires one site of label 1 and none of label 2 by rational independence of $1,\sqrt2,\sqrt3$. The background has energy density zero, between the all-1 and all-2 densities. Configurations with increasingly many separated defects can nevertheless approximate energy difference one by irrational rotation of the multiples of $\sqrt2$ modulo one. For a finite-range non-diagonal example dress by the commuting layers of $\exp(i\theta X_j X_{j+1})$, where $X$ exchanges 0 and 1 and annihilates 2. The product is translation covariant and can be applied in two layers on the line. The theorem permits perturbations coupling **all** labels. The model illustrates the failure of uniform stability and is not itself proposed as a stable localized phase.

[Huang and Harrow](https://arxiv.org/pdf/1907.13392) give instability results using finite-volume spectral nondegeneracy conditions. The obstruction here uses an exact degeneracy on an infinite translated orbit at the unperturbed point and does not assume nondegenerate perturbed levels or gaps. The [quantum East example](https://arxiv.org/abs/1910.06616), [finite-size constraints](https://arxiv.org/abs/1501.00477) and [thermalization review](https://arxiv.org/abs/1712.08790) illustrate the wider distinction between atypical states, long transients and stable ergodicity breaking.

The criterion is stronger than persistent memory for typical states. It requires a complete full-spectrum change of basis, a covariant unperturbed description and common bounds along the approach to zero perturbation. The single-defect representation alone does not establish transport or thermalization in a typical finite-energy-density state. The general question about such states remains open.

Run `python -I -B check.py` with NumPy. It enumerates the exact defect counts and checks the translation-invariant compression of a finite-range physical exchange after dressing. [Output](output.txt) tests the example only.
