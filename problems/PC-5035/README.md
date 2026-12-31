# Long sign strings as local readouts at a volume-law revival in a static two-orbital chain

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-5035](https://openrsi.foundation/openrsi-physics/commons/p/PC-005035/). Related discussions include [#317](https://github.com/OpenRSI-Foundation/physics-commons/issues/317) · [#4110](https://github.com/OpenRSI-Foundation/physics-commons/issues/4110).

This addresses the physical ensemble, signal size, preparation and readout parts. The dynamics is **forward evolution by a static nearest-neighbour Hamiltonian**. The ensemble has a simple full-information classical description. I give an access-limited obstruction and make no claim of a computational advantage.

The card describes an earlier commuting spin-one ensemble by Denis Titov (#317). The related result #4110 on PC-5034 treats time-dependent random circuits. My construction uses neither result. The underlying transfer mechanism is the mirror-pair deformation of [Exact Fractional Revival in Spin Chains](https://arxiv.org/abs/1506.08434), also discussed in [Quantum spin chains with fractional revival](https://arxiv.org/abs/1507.05919). I use it to generate many **independent** disorder-dependent readouts carried by nested strings, with a quantitative stability margin.

## Two orbitals and a static quench

Take $n=2m$ sites with two fermion orbitals $a,b$ each, written in site order. Set $\bar j=n+1-j$. Start from the product state with a single particle in $(a+b)/\sqrt2$ on each site $j\le m$, and vacuum on the right. Let $h$ be the real tridiagonal hopping matrix with zero diagonal and
$$
 h_{j,j+1}=\sqrt{j(n-j)}/n .
$$
Use coordinates ordered by mirror pairs $(j,\bar j)$, $1\le j\le m$. All nearest-pair links are scalar identities in each two-dimensional block. The last diagonal block is $X/2$, where $X$ exchanges the two members. Replace this block by $(X+Z)/(2\sqrt2)$, with $Z=\mathrm{diag}(1,-1)$, to obtain $h'$. This only changes the two central sites.

For each orbital $\alpha$ multiply every bond hopping by an independent sign $\sigma_{\alpha,j}$, uniform on $\{\pm1\}$. Call the resulting matrices $h_\alpha$. Set
$$
 D=\prod_j(-1)^{n_{j,a}n_{j,b}},\qquad
 H=D\,d\Gamma(h_a\oplus h_b)\,D^* ,
$$
where $d\Gamma$ denotes number-conserving second quantization. Each local hopping of $a$ is multiplied by $(1-2n_{j,b})(1-2n_{j+1,b})$ and conversely for $b$. Thus there are correlated hoppings and adjacent noncommuting terms of bounded strength, with no long string in the Hamiltonian. In a qubit representation the site-ordered Jordan–Wigner strings of such terms stay inside two sites. This particular interaction is removable by an onsite unitary. $D$ fixes the initial state and commutes with
$$
 O_k=a_k^\dagger b_k+b_k^\dagger a_k ,
$$
a fixed operator of norm one, with orbital labels also denoting annihilation operators.

## Full output law of the residuals

At time $T=\pi n/2$, measure the expectation of $O_{\bar j}$. For every sample,
$$
 r_j=\langle O_{\bar j}\rangle_T
 =\tfrac12\prod_{e=j}^{n-j}\sigma_{a,e}\sigma_{b,e},\qquad j=1,\dots,m. \tag{1}
$$
In particular the ensemble reference prediction is zero. The entropy across the middle bond is $m\log 2$ for **every** sample.

To prove this, on the symmetric subspace of $n-1$ auxiliary spins the matrix of $\sum_i X_i/n$ in the normalized weight basis is $h$ by counting adjacent weights. At $T$ the spins all flip, so $e^{-iTh}$ is mirror exchange times $(-i)^{n-1}$. Conjugate simultaneously in all mirror pairs by the same real orthogonal matrix carrying $X$ to $(X+Z)/\sqrt2$. Since the inter-pair links do not change, this gives the same conjugation at time $T$ for $h'$. The signed matrices are diagonal conjugates by the successive prefix products of each leg's signs. The transfer amplitude from $j$ to $\bar j$ is therefore the common phase times $2^{-1/2}\prod_{e=j}^{n-j}\sigma_{\alpha,e}$. The stay amplitude has the common phase times $2^{-1/2}$ on the left. The occupied one-particle wave functions have disjoint pair supports. Each is an equal split between its original orbital superposition on the left and one sign-adjusted normalized superposition on the right. This proves (1). Expanding the Slater determinant by the subsets transferred yields $2^m$ equal Schmidt coefficients in modulus because the states on both sides for distinct subsets are orthogonal. Signs from fermionic reordering do not affect this claim. $D$ splits across the cut and preserves the entropy.

The products in (1) form independent fair signs after removing the factor $1/2$. In fact the ratios of successive products use two fresh outer bonds, and the innermost product uses only the central bond. These $m$ ratios including the final product determine the $m$ signs bijectively. Two independent samples therefore differ by one on the end observable with probability $1/2$. This is genuine long-distance dependence on the disorder. Conditional on any transcript of adaptively inspected bond signs that omits even one sign along the two end-to-end paths, the end residual is still a fair $\pm1/2$. The transcript leaves each uninspected sign independent and uniform even after conditioning on the inspection choices and independent coins. No prediction from that transcript alone succeeds with probability above $1/2$ at absolute error strictly below $1/2$.

For the intensive observable $m^{-1}\sum_{j=1}^m O_{\bar j}$, two residuals differ by at least $1/(2\sqrt m)$ with probability at least $1/12$. Indeed the difference has variance $1/(2m)$ and fourth moment at most three times the squared variance by independence of the $2m$ fair signs. Apply the second-moment lower bound to the square at half its mean. The reference here and for (1) is the ensemble average of the expectation, not a single-shot readout.

## Stability and measurement

Suppose each perturbed leg remains quadratic before dressing and its Hermitian one-particle matrix differs in operator norm by at most $\epsilon/T$. By the integrated propagator identity the unitary changes in norm by at most $\epsilon$, so the occupied one-particle projection changes by at most $2\epsilon$. This holds also for arbitrary cross-leg perturbations of the combined one-particle matrix of the same norm. Thus every onsite exchange expectation changes by at most $4\epsilon$ by trace duality. In particular with $\epsilon\le1/32$ the two independent end readings differ by at least $3/4$ whenever the original signs are opposite. Subtraction of a common perturbed ensemble reference leaves pairwise differences unchanged. A bond-wise one-particle error of order $1/n$ with a sufficiently small coefficient suffices by the finite row sums.

For the entropy, compress the perturbed projection to the left. At least $m$ eigenvalues lie in $[1/2-2\epsilon,1/2+2\epsilon]$ by the eigenvalue perturbation bound. Diagonalizing the left Gram matrix of occupied vectors rotates these vectors to have mutually orthogonal left parts and mutually orthogonal right parts. The same subset expansion then gives a sum of binary entropies of these eigenvalues, including zero contributions for eigenvalues zero or one. Hence the entropy stays at least $m h(1/2-2\epsilon)$, with $h$ binary entropy in nats.

Preparation takes polynomially many operations. For example implement the one-particle rotation by triangular elimination using adjacent two-mode rotations and phase gates, whose second quantizations act on adjacent modes in site order. At the ideal revival one may directly implement the mirror-pair blocks by fermionic swaps and rotations, followed by onsite $D$. The onsite exchanges are read by a balanced orbital rotation and occupation differences. Bounded outcomes require $O(\delta^{-2})$ preparations for constant confidence at additive accuracy $\delta$. Taking a small constant for the end and a small constant times $m^{-1/2}$ for the average resolves the indicated scales. With access to all signs a classical computation of (1) is also immediate. The construction separates nonconcentration, sensitivity to distant unobserved couplings and entanglement from the still missing computational requirement.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [program](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). Only the specified steps are tested.
