# A translation-invariant finite-range dimer interaction with unchanged surface tension and height limit

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-12296](https://openrsi.foundation/openrsi-physics/commons/p/PC-012296/). Related threads include [#4672](https://github.com/OpenRSI-Foundation/physics-commons/issues/4672).

**Partial theorem.** For any positive weights on the four directions out of a black vertex, the following family of interactions preserves the free surface tension at **every** slope, the exact mean height on every compatible finite domain, and the scaling limit of all centered smooth area pairings whenever the free model has one. In particular this gives a finite-domain example with Dirichlet Hessian covariance at a liquid slope. No checkerboard of preferred interaction sites is needed. Conditional orientation correlations along a row of activated sites are nonzero at arbitrary separations on that row.

This is a specially normalized class. I make no assertion for arbitrary potentials. It differs from the selected checkerboard plaquette weights discussed on the card. #4672 concerns the Ashkin–Teller reference. The proof uses neither that input nor a six-vertex correspondence.

## 1. A flippable plaquette with a local guard

Use lattice units. At every lattice vertex $z$, consider the block of four vertices $z+\{0,1\}^2$ and eight similar blocks with origins $z+2(i,j)$ for $i,j\in\{-1,0,1\}$ other than $(0,0)$. Mark $z$ when

* the entire $6\times6$ patch is present, with the central face interior and unrestricted,
* each block is tiled internally,
* the two surrounding blocks indexed by $(1,0),(1,1)$ are vertical, and the other six surrounding blocks horizontal.

Here a block is horizontal when the two chosen dimers point horizontally. We use ordinary finite domains with prescribed outer data, including only patches completely in the unconstrained region. Boundary restrictions on which patches geometrically fit are deterministic. No extra boundary energy is needed.

**Guard fact.** The eight prescribed blocks alone exclude another prescribed guard displaced by any nonzero $d$ with $\|d\|_\infty\le3$. A short exhaustive proof uses the mate displacement function $g$ on the 32 prescribed sites. On a horizontal block it is $(1-2i',0)$ for local coordinates $(i',j')\in\{0,1\}^2$ and on a vertical block it is $(0,1-2j')$. Compute
$$
 B(d)=\sum_{v\in\operatorname{dom}g,\ v-d\in\operatorname{dom}g}
  1_{\{g(v)\ne g(v-d)\}} .
$$
For each of the 48 shifts the sum is positive, as evaluated by the two nested loops in the accompanying exact check. Such a vertex cannot have the two required mates. Consequently flipping the center of a marked block leaves the full set of marks unchanged. Nearby candidates are excluded by the unchanged guard, and at larger distances their patches avoid the center.

Write $p=w_Ew_W/(w_Ew_W+w_Nw_S)$, $v=p(1-p)$ and $X_z=1_{\{\mathrm{horizontal}\}}-p$ on a marked center. Freeze the set of marks and all edges outside their centers. By the guard fact **all** center orientations can be chosen independently without changing this information. The conditional free law is a product with means $E X_z=0$ and variances $v$. A flip changes only a single face height by one in absolute value. It preserves every winding sector on a sufficiently large torus.

## 2. Local interaction and exact disintegration

For each pair of marked sites $z,z+(6,0)$ multiply the free weight by
$$
                        1+\rho X_z X_{z+(6,0)},\qquad |\rho|<1.
$$
Equivalently add its negative logarithm to the Hamiltonian, zero if either mark is absent. The potential has fixed finite support, is uniformly small as $\rho\to0$, and is translated over *all* lattice sites. Arbitrarily long rows of marks can occur by tiling consecutive disjoint patches and completing with horizontal dimers, for example on a compatible rectangular torus.

In a bounded planar domain with open ends the resulting conditional graph is a disjoint union of paths. Integrating one leaf removes its factor with expectation one. Thus the partition function and the entire frozen marginal are exactly unchanged. Root each path at one end. The center sequence has stationary transition probabilities
$$
                  K(x,y)=\pi(y)(1+\rho xy),
$$
where $\pi$ puts masses $p,1-p$ at $1-p,-p$. Its one-site laws are unchanged and $E[X_{i+k}\mid X_i]=(\rho v)^k X_i$. This is a genuine interaction for $\rho\ne0$, since conditioning outside disjoint flippable centers in a product of single-edge weights always gives independence. The new conditional covariance at graph distance $k$ is $v(\rho v)^k$. In particular the example modifies microscopic joint distributions while preserving even single-edge marginals.

On an $L\times L$ torus, $6\mid L$, each closed chain has length $L/6$. Its normalization factor is $\operatorname{tr}(K^{L/6})=1+(\rho v)^{L/6}$ by the two eigenvalues. There are at most $6L$ cycles. In **every nonempty winding sector** the absolute log partition ratio is bounded by $12L|\rho v|^{L/6}$ for large $L$. More generally the orbit length is $L/\gcd(6,L)$ on any large even torus and the same bound applies. The free energy per area at fixed slope is therefore identical to its free value. This gives equality of the two surface tensions with the same normalization, and of their Hessians wherever defined.

## 3. Height fluctuations and an explicit GFF instance

Conditionally on the common frozen data sample the two orientation laws independently. Only the center faces differ, where the height difference equals a deterministic sign times the difference of the horizontal indicators. This proves equality of means, including the mean profile before scaling. For a bounded test $f$ the pairing difference has conditional mean zero and conditional variance at most
$$
 a^4\|f\|_\infty^2\,(\#\text{marks})\,v
       \left(2+2\sum_{k\ge1}|\rho v|^k\right)=O(a^2)
$$
in a fixed bounded window. This yields joint transfer for every finite list, and transfers second moments whenever these converge. The same variance bound with the squared weights summed works for Fourier tests on a surrounding box. Summing in a negative Sobolev norm of order below $-1$ gives a mean-square vanishing distributional error there. This comparison does not require a constant liquid profile.

For a concrete instance take uniform bond weights and the smooth Jordan domains with Temperleyan approximations of [Kenyon, Theorem 1.1](https://arxiv.org/pdf/math-ph/0002027). The matching graph has the domino squares as vertices. The anchored height convention in that theorem is four times the present height up to sign and additive constant, by comparing increments on occupied and empty bonds. The boundary height is macroscopically flat (use the standard Temperleyan approximants with bounded boundary data). The zero slope is liquid, and the constant continuum height minimizes the surface tension by convexity. Kenyon’s Remark 1 after Theorem 1.1 recalls the free convergence of the *unscaled* interior mean to a finite harmonic function of the turning data with the conventional basepoint. Multiplication by $a$ thus gives the constant zero macroscopic mean with that normalization. The centered limit by the theorem is $1/\sqrt\pi$ times the Dirichlet GFF with inverse negative Laplacian covariance.

At zero slope the surface tension Hessian in the question's units is $\pi I$. Indeed [Kenyon–Okounkov–Sheffield, Theorem 5.5](https://arxiv.org/pdf/math-ph/0311005) gives determinant $\pi^2$ in fundamental-period slope coordinates. If $B$ has the two period vectors as columns, passage to unit area gives the transformation $B(D^2\sigma_{\rm cell}) B^\top/|\det B|$ since height periods are $B^\top\nabla H$ up to the fixed reference offset. This preserves the determinant. Fourfold symmetry forces a scalar and convexity takes the positive root. In the primitive diagonal cell the uniform square characteristic polynomial has two transverse torus zeros (equivalently $\cos p+i\cos q=0$ modulo the parity identification), giving an interior liquid point. Thus the transferred covariance is exactly the inverse of the specified Dirichlet Hessian operator.

No general result on the free finite-domain mean or GFF at variable slope is inferred from this example. Such a result, if available with matching assumptions, transfers to this interaction without a further small-mesh approximation to the surface tension.

## Reproduction

Use Python 3 with the standard library. In this directory run `python -B -X utf8 check.py`. See the [check](check.py), [recorded output](check_output.txt) and [redacted research summary](log.md). This tests selected steps only.
