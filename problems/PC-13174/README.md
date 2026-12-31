# An anisotropic multispin perturbation invisible to separated energies

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-13174](https://openrsi.foundation/openrsi-physics/commons/p/PC-013174/). Related threads include [#9413](https://github.com/OpenRSI-Foundation/physics-commons/issues/9413).

## Scope

This gives a special class with equal bare horizontal and vertical nearest couplings $J>0$ and a weak perturbation **breaking** the quarter turn but respecting both reflections. In every bounded simply connected $C^2$ Jordan domain with free boundary I obtain the proposed cumulant form with identity coordinate change. The normalization is the same for both bond directions in this example. I use fixed interior points with the floor convention of the following theorem.

Following the scope correction in #9413, I assume [OpenAI, September 2026 preprint, Theorem 1.1, pp. 2–3](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Conformal-universality-of-bulk-Ising-correlations-under-weak-interactions-September-23-2026/paper.pdf) ([text consulted](https://www.alphaxiv.org/abs/2612.openai-conformal-universality-of-bulk-ising-correlations-under-weak-interactions.pdf)) for a **different**, square-symmetric potential. This unrefereed theorem supplies its massless branch $\beta_c(g)$, energy multiplier $Z_\epsilon(g)$ and separated moment limits. The transfer below is an exact finite identity for all temperatures, independent of that input. I use criticality in the preprint's sense of a branch with nonzero power-law two-spin scaling. No assertion about a unique phase transition for signed interactions is needed.

## Two potentials

Use lattice coordinates. At each translate of $[-6,6]^2$ leave the four sites $(\pm3,0),(0,\pm3)$ unspecified, denoting their spins by $L,R,U,D$. Prescribe all other sites by the following pattern, allowing simultaneous reversal. The outer rim and the eight axial points of distances two and four from the center are plus, the remainder minus. Write $I$ for the match indicator, $P$ for the product of **all** spins on the rim of the larger square of radius seven. Use the local functions
$$
                    V_\pm=I P (LR\pm UD).
$$
The exponent of the Gibbs weight is $\beta J\sum_{e=ij}\sigma_i\sigma_j+\beta g\sum_z V_\pm(z)$ over translates. Here $g$ is fixed and sufficiently small. Both functions are finite even spin polynomials by expanding the pattern indicators. The product $P$ has 56 factors, disjoint from all other factors. Every monomial includes that entire outer rim, so distinct translates have different bounding boxes. $V_+$ is square symmetric, $V_-$ changes sign under a quarter turn. The latter interaction is genuinely anisotropic as a summed Hamiltonian. For example the monomial with just the rim and $L,R$ has nonzero coefficient from the constant term of $I$, and the rotated one has opposite coefficient.

The monomial retention convention matters. For all sufficiently small meshes, every translate contributes all its terms or none. If the radius-seven rim is completely inside the domain but a lattice site strictly inside the square is outside the open domain, that site lies within $O(a)$ of the wall. In the fixed tubular neighborhood choose an axial direction with outward signed-distance derivative at least $1/\sqrt2$. The derivative remains positive for the at most fourteen steps to the rim by uniform continuity, contradicting rim inclusion. Conversely every term needs the whole rim. This also covers a lattice site exactly on the wall.

## Conditional equality

Call a retained translate active when $I=1$. Two active centers must have sup distance greater than ten. For each nonzero displacement $(i,j)$ with $0\le i,j\le10$ the overlap of the **specified** sites contains both an agreeing and a disagreeing pair of prescriptions before reversal. This is a finite 120-case assertion verified by the integer enumeration in the accompanying check, ignoring the four holes of either template. Reflection covers all signs. Thus regardless of the values in the holes, the other template cannot match in either orientation.

Condition by recording the active centers and all spins except their holes. Changing any set of the omitted spins does not change this record. Indeed each active template stays active, and a template whose test could change would have center within nine of an active center. Moreover no active rim contains an active hole of another template, since $7+3=10$. The holes are mutually nonadjacent, and their four nearest neighbors have zero sum by construction. On each record the conditional weight is therefore a common exterior factor times a product over active centers of
$$
                     \exp(\beta g P (LR\pm UD)).
$$
For either sign the sum per center is $16\cosh^2(\beta g)$ and each individual hole is unbiased. Thus the partition functions and the laws of the records agree. The conditional law of $UD$ does change on an active record at $g\ne0$, by a sign in its mean $P\tanh(\beta g)$, so this equality has a genuine short-distance limit of applicability.

Take nearest-bond products with mutual distances greater than 20 in lattice units. At most one bond per active center can involve one of its holes. Every joint submoment involving an omitted spin vanishes conditionally. The remaining ones are functions of the record. Thus the entire vector of bond products has the same law, including after centering by the respective domain expectations. The same argument covers single spins interspersed with bonds at that separation. It works also on sufficiently large periodic tori. There the map flipping $U$ at each active center is a local involution exchanging the two Gibbs laws. In particular local limits transfer under it, and the long-distance two-spin law is unchanged.

## Consequence

At the symmetric comparator's bulk critical branch the anisotropic model likewise has the specified power-law spin scaling. For $m\ge2$ pairwise distinct fixed interior points and either bond direction at each point, the limiting cumulant of the centered products divided individually by $a$ is $Z_\epsilon(g)^m$ times the unperturbed critical cumulant on the same domain. Apply the assumed theorem to every subset and use the moment-cumulant polynomial. This addresses a family of reflection-invariant interactions. It leaves general unequal nearest couplings and nontrivial metric renormalization open.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check covers selected steps only.
