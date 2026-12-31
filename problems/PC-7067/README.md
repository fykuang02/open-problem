# A two-site stability test for commuting spin chains

Feng-Yuan Kuang (Huazhong University of Science and Technology)
[PC-007067](https://openrsi.foundation/openrsi-physics/commons/p/PC-007067/) · OpenAI Codex assisted with research, proofs, writing and checks.

## Result

Consider periodic translation-invariant chains $H_L=\sum_i h_{i,i+1}$ with one fixed finite-dimensional two-site self-adjoint matrix and commuting translates. Include frustration, allow arbitrary ground rank $m_L$ and assume the gap hypothesis of the question, with $m_L$ strictly below the full dimension. Perturbations have the full budget of the question and need not commute or respect translations.

**Theorem.** Stability after level $m_L$ is equivalent to
$$
 \lim_{L\to\infty}\ \sup_{\psi,\phi\in{\cal G}_L}
 \|\rho_{12}^\psi-\rho_{12}^\phi\|_1=0,
$$
where $\mathcal G_L$ is the unperturbed ground unit sphere. One may equally use the spectral subspace below half the uniform gap above the ground energy. In the stable case the supremum vanishes eventually. Otherwise it equals two on an infinite subsequence and perturbations of strength $O(1/L)$ close the specified gap somewhere along their paths. The test also has a finite, open-interval version below.

[Titov, #328](https://github.com/OpenRSI-Foundation/physics-commons/issues/328) gives a general variational equivalent. The [scope ruling](https://github.com/OpenRSI-Foundation/physics-commons/issues/2121) asks for local indistinguishability. Here the price for a two-site test is restriction to a class of chains. The ingredients are the [Bravyi–Vyalyi algebra decomposition](https://arxiv.org/abs/quant-ph/0308021), the cycle description related to [Beigi's classification](https://arxiv.org/abs/1105.1019), and [Michalakis–Pytel, Theorem 1](https://arxiv.org/pdf/1109.1588). The argument below uses weighted cycles, with no scale invariance of the ground rank.

## The finite calculation

At a site the coefficient algebras of the incoming and outgoing bonds commute. Expand the commutator of consecutive bonds in linearly independent matrix bases at the outer sites to see this, choosing Hermitian bases. Decompose the incoming unital finite-dimensional star algebra into simple matrix blocks with multiplicity. The site is then $\bigoplus_a L_a\otimes R_a$, with incoming coefficients acting only on $L_a$ and outgoing coefficients in the commutant acting only on $R_a$ in each summand. Use the same decomposition everywhere. A bond in sectors $a,b$ acts as a matrix $h_{ab}$ on $R_a\otimes L_b$. In a fixed sector word these bond factors are disjoint and exhaust the ring.

Form a directed multigraph with one vertex per sector and an edge $a\to b$ for **each** member of a chosen orthonormal eigenbasis of $h_{ab}$, weighted by its eigenvalue. Thus labelled closed walks with fixed starting site are an orthonormal eigenbasis and their costs are their energies. Let $c$ be the smallest mean weight among simple cycles, loops included. Splitting any closed walk at repeated vertices proves its cost is at least $Lc$. Equality holds precisely when all the cycles in that splitting are minimizing.

The criterion is **one minimizing simple cycle, consisting of a single edge that is a loop**. Multiplicity counts. In this case every length has a unique ground vector. Otherwise choose two distinct periodic edge strings of mean $c$ (use two rotations of a longer cycle if necessary). Along multiples of a common period they are ground vectors differing on at least $\kappa L$ bonds with fixed $\kappa>0$. Their distinct labels at a bond can be read perfectly by projecting onto the two sectors and the specified bond eigenvector with identity on the unused factors. Translate a differing bond to sites 1 and 2. This proves the dichotomy for the test.

## Why instability is at the required rank

Call the two strings $A,B$. There exists an excited string $C$ differing from $A$ on boundedly many edges, with bounded energy excess. To see this, some simple cycle has mean strictly above $c$, since otherwise all walks have the same energy and the rank is full. Insert many repeats of this cycle between two connector edges in a segment of $A$, keeping the endpoints fixed. Every sector pair admits an edge. The old segment costs its length times $c$ plus bounded periodic remainder. The new excess grows linearly in the repeat count up to bounded endpoint terms. Fix a sufficiently large count independently of $L$.

Let $P_i$ test the $A$ label at bond $i$. Use $V=(K/L)\sum_i(I-P_i)$. Its budget is at most $2e^\mu K/L$, and it is diagonal in the walk basis. At $t=1$ the energy of $B$ exceeds that of $C$ if $\kappa K$ exceeds the fixed excitation cost with strict slack and $L$ is sufficiently large. At $t=0$ the reverse holds. If the gap after $m_L$ remained positive, the set of basis labels below that gap would be locally constant and hence constant on the path. The inversion is impossible with that set fixed. This works even for exponentially many ground labels.

## Sufficiency and finite regions

For a unique minimizing loop $e_*$, subtract $c$ from every edge weight, then subtract a further $\delta>0$ on edges other than $e_*$. Choose $\delta$ less than the least positive excess mean of the remaining simple cycles. There is no negative cycle. Shortest path distances $p(a)$ from an auxiliary root with zero edges to every vertex therefore exist, and
$$
 w(e)-c+p(a)-p(b)\ge\delta\,1_{e\ne e_*}.
$$
The loop has adjusted cost zero. Adding this site potential difference to the original bonds telescopes on every periodic chain. The adjusted bonds are positive, commuting, and frustration free, with the identical total Hamiltonian up to $LcI$.

On an open interval the adjusted low-energy subspace below $\delta$ forces every contained edge to be $e_*$. Only the end factors are free. Interior reduced states agree exactly after one site of buffer, including for superpositions. This is a finite-region test using an explicitly determined boundary potential. Conversely with several optimal strings use distances for weights $w-c$ alone. Every optimal cycle has zero adjusted costs edgewise by summation and nonnegativity. Its restrictions allow distinct perfectly distinguishable interior bonds on arbitrarily long intervals. Thus this open-interval test too is equivalent. The boundary adjustment matters because bare open restrictions can favor a different boundary configuration.

For the unique loop the local gap is at least $\delta$ whenever a positive local eigenvalue exists. For the convention of one radius-one term per center one may take half the sum of the two adjacent adjusted bonds. This preserves the periodic Hamiltonian, leaves the interior conclusion unchanged with a fixed extra buffer, and gives local gap at least $\delta/2$. Rescale by a fixed constant to bound term norms. These are the Local-TQO and Local-Gap hypotheses of the cited stability theorem. Assign each perturbation term to a site of its support and group by diameter, padding to centered balls. Norm at a center and radius $r$ is at most $\varepsilon e^{-\mu r}$, allowing a fixed factor $e^\mu$ if radii zero and one are combined. The theorem therefore gives a uniform positive gap for all sufficiently small budgets, also along the whole path.

In the space of diagonal two-symbol nearest-neighbor weights both behaviors have interior. A strict winning loop persists in an open set, as does a strictly winning alternating cycle. For the latter with unequal loop weights, odd rings have one cheapest unavoidable loop and even rings none, with a uniform positive next-level gap by counting loops. Hence stability is neither dense nor full measure even in this elementary parameter family. No such genericity conclusion for unrestricted quantum interactions follows.

The check enumerates an originally frustrated stable example and a rank crossing for an alternating chain.

## Verification

Run `python -B check.py` with Python 3 and assertions enabled. [Recorded output](check_output.txt) · [Research log](log.md).
