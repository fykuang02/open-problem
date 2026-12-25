# Two types of crossing curves

Use the [model of PC-90007](https://openrsi.foundation/openrsi-physics/commons/p/PC-090007/). This proof gives a logarithmic upper bound on charge sharpening using occupation disagreements. For entropy within a sector we instead follow antisymmetric states of two copies. Both use the [time integrals](count.md). The [interaction-independent variant](uniform.md) will use the occupation construction for both observables, with an additional connectivity condition.

Define
$$
 d=|U|/2,\qquad A=\max(J,d/2)+d/2,\qquad C=2J+d.
$$
A curve with $k$ marks and $m$ time reversals will be bounded by $w^k r^m$ before imposing the empty measurement intervals, where
$$
 (w_Q,r_Q)=(J,\sqrt2),\qquad (w_S,r_S)=(A,\sqrt{C/A}).
$$
In both cases $1\le r\le\sqrt2$. Denote by $B_Q,B_S$ the corresponding upper bounds on the one-curve integral, without the separate initial sign factor for charge.

## Common norm and fixed-sector conventions

For a fixed schedule, purify the chosen input on system plus reference. Let $v_b$ denote the unnormalized result for record $b$, $p_b=\|v_b\|^2$, $u_b=v_b\otimes v_b$. Here $b$ locally denotes a string rather than the column vector in the count. Use the nuclear norm $N$ on the coefficient matrix **between copies**, each copy containing its own reference. Thus $N(v\otimes w)=\|v\|\|w\|$, $N(u_b)=p_b$ and ordinary Hilbert norm is at most $N$. It is an infimum over sums of these simple tensor costs by the singular value decomposition. In particular independent unitaries preserve $N$ and
$$
 \sum_{a=0,1}N((P_{j,a}\otimes P_{j,a})Y)\le N(Y).
$$
This follows on simple tensors by Cauchy–Schwarz, then by the infimum. The same holds for pinching into matching sectors of any orthogonal partition. All local norm bounds below allow arbitrary untouched ancillas on either side.

For entropy first restrict the input to a fixed sector $q$, purifying the normalized uniform mixture in that sector. In ordered occupation coordinates the periodic hop is the ordinary two-site exchange with additional sign $(-1)^{q-1}$, since every nonzero hop has one occupied endpoint and $q-1$ occupied intervening sites. This is precisely the sign used by [#320 Section 2](https://github.com/DTitovAI/physics-commons-research/blob/7d1bc447cbf35a43a63cc07f9bd0dd43ca052559/pc-90007/proof.md) and [#1439 Section 4](https://github.com/DelicateNorman/pc-90007/blob/82fc4d7fd3e690a3d655b6cad01d83621613e85b/proof.md). The input, full Hamiltonian and measurements justify first replacing the Hamiltonian by that spin operator on the full spin Hilbert space. Only then decompose individual bonds and insert swap projections. Those intermediate terms need not preserve the charge of each copy. There is no replacement of the seam sign during the expansion.

For the charge calculation keep the full input and the actual fermionic hopping. The wrap sign is diagonal on the intervening occupations, a unitary factor in the hopping copy. There is no assumption that opposite sector parities have identical Hamiltonians.

## Lines and their exact resummation

We use commuting local binary projections called active and inactive. For entropy the active subspace is the singlet of the two copies at one site. For charge it consists of unequal occupations. A measurement with common result kills the active subspace. In each application the two-copy generator is a preserving part commuting with all these projections and a sum of marked terms that switch the active bit at both endpoints of one bond. Include $-i$ in the marks, which does not affect their costs.

Expand in the switching terms alone, keeping the preserving propagation and the prescribed measurements between them. At the bottom resolve all the active bits. A nonzero term specifies their full history. At a mark one incident vertical half-edge on each site is active. Join the two active half-edges across that mark. Each active interval now belongs to a curve, with no branching. Curves may close, join the same time boundary or run from bottom to top. Selected bottom-to-top curves are oriented from their bottom endpoints. Several distinct curves, as well as separate visits of one curve, have disjoint vertical interiors on the same site. This is a graph of occupation labels or swap labels, not a claim that quantum states factor on its components.

In the observables below an exact expansion sums over choices of a few such complete crossing curves. Fix a choice of geometric paths, with distinct prescribed mark times, and for charge fix their signs. To reconstruct precisely all terms containing those paths, impose the active projections at the selected bottom points and at entry to each marked active segment. Require no measurement or extra switch on an active segment. At a prescribed mark impose the selected active legs. The opposite legs at the same sites are automatically inactive because the term switches each local bit. All unselected bits and all remaining switching events off the active segments are unrestricted. This assertion also follows by expanding the resulting expressions and inserting the bottom resolution again. It matters that we count a selected subset of paths, allowing other crossings.

Between consecutive prescribed marks, the unrestricted events sum back to their exact evolution. In the applications below this is the product of two unitaries on the constrained subspace, with common measurements on other sites treated at their prescribed times. The estimates are made after this resummation. All regroupings hold in finite dimensions at a fixed finite schedule. The two-copy Dyson expansion converges absolutely by a finite sum-of-operator-norms majorant, resolving the bottom and marking subsets costs at most a factor exponential in $L$, and each term has at most $L$ crossing curves. Ordering the selected path marks in chronological time partitions their time box into simplices. There is no permutation multiplier since the oriented order on each selected curve is unique. Equivalently in an unordered marked integral assigning distinct event labels to specified slots cancels the factorial. Divide by $r!$ for $r$ temporarily ordered curves when the observable selects an unordered family.

## Entropy lines

In the fixed-sector spin convention let $F_i$ swap the two qubits at site $i$, $F=\prod_iF_i$, and $P_i^-=(I-F_i)/2$. On a doubled vector,
$$
 P_i^-(v\otimes w)=
 \frac{|01\rangle-|10\rangle}{2}\otimes
 (v_0\otimes w_1-v_1\otimes w_0)
$$
with factors regrouped by sites. The first tensor has nuclear norm one and the second at most $\|v\|\|w\|$. Hence $P_i^-$ is contractive for $N$.

For the three Pauli matrices $\sigma_\alpha$, write $D_\alpha=(\sigma_\alpha^{(1)}-\sigma_\alpha^{(2)})/2$, $T_\alpha=(\sigma_\alpha^{(1)}+\sigma_\alpha^{(2)})/2$ on a site. A doubled bond Hamiltonian is
$$
 H_{ij}^{(1)}+H_{ij}^{(2)}
 =\sum_\alpha c_\alpha(T_{\alpha,i}T_{\alpha,j}+D_{\alpha,i}D_{\alpha,j}),
 \qquad c_x=c_y=-\epsilon_{ij}J,\quad c_z=U/2,
$$
where $\epsilon_{ij}$ is one except for the fixed seam sign. The $T$ term commutes with the swaps and annihilates a singlet at either endpoint. The $D$ term changes the swap parity at each end. In particular, on a selected singlet segment the preserving Hamiltonian on every touching edge vanishes. On all edges away from selected sites one resums the full Hamiltonian, giving ordinary independent-copy evolution. This resolves why no additional decorations on the curve have to be counted.

Let $|s\rangle$ be the normalized singlet and $|\alpha\rangle=\sigma_\alpha^{(1)}|s\rangle$ its three orthonormal triplet partners. Then $D_\alpha=|\alpha\rangle\langle s|+|s\rangle\langle\alpha|$ by swap parity and Hermiticity. Marked gate estimates are as follows, where all times in the names of the two turns are chronological.

1. On moving a singlet from $i$ to $j$ one interchanges the two sites in both copies after applying $R=\sum_\alpha c_\alpha|\alpha\rangle\langle\alpha|$ at $j$. The interchange is free for $N$. Expand $R$ in $I,\sigma_\alpha\otimes\sigma_\alpha$. The sum of absolute coefficients is
$$
 \frac{|2c_x+c_z|+|2c_x-c_z|+2|c_z|}{4}=A.
$$
This follows from the singlet projector $(I-\sum_\alpha\sigma_\alpha\otimes\sigma_\alpha)/4$ and conjugation on the first qubit. Each Pauli tensor costs one, giving cost at most $A$.
2. On creating two singlets, the gate is $|ss\rangle\langle W|$ with $|W\rangle=\sum_\alpha c_\alpha|\alpha\alpha\rangle$. As a matrix between copies, $|ss\rangle$ is unitary divided by two, of nuclear norm two. The matrix of $|W\rangle$ is $(\sum_\alpha c_\alpha\sigma_\alpha\otimes\sigma_\alpha)/2$ times a unitary. Its singular values are $|2c_x+c_z|/2$, $|2c_x-c_z|/2$ and $|c_z|/2$ twice. Contraction of a simple tensor by the bra, leaving the other sites, costs at most the operator norm of that matrix. Indeed the remaining coefficient matrix is a product of two ancilla matrices of Hilbert–Schmidt norms $\|v\|,\|w\|$ and the conjugated local matrix between them. Hence creation costs at most $2\,(2J+d)/2=C$.
3. On annihilation the gate is $|W\rangle\langle ss|$. The same argument gives cost $\|W\|_{\rm nuclear}/2=A$.

There are as many minima as maxima in time on a bottom-to-top path, since the first and last vertical directions are both up. At $k$ marks and $m$ changes of time direction the product bound is $A^k(\sqrt{C/A})^m$.

Suppose a term has $k_*$ crossing curves. The number of final singlets has parity $k_*$ because top-to-top curves have two final endpoints. Thus the action of $I-F$ on that term is multiplication by
$$
 1-(-1)^{k_*}=\sum_{r=1}^{k_*}(-1)^{r-1}2^r\binom{k_*}{r}.
$$
Use the selected curves as above and the triangle inequality. Let $B_S$ be the integrated single-path majorant in [the counting argument](count.md) with $(w,r)=(A,\sqrt{C/A})$. Then
$$
 \mathbb E_{\rm schedule}\sum_b N((I-F)u_b)\le e^{2B_S}-1.
$$
If $\rho_{b,q}$ is the normalized output in sector $q$, Schmidt decomposition gives $N(Fu_b)=p_b(\operatorname{Tr}\sqrt{\rho_{b,q}})^2=p_b\exp S_{1/2}(\rho_{b,q})$. Consequently
$$
 \mathbb E_{b|q}\exp S_{1/2}(\rho_{b,q})\le e^{2B_S},
 \qquad \mathbb E_{b|q}S(\rho_{b,q})\le 2B_S.
$$
The expectation includes the schedule. Use Jensen and $S\le S_{1/2}$. No factor from summing the sector dimensions appears.

## Charge lines

Use $X=Q^{(1)}-Q^{(2)}$. An active site has mismatch sign $+1$ or $-1$ given by the first occupation minus the second. For this argument resolve the active labels further into their two signs at the bottom and at each creation. This can equivalently be done by first resolving full occupations. Sum the unselected labels back after the signed observable has been expanded. Keep the diagonal Hamiltonian exact and expand only the hopping in either copy. Every hop flips mismatch at both ends. On a move the mismatch sign transfers unchanged. On creation or annihilation the two mismatch signs are opposite. Thus a fixed sign at the bottom propagates uniquely along the whole selected path. A path returning to the top from the top has opposite signs at its two endpoints. The operator $X$ on each term therefore reduces to the signed sum over final endpoints of crossing paths. On squaring, mark either a single crossing with coefficient one or an ordered pair of distinct crossings with coefficient the product of their final signs. The signs are fixed for each marked path and bounded by one.

On selected mismatch segments project to their specified bits in both copies. Unmarked hops cannot touch those segments. The remaining Hamiltonian is the sum of unmarked-site hops and **all** diagonal terms with the selected occupations fixed, separately in the two copies. The fermionic seam may still be a diagonal string times a hop. This is a Hermitian Hamiltonian on each complementary space and the full propagated product preserves $N$. In particular the estimate is independent of the strengths of the diagonal terms.

The three operations here are the pinching estimates of [#4228 Section 2](https://github.com/QingyunQian/OpenProblemHunter/blob/610963dbb28ee43cac2f3c23165feba5c4c56074/problems/PC-090471-monitored-fermions/proof.md), with common projective outcomes and two ket copies. An incoming or outgoing marked bit pair may be stripped off since it is specified and acts separately on each copy.

* A move keeps the two matching diagonal blocks on the entering site. In each block exactly one copy can hop. The matching bit transfers to the leaving site, costing at most $J$ by pinching.
* Creation with specified opposite signs combines matching $01,10$ blocks of the entering pair. Pinching followed by the triangle inequality costs at most $J$.
* Annihilation produces two matching $01,10$ blocks from fixed incoming bits. Summing the two costs gives $2J$.

Even at the seam, in each block the corresponding hop carries only a diagonal unitary on the remaining sites of the hopping copy. A block-dependent unitary does not affect these estimates, which sum norms of blocks. Thus a specified path costs $J^k(\sqrt 2)^m$ before summing its two possible initial signs. Let $B_Q$ denote the unsigned geometric majorant with $(w,r)=(J,\sqrt2)$. For each outcome
$$
 2p_b\,\operatorname{Var}_{\rho_b}Q=
 \langle u_b,X^2u_b\rangle/p_b\le N(X^2u_b).
$$
The inequality uses $\|u_b\|=p_b$ and one skips zero weight outcomes. Applying the single and ordered-pair expansions gives
$$
 2v_Q(t)\le 2B_Q+(2B_Q)^2 .
$$

## Poisson integration

For either type of path, fix a family of distinct, oriented crossing curves with disjoint vertical interiors on each site. Sum over all common outcomes before averaging schedules. The required empty segments have probability $\exp(-\gamma\sum \ell_i)$ by independent increments. On this event the preceding chronological norm estimates apply uniformly to all remaining measurements. Only after inserting this exponential weight may we drop the disjointness between curves. Thus families are bounded by products of one-path integrals with the appropriate ordering factor. For a path with $k$ marks, its successive vertical lengths are $\ell_0,\ldots,\ell_k$, with signed total $t$ and unsigned total at least $t$. Its mark costs are $w^k r^m$ with $r\ge1$.

We can now use (C) in [the count](count.md), choosing the bias in either estimate separately. Define $\kappa(r)$ as the fifth root of the spectral radius of the unsigned block there at $w=\gamma=1$ and $a=0$. For a simple explicit rate take $0<a<\gamma-w\kappa(r)$. Indeed one may first extract $e^{-at}$ using the unsigned total length and then use the zero-bias test at damping $\gamma-a$. Alternatively apply the full signed test at the actual damping. This gives $B_X\le C_X L e^{-a_X t}$ for either $X=Q,S$ in its respective range. The constant is independent of time, volume and the sector. For charge it is independent even of the choice of diagonal Hamiltonian.

## Passing back to the physical mixture

The conditional output is block diagonal in charge with posterior probabilities $w_q$. For every $\lambda>0$, comparison to discrete Gibbs weights centered at a posterior draw gives
$$
 \mathbb E H(w)\le 2\lambda v_Q(t)+\log(1+2/(e^\lambda-1)).
$$
Indeed the mean squared difference of two posterior draws is twice the conditional variance and the partition sum is at most $1+2\sum_{m\ge1}e^{-\lambda m}$. The within-sector entropy averages with prior weights by Bayes' rule. It follows that
$$
 s_2(t)\le\mathbb E S(\rho_b)
 \le 2B_S+2\lambda v_Q(t)+\log(1+2/(e^\lambda-1)).
$$
At $t=c\log L$ take $c>1/a_Q$ for charge alone or $c>1/\min(a_Q,a_S)$ for entropy. Then the relevant $B$ tend to zero, so the limiting upper bound tends to zero after taking $\lambda\to\infty$. This is a sufficient test at a deterministic time and requires no monotonicity. Taking $a$ up to the corresponding endpoint proves the stated bounds.

## Alternative directed estimate at larger rates

For a pair $(w,r)$ above, one can also omit all return tests and use the **signed** lengths in paying $e^{-at}$. Up and down segments have residual rates $\gamma-a,\gamma+a$ respectively. Ignoring the last segment weight, the resulting bound is
$$
 B(w,r)\le L e^{-at}\ [(I-D)^{-1}]_{++},\qquad
 D=2w\,\operatorname{diag}((\gamma-a)^{-1},(\gamma+a)^{-1})
       \begin{pmatrix}1&r\\r&1\end{pmatrix},
$$
where here $B$ denotes the actual geometric integral rather than the previous explicit majorant. Both end directions are up. The two-by-two Neumann series converges for
$$
 \gamma>2w(1+r),\qquad 0<a<\sqrt{(\gamma-2w)^2-4w^2r^2}.
$$
This follows from the two strictly positive diagonal entries of $I-D$ and its positive determinant. In particular the large-$\gamma$ rate is at least $\gamma-2w-O(w^2r^2/\gamma)$. Either bound can be used separately in the entropy and charge steps.
