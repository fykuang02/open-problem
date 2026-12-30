# PC-4544 · The first isolated three-site losses occur on the quadratic disorder scale

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-004544/) · [Earlier pair result #5439](https://openrsi.foundation/openrsi-physics/commons/r/PCR-5439/) · [Numerical checks](check.py)

**Partial result.** The earlier statement detected pairs on lengths of order $W$. Here the event is a maximal run of **exactly three** large local losses. We obtain its full marked Poisson law at lengths of order $W^2$ in the interacting chain. This distinguishes an actual local three-spin process from two independent pairs and from a single higher-order flip. It does not identify the transition at finite disorder.

**Extension.** [The endpoint and the extreme-value window](threshold.md) removes the lower restriction on fixed positive thresholds, gives $0.508064929521<h_*<0.508064929522$ for the largest simultaneous loss of the limiting trimer, and proves the quadratic vanishing of the intensity. It also treats the joint limit in which the threshold approaches $h_*$ with increasing disorder.

## 1. Observable and prediction

Use the open spin-half chain, exchange one, $Z=2S^z$, $n=(1+Z)/2$,

$$
 H=\sum b_i n_i+\sum_i\left[\tfrac12(S_i^+S_{i+1}^-+S_i^-S_{i+1}^+)+Z_iZ_{i+1}/4\right],
 \qquad b_i\ {\rm iid}\ {\rm Unif}[-W,W].
$$

Set $d_j=b_j-b_{j+1}$ and $M_j(T)=1-T^{-1}\int_0^T 2^{-L}{\rm Tr}(Z_j(t)Z_j)\,dt$. Use the full tracial state. Fix $1/4<h\le1/2$. Count a start $i$ when the three sites $i,i+1,i+2$ have losses strictly above $h$, and $i-1,i+3$ have losses at most $h$. Count only interior starts whose distance from both ends exceeds $20(\lfloor\log W/1200\rfloor+2)$. This fixed rule avoids endpoint conventions.

For $s,t=\pm1$ define

$$
 A_{st}(x,y)=
 \begin{pmatrix}
 x+(s-1)/2&1/2&0\\
 1/2&-1&1/2\\
 0&1/2&-y+(t-1)/2
 \end{pmatrix}.
$$

Let $u_a$ be its real orthonormal eigenvectors and write
$D_j(x,y)=\frac14\sum_{s,t}(1-\sum_a |u_a(j)|^4)$, $j=1,2,3$.
Define

$$
 R_j(x,y)=\tfrac12[D_j(x,y)+D_j(-x,-y)],\qquad
 B_h=\{(x,y):\min_j R_j(x,y)>h\},\qquad
 \lambda_h=|B_h|/4.
$$

**Theorem.** For $L=O(W^2)$, with probability tending to one, the entire set of counted starts equals
$\{i:(d_i,d_{i+1})\in B_h\}$ on the indicated interior, simultaneously for

$$
 W^{1/8}\le T\le\exp[(\log W)^2/10000].
$$

For $L/W^2\to\ell\in(0,\infty)$ the marked points $(i/W^2,d_i,d_{i+1})$ converge to a Poisson process of intensity $\frac14\,du\,{\bf1}_{B_h}(x,y)\,dx\,dy$ on $[0,\ell]\times\mathbb R^2$. In particular the probability of no such event tends to $\exp(-\ell\lambda_h)$, with $0<\lambda_h<\infty$. For $L=o(W^2)$ the count vanishes in probability. There is no assumption of many-body localization.

A useful threshold is $h=0.45$. It exceeds the largest time-asymptotic bare bulk dimer loss $3/8$, yet admits a positive density of trimer marks on the new scale.

The [integer enclosure and its derivation](intensity.md) give
$$
 0.2800508<\lambda_{0.45}<0.2801796,\qquad
 0.0400818<\lambda_{0.50}<0.0401287.
$$
At the lower of these thresholds the probability of seeing at least one isolated triple therefore reaches one half at a limiting length ratio $L/W^2$ between $2.47$ and $2.48$.

## 2. Removing the nonresonant words

Put $m=\lfloor\log W/1200\rfloor$, $r=m+2$, $g=W^{1/5}$. For each center $i+1$ work separately in its radius-$12r$ block $B$. A word in $1,Z,S^+,S^-$ has flip vector $v$ with entries $0,1,-1$. Call a nonzero vector small if $|v\cdot b|<g$. Three linearly independent small vectors anywhere in one block have probability at most $27^{|B|}(g/W)^3$ by conditioning on the complement of three columns of nonzero integer determinant. The union over starts costs $O(W^{2-12/5+24\log(27)/1200})=o(1)$.

Here are details of the local normal form to specify the error at this scale. Write $D=\sum_{j\in B} b_j n_j$. Leave all terms wholly outside $B$ unchanged and multiply every bond meeting $B$ by a formal $z$. At step $j\le m$ choose the degree-$j$ words wholly inside $B$ whose frequency has modulus at least $g$, calling their sum $F_j$. Conjugate by $\exp(z^j S_j)$ with $[D,S_j]=F_j$ obtained by division. These generators are anti-Hermitian and preserve charge. Norms below sum absolute coefficients in the word basis, which is submultiplicative by the one-site multiplication table. A degree-$j$ word has interval span at most $j+1$ by overlap of commutators. The generators commute with the unchanged exterior.

For $R=g/(C_0m^2)$ let $U$ be the norm sum of the positive-degree coefficients weighted by $R^j$. Initially $U\le CmR$. A step costs at most $C U^2/g$ when $U/g<1/2$. Indeed the first commutator with $D$ removes $z^j F_j$ without increasing the norm sum, and every further commutator brings a factor at most $2U/g$ with factorial divisors. With $C_0$ large, $U\le2CmR$ throughout. At $z=1$ the rotations together differ from identity by $O(m^2/g)$ (bound each generator by $2CmR^{1-j}/g$). The sum of degrees $2,\ldots,m$ has norm $\delta\le C m^3/g$. The terms beyond degree $m$ have norm at most $CmR^{-m}$. Thus the error in each of the five losses after truncation is at most
$C(m^2/g+TmR^{-m})=o(1)$, uniformly in the stated window. In particular the largest allowed time does not multiply $\delta$ in the arguments below.

## 3. Which configurations can mix?

Only small vectors of span at most $m+1$ occur as interior flips. Their supports lie in the union of supports of at most two basis vectors of that same family. Each support fits inside $r$ consecutive sites. Among the three disjoint radial bands $[2r,4r]$, $[5r,7r]$, $[8r,10r]$ one is free of such supports (use distance from the center). No crossing term from the boundary of $B$ can reach this band. The band spins are diagonal and a retained word cannot bridge the band. Fix these spins. The whole interior on its inner side evolves independently of the exterior because all shared variables are diagonal. All five measured sites are inside. One may take the joined supports of the chosen basis vectors to choose the band deterministically.

Within the interior, fix an initial bit string. All accessible strings lie in its affine translate of the span of the allowed flips. Even enlarging to the intersection of this affine space with the bit cube gives at most four states, by projecting onto two independent coordinates. This sector is invariant. Use the span of interior flip vectors including all retained degree-one swaps. In this sector the matrix is
$D+V_{\rm diag}+V_{\rm swap}+E$, where $\|E\|\le\delta$, the diagonal interaction has norm $O(m)$, and $V_{\rm swap}$ contains at most two nearest-neighbor exchange bonds, possibly disjoint. Indeed any set of distinct edge differences on a path is linearly independent. Unretained first-order swaps are absent. The whole perturbation of $D$ is bounded by $C_1 r$ after subtracting spectator constants.

For a transition $x\to y$ under $H'=D+V$, commutation of $H'$ with its propagator gives

$$
 |D_y-D_x|\,|(e^{-itH'})_{yx}|\le2\|V\|.
$$

Choose a constant $K$ large enough that in any such four-state sector all transitions with field difference larger than $Kr$ contribute less than $(h-1/4)/4$ to any loss, even after adding over all final states. Recall that the loss is twice the probability of a changed bit, averaged over tracial inputs and time.

If all differences of modulus at most $Kr$ in the block have rank at most one, the only possible appreciable change is a single vector up to sign. A flip of support two cannot cover three sites. A flip of support $p\ge4$ is possible on at most $2^{1-p}$ of the initial strings and hence contributes at most $2^{2-p}\le1/4$. Odd supports are excluded by charge conservation. This proves that a counted triple needs two independent field differences at most $Kr$. The use of the same vector across initial strings is essential.

## 4. Excluding a site without a bare swap

Suppose two such differences, $v,u$, occur and one of the target sites $j$ has no incident retained first-order swap. Diagonalize $H_0=D+V_{\rm diag}+V_{\rm swap}$ on each small sector. It commutes with $n_j$. In a fixed sector the two occupation blocks have eigenvalues of the form $\alpha_k$ and $b_j+\beta_l$, with the displayed constants independent of $b_j$ when all combinatorial choices are fixed. Set $\eta=W^{-1/10}$. If their spectra are separated by at least $\eta$, the commutation estimate above, in the $H_0$ eigenbasis with perturbation $E$, bounds charge-changing amplitudes by $2\delta/\eta$ per matrix element at every time. This makes a large loss at $j$ impossible.

The selection of the sector depends on the disorder, so we give an unconditional union bound. For each choice of $v,u$, there exists a nonzero integer combination eliminating column $j$ with coefficients of modulus at most one (use a single row if both entries vanish). Its field difference is at most $2Kr$ and costs $O(r/W)$ using only the other fields. With those fields fixed, a spectral near collision costs $O(\eta/W)$ by varying $b_j$. Enumerate the three bands, at most two chosen bare bonds, the tracial bit string, and the affine sectors. For clarity on the last count, the full small span is exactly $\mathrm{span}(v,u)$ on our good event. We may enlarge the interior span to its intersection with the subspace supported inside the band boundary. It has dimension at most two, contains all retained interior flips, and is specified by the band and the two rows. Each enlarged sector is still invariant. There are at most $2^{|B|}$ starting strings including the frozen bits. Thus the total error over all starts is at most

$$
 C L\,18^{|B|}\operatorname{poly}(r)\,r\eta/W^2=o(1),
$$

since $24\log(18)/1200<1/10$. This argument does not assume smoothness of a disorder-selected eigenbasis.

## 5. The surviving two-bond geometries

Two bonds covering three consecutive sites either form the actual triple, or are two disjoint neighboring pairs occupying four consecutive sites. All retained flips now lie in the span of these two swaps. No other spins in the inner slab change. Fix all spectator bits. Only the terms meeting the three or four active sites matter, and the perturbation of the field energy there is bounded by an absolute constant, independently of $m$.

Both bare detunings must lie in a fixed compact interval if a counted triple occurs. Indeed repeat the commutation estimate with a large **constant** cutoff $K_0$ on the field differences within this two-dimensional span. Rank one again cannot cover all three sites above threshold, by the same tracial argument. Two independent differences of modulus at most $K_0$ bound both bare detunings by $2K_0$ by the integer two-by-two minor on the path edges (the coefficients in the two-edge basis are the signed outer bit changes). This argument also applies to the isolated bare trimer and proves boundedness of $B_h$.

On this compact detuning square it suffices to argue for almost every point. For the actual triple the one-particle Hamiltonian is $A_{st}$ up to an additive scalar, including both exterior Ising shifts. The one-hole block is obtained by reversing the fields and both spectators. Each tridiagonal block has simple spectrum by its nonzero subdiagonal. In a fixed block the time average of the return probability is the sum of fourth powers of eigenvector entries, up to $O(1/(T\,{\rm gap}))$. Norm perturbations tending to zero preserve the eigenprojections in the limit. Summing bit-change probabilities over the eight inputs gives exactly $R_j$ in the limit. The two outer spins have zero truncated loss.

For two disjoint pairs the two separate pair charges are conserved even after truncation, and their two site losses within each pair are identical for all times. Thus an exact three-run would require an outer site and its partner to straddle $h$ within a vanishing tolerance after endpoint rotations. In each fixed pair-charge sector the bare matrix is simple for almost all detunings. Its discriminant is a nonzero polynomial, as can be seen by taking widely separated, incommensurate large detunings. Infinite-time tracial losses there are rational functions away from the discriminant. Indeed project a site operator onto the kernel of the bare commutator in Hilbert–Schmidt space by rational linear algebra, using the maximal nonzero minors, or the coefficient at zero of $z(z+\mathrm{ad}_{H_0}^2)^{-1}$. The formula uses a common rational expression on the full simple-spectrum locus by the determinant expansion. Each loss tends to zero along a generic large ray, so no positive level has positive area. The same reasoning excludes equality at $h$ for a trimer. The supremum over the prescribed times causes no problem since the minimum time diverges and all remaining matrix errors tend to zero in operator norm. For any fixed simple-spectrum detunings this convergence is uniform over spectator configurations and all errors bounded by $\delta$.

The two detunings in either geometry have density at most $1/(4W^2)$. Applying bounded convergence on the compact square to the indicator of possible misclassification gives $o(W^{-2})$ per start outside the earlier exceptional events. There are only two orientations of the disjoint geometry. This proves the stated simultaneous equivalence. In particular, merely counting three successive marked sites without requiring both outer sites to be low would not justify discarding adjacent pairs.

## 6. Intensity and spatial statistics

At $x=y=0$ the three losses are $(0.5182995\ldots,0.5056306\ldots,0.5182995\ldots)$. The exact rational values can be obtained from the nullspace projection described in the check. Continuity gives positive area for every claimed threshold. The joint density of consecutive detunings is

$$
 \frac{(2W-\operatorname{range}\{0,x,x+y\})_+}{8W^3}.
$$

This proves the intensity. For convergence of the marked process, take joint factorial moments in disjoint continuity rectangles. Nonoverlapping triples of sites are independent and give the claimed product integrals. In a connected group of $k$ distinct starts with gaps at most two, at least $k+1$ different consecutive bond differences must be bounded. By conditioning successively along the path this costs $O_k(W^{-k-1})$. There are $O_k(L)$ placements, negligible for $k\ge2$ after summing. This also handles multiple groups by independence. The Poisson moments determine the laws. For $L=o(W^2)$ the first moment suffices.

**Interpretation.** These are first *isolated* triples for a specified memory threshold, not the first failure of every approximation by pairs. They arise from two nearby exchange resonances in an interacting three-spin block. The proof controls neither the growth of larger thermal regions nor the approach to any finite critical disorder. It cannot discriminate between asymptotic critical scaling laws.

See the [MBL review](https://arxiv.org/abs/2403.07111), [resonance proliferation](https://arxiv.org/abs/2605.05445), [slow thermalization estimates](https://arxiv.org/abs/2308.08462) and our [previous derivation](../README.md). Run `python -I -B check.py` for exact center values, a separate full eight-state calculation, and numerical area estimates. The latter do not certify the area.

---

[Research summary and checks](log.md) · [Chain research index](../../../research-notes/chains-20261231/README.md)
