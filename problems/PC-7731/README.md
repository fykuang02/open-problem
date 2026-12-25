# PC-7731 · Polynomial control of the actual Euler sweeps by a one-sided operator algebra

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007731/). The following sufficient condition works at arbitrary fixed inverse temperature $\beta\ge0$, with a polynomial that can depend on the algebra-growth exponent. The proof treats every intermediate iterate of the prescribed algorithm. A more restrictive quantitative condition allows a nonzero perturbation and discarded singular values.

## Criterion

At each cut write $H=K\otimes I+I\otimes B+\sum_\alpha F_\alpha\otimes G_\alpha$. Let $\mathcal A$ be a unital complex algebra containing the $F_\alpha$ and invariant under $[K,\cdot]$. Either side can be chosen independently at each cut, swapping the roles of the factors. Suppose $\dim\mathcal A\le R(n)$ uniformly over cuts with $R$ polynomial. The drifts need no bound on their numbers of distinct eigenvalues. For $u=\beta\|H\|/2$ (an upper bound suffices), take
$$
 N=\max(1,\lceil 2u\rceil,\lceil 2u^2/\varepsilon\rceil),\qquad
 D=(N+1)R(n).
$$
Round the bond bound up. The norm assumption in the question gives $u=O_\beta(n)$, taking any scalar offset into account in the chosen bound. The returned vector has Euclidean error at most $\varepsilon/2$.

Indeed all left factors in powers of degree at most $r$ lie in $\sum_{a=0}^r\mathcal A K^a$. This follows by left multiplication using $KQ=[K,Q]+QK$. Thus the operator Schmidt ranks of **any** degree-$r$ polynomial are at most $(r+1)R(n)$. The paired maximally entangled input identifies that rank with the vector Schmidt rank. At the first cut of every Euler sweep the result already fits, so there is no discard. This continues through all cuts and all steps by induction, including tied singular values. Scalar normalizations commute with this argument.

For $|x|\le u$ the log series gives $-u^2/N\le N\log(1-x/N)+x\le0$. Hence the ratios of the Euler to Gibbs amplitudes before normalization lie in $[e^{-u^2/N},1]$. After normalization their distance from one is bounded by $e^{u^2/N}-1$. A sharper bound follows by varying continuously from the exact vector to the Euler vector via exponential interpolation of the log ratios. The derivative norm of the normalized vector is the standard deviation of these ratios **on the log scale**, at most $u^2/N$ by their range. Integration proves the claim.

## Connected long-range example

On an even chain let $X_i,Y_i,Z_i$ be Pauli matrices, $S_a$ their sums and take
$$
 H_0=\sum_{j=1}^{n/2}J_j\,\boldsymbol\sigma_{2j-1}\cdot\boldsymbol\sigma_{2j}
       +h S_z+g n^{-\eta} S_x^2 .
$$
Use nonzero $g,h$, any fixed $\eta>2$ and bounded, possibly incommensurate $J_j$. Pair strengths of the collective term are $2|g|n^{-\eta}\le2|g|/r^\eta$. The interaction graph is complete, the field and collective terms fail to commute and the dimer energies need not be commensurate.

For a left prefix take all permutation-invariant operators on the $m$ sites belonging to complete dimers, tensored with the full matrix algebra on the possible single leftover site. This algebra has dimension at most $4\binom{m+3}{3}$ by symmetrizing Pauli strings with fixed counts of the four letters. The dimer drift commutes with it because each dot product is twice a transposition minus identity. The field and collective left drifts belong to it. All crossing factors are collective sums, identity or the leftover spin. This verifies the condition even through a dimer. The algebra includes all products needed by the proof.

There is also a uniform extension by conjugating $H_0$ with any fixed-depth fixed-range circuit. The dressed Hamiltonian still has bounded term size and the same power decay up to constants, by enlarging supports by a bounded distance. Every Euler polynomial is the same conjugation of the old polynomial. Across any cut its rank increases by at most the square of the product of the crossing gates' operator Schmidt ranks, a constant. One can use gates across the former dimer boundaries. More generally the rank argument survives logarithmically many bounded-size gates per cut whenever the resulting Hamiltonian remains in the prescribed class.

## A perturbative guarantee when the sweep actually discards

Let $H=H_0+E$, where $H_0$ is any reference satisfying the polynomial-rank conclusion. Choose $u$ bounding both scaled norms and use the above $N,D$ for that reference rank. Put $P=I-\beta H/(2N)$, $P_0=I-\beta H_0/(2N)$, and $\xi=\beta\|E\|/2$. Denote by $b_j$ the unnormalized reference iterate and by $a_j$ the truncated iterate, starting with a common unit vector as above. A left-to-right SVD sweep on $v$ has error at most $\sqrt{n-1}\|v-b\|$ for any target $b$ of all ranks at most $D$. Indeed each previous cut is an orthogonal projection on a nested retained prefix, preserving the comparator's later rank bound. Each discarded norm is bounded by the original distance after this contraction, and the discards are orthogonal. The right-to-left version is identical.

Consequently with $C=1+\sqrt{n-1}$,
$$
 \|a_j-b_j\|\le C[(1+u/N)\|a_{j-1}-b_{j-1}\|+(\xi/N)(1+u/N)^{j-1}].
$$
This gives $\|a_N-b_N\|\le \xi C^N e^u$. Also $\|P^N a_0-b_N\|\le \xi e^u$ by telescoping, and $\|P^N a_0\|\ge(1-u/N)^N\ge e^{-2u}$, where exponential notation uses Euler's constant. Thus a sufficient condition for total error $\le\varepsilon$ is
$$
 2(\beta\|E\|/2)(C^N+1)\exp(3u)\le\varepsilon/2 .
$$
This last bound is very small and is included to quantify the limitation. There is no claim that an ordinary power-law tail meets it. The principal result is the algebra criterion for all precisions in the unperturbed class. General noncommuting chains with exponentially large boundary algebras remain open.

## Reproduction and background

Run python -I -B check.py with NumPy for small dense comparisons and illustrative ranks at a numerical threshold, see [output](output.txt). The proof uses exact ranks. [Spectral small-incremental entangling](https://arxiv.org/abs/2509.12014) discusses the imaginary-time difficulty, and [efficient long-range thermal simulation](https://arxiv.org/abs/2409.02819) gives context for other constructions. The argument above uses no assumption that an approximation prepared by another method controls the truncations here.
