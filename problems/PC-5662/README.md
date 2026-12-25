# PC-5662 · What a simple Schmidt spectrum leaves undetermined

[Physics Commons problem PC-5662](https://openrsi.foundation/openrsi-physics/commons/p/PC-005662/) · Partial result

For two families of nearest-neighbour circuits the **entire nonzero operator Schmidt spectrum agrees**. Each of its $2^m$ entries has multiplicity one. In one family all factor norms are one. In the other the median and every fixed interquantile width grow exponentially in $m$. This holds with volume-law operator entanglement. A different parameter choice shows exponential sensitivity of uniform counting even to perturbations small in operator norm.

## Geometry and normalization

Take $N=2m$ sites of dimension four with open ends. On a site, $X,Y,Z$ act as the Pauli matrices on its first qubit and identity on its second. Start at site $m+1$ with $X$. Use normalized trace on every factor, so a unitary has Hilbert–Schmidt norm one. Circuit time counts disjoint nearest-neighbour layers. We give the order of conjugations $O\mapsto GOG^\dagger$, equivalently specifying the adjoint circuit for Heisenberg evolution.

1. Label the left and right blocks $A^m B^m$. Starting at the cut, propagate $X$ to the right by CNOTs from each first qubit to the next. After $m-1$ layers the result on the right is $X^{\otimes m}$.
2. Swap every adjacent occurrence of $AB$ in parallel. The eligible bonds are disjoint. After $k$ layers the word is $A^{m-k}(BA)^kB^{m-k}$, by induction for $0\le k\le m-1$. The last word is $(AB)^m$ and the internal order of each species is preserved.
3. Apply one layer of pair gates, then undo the swaps. The final observable factors into pairs $(A_j,B_j)$ across the original cut.

Hence $t=3m-2$, $t/N\to 3/2$. Both halves have full spatial support for every finite $m$ in both cases below.

## Matching the singular values

Write $P$ for a diagonal projection on $A_j$ of normalized rank $p$, with $p=1/2$ or $1/4$, and $q=1-p$. Choose $K\ge 2$ common to all pairs at the given size. Put

$$
r_j=\exp(-K-2^{-j}),\qquad
\sin^2\theta_j=\frac{r_j}{(1+r_j)^2pq},\qquad 0<\theta_j<\pi/2.
$$

This is feasible since $r_j<e^{-2}<3/16\le pq$. The gate $P\otimes I+(I-P)\otimes e^{-i\theta_j Z/2}$ sends $I\otimes X$ to

$$
O_j=P\otimes X+(I-P)\otimes(\cos\theta_j X+\sin\theta_j Y).
$$

In the orthonormal left basis $P/\sqrt p,(I-P)/\sqrt q$, the reduced Gram matrix is

$$
M_j=\begin{pmatrix}p&\sqrt{pq}\cos\theta_j\\
\sqrt{pq}\cos\theta_j&q\end{pmatrix}.
$$

Its trace is one and its determinant is $r_j/(1+r_j)^2$. The squared Schmidt values of the full observable are therefore

$$
w_\eta=\prod_{j=1}^{m}\frac{r_j^{\eta_j}}{1+r_j},\qquad
\eta\in\{0,1\}^m .
$$

Different Hamming weights cannot give the same product because the total dyadic correction is below one. At equal weights the finite dyadic subset sums are unique, as is seen by multiplying by $2^m$. Thus every nonzero Schmidt pair is fixed up to reciprocal phases and ordering. Zero modes are discarded. At fixed $K$ the entropy of these weights is the sum of $m$ binary entropies with probabilities bounded away from zero and one, hence is extensive.

## The exact law

Suppress $j$ momentarily. A real orthonormal eigenbasis of $M$ in decreasing eigenvalue order consists of $(\sin\phi,\cos\phi)$ and $(\cos\phi,-\sin\phi)$ with

$$
2\phi=\operatorname{atan2}(2\sqrt{pq}\cos\theta,q-p).
$$

Every associated right factor is a normalized real combination of $X,Y$. Anticommutation makes it unitary. For $p=1/2$, $\phi=\pi/4$ and the left factors also have norm one. For $p=1/4$ we have $0<\phi<\pi/6$. The first left norm is the larger of $\sin\phi/\sqrt p$ and $\cos\phi/\sqrt q$, hence $b_j=\cos\phi/\sqrt q$. The second norm is $\cos\phi/\sqrt p=\sqrt3\,b_j$. Tensor-product norms multiply.

Give every nonzero term mass $2^{-m}$ as in the question. For $p=1/4$ the log spectral norm of the normalized product factor has the distribution

$$
\log\|A_\eta\otimes B_\eta\|_\infty
\ \stackrel{\mathrm{law}}{=}\ B_m+c H_m,\qquad
B_m=\sum_{j=1}^m\log b_j,\quad c=\tfrac12\log 3,\quad
H_m\sim\mathrm{Binomial}(m,1/2).
$$

In particular all fixed interior quantiles are explicit. Use the smallest value with cumulative mass at least $u$. If $k_u$ is the smallest integer with $\sum_{i=0}^{k_u}\binom mi\ge 2^m u$, the quantile is $Q_u=\exp(B_m+ck_u)$. By the central limit theorem and continuity and strict increase of the Gaussian CDF $\Phi$,

$$
k_u=m/2+\sqrt m\,\Phi^{-1}(u)/2+o(\sqrt m).
$$

For fixed $K$, $B_m=m\log b_\infty+O(1)$, since replacing $r_j$ by $e^{-K}$ in the smooth formula costs $O(2^{-j})$. Thus

$$
\log Q_u=m\beta+\tfrac c2\sqrt m\,\Phi^{-1}(u)+o(\sqrt m),
\qquad \beta=\log b_\infty+\tfrac14\log 3.
$$

For any $0<u<v<1$, $Q_u/Q_v$ decays as $\exp[-\Theta(\sqrt m)]$, so $\log(Q_v-Q_u)=\log Q_v+o(1)$. For $K=2$ this gives $\beta=0.3242793148\ldots$ per pair, or half that per site. The balanced law is exactly a point mass at one. Mixing the two projector ranks across pairs replaces $m$ in the binomial count by the number of unbalanced pairs, with the offset summed over those pairs only, and leaves all $w_\eta$ unchanged.

## Exponentially close dynamics

Choose $K=2m$ instead. Uniformly in $j$, $\theta_j=O(e^{-m})$. Each pair gate is within $O(e^{-m})$ of identity in spectral norm. Telescoping products of unitaries shows that the two whole circuits differ by $O(me^{-m})$, and so do the two evolved observables. Yet the unbalanced rate tends to $(\log 3)/4$, since $b_j=1+O(e^{-2m})$. The balanced width remains zero. With sampling probabilities $w_\eta$ the all-zero label alone has mass $1-O(me^{-2m})$ and its norm tends to one in both families. Thus the sensitivity concerns the precise unweighted convention in the question. Finite precision or a Schmidt cutoff could hide it.

## Scope, sources and reproduction

The [XXZ and kicked Ising data](https://arxiv.org/pdf/2603.05656) (Fig. 2 and Appendix C) motivate the comparison. [Qingyun Qian's earlier submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/7028) and [its proof](https://github.com/QingyunQian/OpenProblemHunter/blob/f4cac83cf1a535bf7d80c4c086a1f068b889486f/problems/PC-005662-result/proof.md) exhibit matching norm statistics with rank one. Here the rank and, for fixed $K$, entropy both grow, and identical Schmidt values coexist with radically different norm statistics. No integrability or chaos label is assigned to either engineered circuit. The calculation does not decide separation for XXZ and kicked Ising.

Run `python -B -I check.py` with Python 3 and NumPy. The [script](check.py) reshapes the explicit operators at $m=1,2$ to compute both singular values and factor norms, checks the routing through $m=80$, and evaluates integer binomial quantiles and the limiting rates. These are local checks. [Output](check_output.txt) · [Work log](log.md)
