# PC-15442 · Retaining the random star denominator excludes imbalance through squared scale 0.58

**Partial theorem.** For independent symmetric unit bonds on any finite simple graph of maximum degree $\Delta\ge2$, at zero field, the disorder-averaged spin-glass susceptibility in every row obeys
$$
 \sup_x\sum_y\mathbb E\langle\sigma_x\sigma_y\rangle^2
 \le 1+500\big((\cosh 2\beta)^\Delta-1\big)
 \qquad\text{if }(\Delta-1)\beta^2\le29/50 .
$$
Consequently in the [periodic-limit problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015442/) there is almost surely **no infinite-blue density imbalance** when $(2d-1)\beta^2\le0.58$. This does not rule out simultaneous percolation. Whether there is an ordered temperature in any finite dimension remains open.

The recursion is based on [Pei, Proposition 5.1, equations (31)–(34)](https://arxiv.org/pdf/2609.22301). The earlier sufficient condition $(\cosh 2\beta)^{\Delta-1}<3$ gives limiting squared scale $\tfrac12\log3=0.549306\ldots$. Retaining part of the random denominator, via a degree-one and degree-three Walsh test, gives a dimension-uniform improvement at large degree. At small degree either finite-degree criterion may be used. For the interpretation of the observable see also [Pei, blue-density equivalence](https://peabrane.github.io/files/papers/blue-cluster-density-imbalance-characterizes-overlap-order-in-the-edwards-anderson-spin-glass.html).

## 1. A deterministic inequality inside the sign average

Remove vertex $u$ of current degree $k$. Fix all remaining bonds and denote the remaining spin expectation by $\mu$. Let $\epsilon$ be the independent fair signs of the removed star and $X_i$ its neighboring spins. For any spin monomial $Y$ on the remaining graph,
$$
 \langle \sigma_u Y\rangle=\frac{N}{D},\qquad
 N=\mu(Y\sinh(\beta\epsilon\cdot X)),\quad
 D=\mu(\cosh(\beta\epsilon\cdot X)).
$$
Take Walsh norms over $\epsilon$, and denote degrees one and three of $N$ by $N_1,N_3$. For $k\ge3$ define
$$
 m=1-2/k,\qquad a=k\beta^2,\qquad B=1+2/m^2+1/(ma).
$$
Then for $\beta>0$,
$$
 \mathbb E_\epsilon(N/D)^2
 \le \|N\|_2^2-
 B^{-1}\left(\|N_1\|_2-\sqrt{2}\|N_3\|_2/m\right)_+^2.                 \tag{1}
$$

To prove it put $C=\mu(XX^T)/k$, a positive semidefinite matrix with diagonal $1/k$ and trace one. Set $T=\epsilon^TC\epsilon$. Since $D\ge1+aT/2$, the weight $w=1-D^{-2}$ satisfies $w\ge aT/(1+aT)$. Write $N_1=t\cdot\epsilon$ and choose
$$
 s=(mI+2C)^{-1}t,\qquad g=T(s\cdot\epsilon).
$$
The degree-one projection of $g$ is precisely $N_1$ by $\epsilon_i^2=1$. Its only other part is cubic, with coefficients $2(s_i C_{jl}+s_j C_{il}+s_l C_{ij})$ on distinct unordered triples. Extending the sum of squares from distinct ordered triples to all ordered triples gives
$$
 \|g_3\|_2^2\le 2\operatorname{tr}(C^2)\|s\|^2+4\|Cs\|^2
 \le (2/m^2)\|t\|^2.
$$
The second inequality follows eigenvalue by eigenvalue from $2+4\lambda^2\le2(m+2\lambda)^2/m^2$ for $\lambda\ge0$. Also $\mathbb E_\epsilon T(s\cdot\epsilon)^2=s\cdot t\le\|t\|^2/m$. Thus
$$
 \mathbb E_\epsilon(g^2/w)
 \le \mathbb E_\epsilon g^2+a^{-1}\mathbb E_\epsilon T(s\cdot\epsilon)^2
 \le B\|t\|^2,
$$
with the zero-over-zero contribution assigned zero. Cauchy–Schwarz using the weights $w,w^{-1}$ and $\mathbb E_\epsilon Ng\ge\|t\|^2-\|N_3\|_2\|g_3\|_2$ proves (1). For $t=0$ use $D\ge1$. No independence of neighboring spins was required.

## 2. Closing the odd-set recursion

On an induced graph $H$ obtained by deleting a nonempty set of vertices from the original graph, consider odd sets $S$ all of whose sites are adjacent to a deleted vertex in the original graph. Let $M$ be the maximum of
$$
 R_H(S)=\sum_{v\in H}\mathbb E\langle\sigma_{S\triangle\{v\}}\rangle_H^2,\qquad
 \sigma_A=\prod_{i\in A}\sigma_i ,
$$
over these pairs, taking $M=0$ if empty. Remove $u\in S$, so $k\le\Delta-1$. The $v=u$ term costs at most one. For all others apply (1) with $Y=\sigma_{(S\setminus\{u\})\triangle\{v\}}$. The Walsh coefficient indexed by an odd subset $A$ of star edges is
$$
 (\sinh\beta)^{|A|}(\cosh\beta)^{k-|A|}
 \mu(Y\prod_{i\in A} X_i).
$$
The updated odd set toggles the corresponding neighbors in $S\setminus\{u\}$, preserving the adjacency condition. Thus if $U_j$ is the sum of $\|N_j\|_2^2$ over $v\ne u$, averaged over the exterior disorder, then
$$
 U_j\le w_j M,\qquad w_j=\binom{k}{j}(\sinh\beta)^{2j}(\cosh\beta)^{2k-2j}.
$$
Use the reverse triangle inequality in the direct sum over $v$ and exterior bonds, or equivalently $\|N_1\|_2\le(\|N_1\|_2-\sqrt2\|N_3\|_2/m)_++\sqrt2\|N_3\|_2/m$ pointwise. The total saving is at least $(\sqrt{U_1}-\sqrt{2U_3}/m)_+^2/B$. The total upper bound after subtracting it is nondecreasing in every $U_j$, by differentiation in $U_1$ using $B\ge1$ and directly for $U_3$. Hence
$$
 R_H(S)\le1+M F_k,\qquad
 F_k=\frac{(\cosh 2\beta)^k-1}{2}
 -\frac{w_1}{B}
 \left(1-\frac{\sqrt{(k-1)(k-2)}\,\tanh^2\beta}{\sqrt3\,m}\right)_+^2 .
$$
Omit the subtraction for $k<3$. Section 3 shows $F_k\le0.999$ for $k\beta^2\le0.58$, giving $M\le1000$. At the initial vertex use only $D\ge1$ and the updated sets above. This proves the stated row bound. The zero-temperature-parameter case $\beta=0$ is immediate from independence.

For each periodic limit, any finite partial row sum of $\mathbb E_\nu q_0q_x$ obeys the same estimate by local convergence, with nonnegative entries by finite-volume replica independence. Therefore the variance of a box average is bounded by the row bound divided by its volume. The ergodic theorem gives $Q=0$ almost surely and the cited blue result gives $D_+=D_-$ almost surely. This step does not posit independence of replicas in an infinite-volume mixture.

## 3. Uniform degree and temperature certificate

The rational part of [check.py](check.py) uses two estimates on each degree interval $l\le k\le r$ and $a=k\beta^2\in[p,q]$.

* The positive term is increasing in $a$ and, at fixed $a$, in $k$. The latter follows because $\log\cosh(x)/x^2$ decreases, by integrating the decreasing ratio $\tanh x/x$. At the finite endpoint $r$, bound $\cosh(2\sqrt{q/r})$ by $1+2q/r+(2q/r)^2/(6(1-2q/(15r)))$ by summing the geometric majorant after the fourth power. For $r=\infty$ use $\exp(2q)$ and the corresponding Taylor tail.
* For $l\ge3$ and $p>0$, use $w_1\ge p(1+p/l)^{l-1}$ from $\sinh\beta\ge\beta$ and $(\cosh\beta)^2\ge1+\beta^2$. The power increases with $l$ by the usual monotonicity of $(1+p/l)^l$. The subtracted ratio inside the square is at most $q\sqrt{(l-1)/(3(l-2))}$, and $B\le1+2/(1-2/l)^2+1/((1-2/l)p)$. Otherwise omit the saving.

The 15 degree blocks and 10 temperature intervals in the script cover $1\le k<\infty$ and $0\le a\le29/50$. The smallest reported lower bound on $1-F_k$ is $1074/10^6$. The numerical tests following this rational certificate independently average over all sign patterns in stars of degrees 3 to 8. Only the first part establishes the uniform constant.

Run `python -B -I -X utf8 check.py` with NumPy. [Output](check_output.txt) · [Research record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
