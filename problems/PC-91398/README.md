# A sublinear logarithmic bond cost at exponential precision for commuting long-range Gibbs chains

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91398](https://openrsi.foundation/openrsi-physics/commons/p/PC-091398/) · [Work summary](log.md) · [Local check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with source comparison, derivation, drafting and verification. This work awaits review.

## A restricted accuracy law

Write $D_\epsilon$ for the MPO cost of PC-91398 at global unhalved trace error $\epsilon$ and put $t=\log(1/\epsilon)$. The original fixed-error upper bound is already claimed by [#14720](https://github.com/OpenRSI-Foundation/physics-commons/issues/14720) and [#15639](https://github.com/OpenRSI-Foundation/physics-commons/issues/15639). I address the gap in the accuracy dependence between fixed sublinear powers and saturation in the [latter theorem and Appendix B](https://github.com/Kelvin-Gong/PC-91398-gibbs-mpo-scaling/blob/242d57b93efbb01b53e7ee63856593dcaf894ced/submission/proof.tex). My lower bound uses its independent-pair test. The new upper bound counts Pauli supports after summing histories.

For the diagonal class, and also the class of pairwise commuting Hamiltonian terms, the following order holds uniformly for $N^{3/4}\le t<\infty$:
$$
 \boxed{\quad
 \sup_H\log D_{\exp(-t)}(H)\asymp
 u\log(eN/u),\qquad u=\min\{N,t/\log N\}.
 \quad}
$$
In particular for $t=cN$ with $c>0$ fixed this is $\Theta_c(N\log\log N/\log N)$. The upper bound supplies a positive trace-one MPO. The lower bound allows arbitrary complex approximants.

A sufficient extension for the upper bound is the following. At each cut separate $H=H_0+V$ into internal terms on both halves and the crossing sum. For every $s\in[0,30]$ suppose that $e^{sH_0}Ve^{-sH_0}$ is in the span of Pauli strings of weight at most $b$ on the shorter half, for one fixed $b$ independent of cut and size. The other half is unrestricted. This includes commuting terms with $b=1$ and also arbitrary noncommuting couplings confined to disjoint fixed-size blocks, together with commuting long-range interactions on separate sites. I do not derive this assumption from power-law decay alone.

For background see [Achutha et al.](https://arxiv.org/abs/2409.02819) and [Yan's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13864). The accuracy theorem in #15639 covers $t\le N^{1-\delta}$ for fixed $\delta>0$ even without commutation and supplies the global purification truncation used below. Its constants depend on $\delta$.

## Upper bound

At every cut $\|V\|\le\sum_{r\le 2N} r^{-1/2}\le 3\sqrt N$. Put $Y=e^{-30H}/\|e^{-30H}\|_2$ with the Hilbert–Schmidt norm. In its numerator use the Duhamel series around $H_0$ with $j$ insertions of $V$ and internal exponentials of lengths $s_i\ge0$ summing to 30. The Hilbert–Schmidt norm of each integrand is bounded by
$$
 \|V\|^j \|e^{-30H_0}\|_2
$$
by Schatten Hölder, assigning exponent $60/s_i$ to each internal exponential and infinity to insertions. By the min-max principle the ratio of this last exponential norm to $\|e^{-30H}\|_2$ is at most $\exp(30\|V\|)$. The normalized tail above degree $d$ has norm at most
$$
 e^{a}\sum_{j>d} a^j/j!,\qquad a=90\sqrt N.
$$
For $d=\lceil16t/\log N\rceil$ and $N$ sufficiently large uniformly in this range, $\log((d+1)/(ea))\ge (\log N)/8$ since $t\ge N^{3/4}$. Bounding the series by twice its first term and using $j!\ge (j/e)^j$ makes the tail at most $2e^{a-2t}\le\epsilon/(8N)$.

Factor $e^{-30H_0}$ to the left of every integrand. This is a product over the cut, and what remains is an ordered product of $j$ conjugated insertions with times in $[0,30]$. On the shorter side, each product through degree $d$ lies in a common linear space of dimension at most
$$
 M=\sum_{l=0}^{\min(N,bd)}3^l\binom Nl
$$
before the same left multiplication. Integrating does not increase this dimension. This proves a cut rank bound without counting time nodes or ordering multiplicities. Large norms after conjugation cause no loss as the error bound preceded this factorization.

For each cut let $P_i$ be the orthogonal projection in the vectorized operator space onto the first at most $M$ **left** Schmidt vectors of $Y$, extended by identity. Thus $\|(I-P_i)Y\|_2\le\epsilon/(8N)$. The product $P_1\cdots P_{2N-1}Y$ has rank at most $M$ at all cuts since the projections act from right to left, and error at most $\epsilon/4$ by telescoping. Normalize it to $Z$ of unit Hilbert–Schmidt norm, at error at most $\epsilon/2$. Then $ZZ^*$ has trace distance in the stated norm at most $\epsilon$ from $YY^*$ by Hölder and MPO bond at most $M^2$. For $bd\le N/2$ the binomial estimate $\log M\le\log(bd+1)+bd\log(3eN/(bd))$ suffices. Otherwise $M\le4^N$ and $u\gtrsim_b N$.

## Matching lower bound

Take only $-N^{-3/2}Z_iZ_{N+i}$ for $1\le i\le N$. For each weight $k$ index the two sides by $k$-subsets and test the products of Pauli $Z$ on those subsets. The exact correlation matrix is $\lambda^k I$ with $\lambda=\tanh(60N^{-3/2})\ge N^{-3/2}$ for large $N$. A bond-$D$ operator produces a matrix of rank at most $D$ by linearity on each half. Entry errors are at most $\epsilon$ by trace duality.

Set $k=\lfloor u/4\rfloor$. Then $\binom Nk\epsilon\le N^k\epsilon\le e^{-3t/4}$ while $\lambda^k\ge e^{-3t/8}$. The error operator norm is strictly below the diagonal, forcing full rank. Thus $\log D\ge k\log(N/k)\gtrsim u\log(eN/u)$. This reuses the band test of Gong, with the cutoff retained as a function of $t$.

The script checks rank support and correlation formulas on small independent pairs and the asymptotic inequalities at sample log sizes.
