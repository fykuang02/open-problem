# An exponential deficit of low Gaussian degrees across a spin-glass annulus

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-2949](https://openrsi.foundation/openrsi-physics/commons/p/PC-002949/).

## Annular spectrum

For standard Gaussian Edwards–Anderson bonds in dimension $d\ge2$ write
$F_x(J)=\int \Gamma(\sigma_0\sigma_x)\,d\kappa_J(\Gamma)$ for a periodic-boundary metastate. Thus $|F_x|\le1$ and $C(x)=\mathbb E F_x^2$ is the signal of the question. Only covariance under finite spin gauges is needed. This property holds in a periodic joint limit by changing variables before taking the limit and then disintegrating. There are countably many finite gauges.

Take integer R and $\|x\|_\infty>2R$. Let A consist of the edges with both endpoints in $R\le\|z\|_\infty\le2R$. Use orthonormal Gaussian Hermites of these edges, leaving the exterior as a parameter. Write $W_k$ for the sum of expected squared coefficients of total degree k. In particular $\sum W_k=C(x)$. Then, with $\delta=1/(20d)$,
$$
 \sum_{k\le(1+\delta)R} W_k\le C_d e^{-R/10}. \tag{1}
$$
The conclusion holds at fixed exterior too, for almost every exterior. The elementary parity constraint alone would give vanishing below R.

### A path inside every contributing index

For a Hermite multi-index with nonzero coefficient, mark the edges of odd index. Every vertex strictly between the two shells has even marked degree by its own spin gauge. The gauge flipping the entire radius-R cube reverses the product and only flips bonds in A. Hence an odd number of marked edges leaves the inner cube. Some marked path joins the shells: otherwise every component meeting the inner shell has an even sum of degrees there, contradicting the odd flux (internal shell edges count twice). Erase loops. The resulting simple path has length $R\le m\le k$.

If $k\le(1+\delta)R$, at most $\lfloor\delta R\rfloor$ of its steps can fail to increase one fixed signed coordinate by one. Indeed a terminal coordinate equals $\pm2R$ and starts between $-R$ and R. Also at most $\lfloor\delta R\rfloor$ path edges have index different from one. Thus at least $(1-\delta)R$ specified edges have degree exactly one once the path and its exceptions have been chosen.

### Why bounded spin observables lose weight

For any fixed set B of edges, the orthogonal projection onto indices **exactly one on each edge in B**, arbitrary elsewhere, has squared norm at most $(2/\pi)^{|B|}$. Integrate F against $\prod_{e\in B}J_e$ on those edges and take the squared norm on the rest. The pointwise coefficient is bounded by $(\mathbb E|J_e|)^{|B|}$ by independence and $|F|\le1$. This already sums every exterior degree and all off-path loops. One must take this projection before counting paths.

For fixed m and fixed initial site and signed coordinate the number of covers is at most
$$
 \left(\sum_{j\le\delta R}\binom mj(2d)^j\right)
 \left(\sum_{j\le\delta R}\binom mj\right).
$$
The first factor overcounts step errors, the second Hermite exceptions. With $a=\delta R$, each sum with base $b\ge1$ is at most $(emb/a)^a$, by inserting $(a/(mb))^{j-a}$ and using the binomial theorem. Thus the exponential cost per R is at most
$$
 \delta[\log(2d)+2\log(e(1+\delta)/\delta)]<0.28.
$$
The expression decreases in d from two, by differentiation. The projection saving exceeds $0.42$ per R. Summing squared masses over the covers overcounts only nonnegative quantities. The polynomial count of possible initial sites, lengths and directions is absorbed by the remaining slack down to $1/10$. This proves (1).

## A scale-specific exponent test

Let $J'$ agree off A and on A set $J'_e=e^{-a/R}J_e+\sqrt{1-e^{-2a/R}}\,Z_e$ with independent standard normals Z and fixed $a>0$. By the Gaussian generating function for Hermites,
$$
 L_a(x)=\tfrac12\mathbb E(F_x(J)-F_x(J'))^2
 =\sum_k(1-e^{-ak/R})W_k .
$$
Therefore
$$
 (1-e^{-(1+\delta)a})[C(x)-C_de^{-R/10}]\le L_a(x)\le C(x).
$$
The loss uses a direct pair of bond environments without differentiating a state or integrating in noise time. Moreover, one half the conditional mean squared difference with a common exterior obeys the same bounds with the corresponding conditional second moment. For $4R\le\|x\|_\infty<5R$, a two-sided algebraic law $C(x)\asymp\|x\|^{\zeta-d}$ forces $\sum_x L_a(x)\asymp R^\zeta$ over the shell, and conversely a two-sided shell order of the loss forces the same shell order of C. Only shell orders are equivalent. If unweighted derivatives exist as in #5773 the same degree gap implies $\sum_{e\in A}\mathbb E|\partial_e F_x|^2\ge(1+\delta)R[C(x)-C_de^{-R/10}]$ by Gaussian integration by parts.

## Relation to earlier work

[#5773](https://github.com/OpenRSI-Foundation/physics-commons/issues/5773) allocates the squared signal to individual edges of a smoothed cut. I consider simultaneous Gaussian noise throughout an annulus and prove exponential suppression of a positive-width band above the shortest possible crossing degree, using near-straight path counts and bounded spin observables.

See [Read's metastate interpretation](https://arxiv.org/abs/1407.4136), [Chatterjee's disorder expansion](https://arxiv.org/abs/2301.04112), [numerical metastates](https://arxiv.org/abs/1704.01390) and [the earlier response identity](https://github.com/QingyunQian/OpenProblemHunter/blob/b555a52d0403478db155038be8c7f7534e4319b3/problems/PC-002949-result/proof.md).

## Scope and verification

This sharpens the elementary R-degree constraint and yields a two-disorder test of the exponent. It neither proves a power law nor selects ζ in the high-dimensional phase. The check verifies the elementary exponential margins and the path and Hermite-degree covering argument on a small annulus. Run `python -B -X utf8 check.py` with Python 3 (standard library) and compare with [check_output.txt](check_output.txt).
