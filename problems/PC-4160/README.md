# PC-4160 · Arbitrarily sparse interaction shapes still suffice for the cascade argument

Feng-Yuan Kuang (Huazhong University of Science and Technology) · AI-assisted research with OpenAI Codex

**Proposed extension.** [PC-4160](https://openrsi.foundation/openrsi-physics/commons/p/PC-004160/) has an [accepted solution by D. Titov](https://github.com/OpenRSI-Foundation/physics-commons/issues/1810). The pressure argument there uses nondegenerate Gaussian components on all finite clusters. [PC-7387 #9046, §§1–5](https://github.com/fykuang02/open-problem/blob/3a71890227962ab04405d57bed4859b1e19d9446/problems/PC-7387/README.md) allows infinite supports on all clusters above a fixed cardinality. Here even the **total** number of required interaction shapes through diameter $R$ can grow more slowly than any prescribed divergent scale. The diameter and cardinality are still unbounded. This gives no result for nearest-neighbor disorder alone.

## Model and result

Work at positive finite temperature with stationary independent couplings indexed by finite nonempty subsets of $\mathbb Z^d$, $d\ge1$, and $\sum_{A\ni0}\mathbb E|J_A|<\infty$. Use a translation-covariant metastate covariant under finite coupling replacements, indecomposable for these actions, as in [Read, §§II, IV and VI](https://arxiv.org/abs/2406.13071). We consider the no-global-spin-flip setting. Shapes are translation classes. A shape is available if its coupling law has infinite support. Unavailable shapes may, in particular, have identically zero couplings.

For every nondecreasing $g:\mathbb N\to[0,\infty)$ tending to infinity, one can prescribe a set $\mathcal S$ of shapes such that
$$
 \#\{A\in\mathcal S:\operatorname{diam}_\infty A\le R\}\le g(R)
$$
for every $R$ and the following implication holds. If every shape in $\mathcal S$ is available, then any normalized summable positive mixture $R_{ab}$ of **all** cluster overlaps satisfies the full Ghirlanda–Guerra identities. Thus the sampled total-overlap array is ultrametric and has the limiting Ruelle cascade law for its averaged pair marginal. At a typical fixed disorder this statement includes the draw of the Gibbs state from its metastate before taking replicas. The conclusion does not assert a deterministic overlap distribution conditional on a particular Gibbs state.

Only coupling supports are prescribed. For example, enumerate $\mathcal S$ and give the $i$th shape independent centered Gaussian couplings of standard deviation $2^{-i}/(|A_i|+1)$ at every translate. All others may be zero, with an optional deterministic uniform field. The required summability holds since a shape has $|A_i|$ translates containing zero. The theorem does not assert the existence of a nontrivial glass phase for this example.

## 1. A sparse family visible to every power

Represent each shape by a set containing zero. Enumerate them once. At stage $m\ge2$ take the first $m$ representatives, all contained in $[-b_m,b_m]^d$ for some $b_m$. Use $B_m=[-m,m]^d\cap\mathbb Z^d$. For each $2\le p\le m$ include the shapes of all unions
$$
 \bigcup_{j=0}^{p-1}(jD_m e_1+z_j+X_j),
 \qquad z_j\in B_m,\quad X_j\text{ among the first }m. \tag{1}
$$
There are at most $H_m=\sum_{p=2}^m(m|B_m|)^p$ candidates before identifying translations. Choose an integer $r_m$ greater than the preceding stages' maximum diameter, with $g(r_m)\ge\sum_{i=2}^m H_i$. Then take $D_m>r_m+2(m+b_m)$. All pieces of a union are disjoint and its diameter exceeds $r_m$. Counting by the latest stage that contributes up to $R$ proves the claimed bound. The omission of $p=1$ is essential for sparsity.

For configuration replicas $s,t$, write $s_X=\prod_{i\in X}s_i$ and let
$$
 W_{m,j}(s,t)=\sum_{X\le m}\frac{a_X}{\sum_{Y\le m}a_Y}
 \frac{1}{|B_m|}\sum_{z\in B_m}s_{X+z+jD_m e_1}t_{X+z+jD_m e_1}.
$$
The notation $X\le m$ refers to the enumeration. Each $W$ is a Gram kernel with diagonal one. For fixed $p\ge2$ form
$$
 C_{m,p}=\prod_{j=0}^{p-1} W_{m,j}.
$$
This too is a Gram kernel with diagonal one. Expanding the product gives a convex combination of $s_A t_A$ on precisely the allowed unions, since the pieces are disjoint. A Gaussian field with this covariance can therefore be realized by a finite linear combination of the available spin monomials with independent Gaussian coefficients.

## 2. Why separation needs no mixing assumption

Under the joint stationary law of disorder, Gibbs state and replicas, $W_{m,0}$ converges almost surely and in $L^1$ to the total overlap $R$. This follows by the pointwise spatial ergodic theorem shape by shape and a summable tail estimate. Choose the centered-limit version set to zero on failure. This version is invariant under every common translation, including the $m$-dependent translations in (1). It also ignores finite changes to either configuration. Conditional on two pure labels, the product tail is trivial, so the limit equals the corresponding spatial average of the products of pure-state spin expectations, as in [#9046 §1](https://github.com/fykuang02/open-problem/blob/3a71890227962ab04405d57bed4859b1e19d9446/problems/PC-7387/README.md). Use diagonal one for configuration arrays.

By stationarity, for each $m,j$ we have exactly
$$
 \mathbb E\langle |W_{m,j}-R|\rangle=\mathbb E\langle |W_{m,0}-R|\rangle .
$$
Consequently $\mathbb E\langle |C_{m,p}-R^p|\rangle\le p\,\mathbb E\langle|W_{m,0}-R|\rangle\to0$. This uses no independence between separated windows. A diagonal subsequence gives almost sure convergence for every fixed $p$ and all distinct replica indices at once, by choosing the first-window errors summable. It gives conditional almost sure convergence for almost every sampled state by Fubini. In addition for every fixed translation $u$,
$$
 \sup_{s,t}|C_{m,p}(\tau_u s,\tau_u t)-C_{m,p}(s,t)|
 \le p\, |(B_m+u)\triangle B_m|/|B_m|\longrightarrow0. \tag{2}
$$
The displacement $D_m$ does not enter the boundary loss.

## 3. Transfer of the pressure argument

We use the pressure argument of [#1810](https://github.com/DTitovAI/physics-commons-research/blob/81a807e6c79fca784985d2a62eed4132505c4ea3/pc-4160-overlap-pressure/proof.md) in the kernel version of [#9046 §§1–5](https://github.com/fykuang02/open-problem/blob/3a71890227962ab04405d57bed4859b1e19d9446/problems/PC-7387/README.md). Here are the details that matter when supports are sparse.

1. For a bounded test of finitely many limiting overlaps, the conditional expectation given the disorder, integrating the metastate, is translation invariant and hence constant almost surely by product ergodicity. Finite replacement covariance gives the same identity after tilting the Gibbs state by any finite linear combination of available monomials. Indeed it holds for almost every replacement coupling and extends one coordinate at a time by real analyticity. For a shift $v$, the tilt up to normalization is $1+t s_A$ with $t=\tanh(\beta v)$. The denominator $1+t\Gamma(s_A)$ stays uniformly positive even at $t=\pm1$ at fixed typical disorder. A one-site DLR bound at $i\in A$ gives a positive lower probability of each sign uniformly over Gibbs states because $\sum_{B\ni i}|J_B|<\infty$. The same holds after other fixed finite shifts. This permits infinite supports accumulating only at the transformed endpoints. No shift of a missing interaction is used.
2. Use the subsequence from §2, fix $p$, and apply successive independent fields of covariance $C_{m,p}$. For a fixed number $k$ of fields of unit variance, the product density of $b$ tilted replicas has second moment over the fields at most $\exp(8kb^2)$ by Jensen applied to the log normalizer and the unit diagonal. Thus convergence to the limiting power transfers to the tilted replicas. Each block of fresh log-normalizer increments has a common limiting law independent of its starting position. Indeed one can approximate each fresh integral by the same $K$ empirical configurations from the pre-block state. For a sum of $\ell$ fresh fields the mean squared error before taking logs is at most $e^{2\ell}/K$. The logs have bounded fourth moments by Jensen below and the first moment of the integral above. At fixed $K$ the Gaussian evaluations depend only on the replica covariance matrix, whose limiting law is unchanged by step 1. This is the stationary increment reduction of #9046 §2.
3. For fixed $n$ let $F_{m,n}$ be the mean over fields of the log integral of their $n$-step sum against $\Gamma$. Conditional covariance convergence and the same empirical approximation give a limit $F_n$ in $L^2$. By Jensen, $\|F_n/n-F_l/l\|_2$ is bounded by the $L^2$ distance of the corresponding averages of the limiting stationary increments. This tends to zero by the mean ergodic theorem. The resulting limit is invariant under a fixed local tilt, which changes $F_{m,n}$ by at most the oscillation of the tilt. It is translation invariant because Gaussian interpolation bounds the change in $F_{m,n}/n$ by half of (2). Taking iterated limsups along an almost surely convergent subsequence of $n$ gives an invariant version. Indecomposability makes it a constant $c_p$.
4. As in #9046 §§3–4, stationarity gives $\mathbb E F_n=nc_p$. The mean limiting log integral is additive in the probe variance by concatenating two fields and applying steps 1–2. It lies between zero and half the variance, so the rate at variance $x^2$ is $x^2c_p$. Gaussian Poincaré gives variance at most $x^2/n$ over the fields for $n^{-1}\log\Gamma(e^{x\sqrt n g_m})$, for one field $g_m$ of covariance $C_{m,p}$. Consequently under the tilt at $x=1$, $g_m(s^1)/\sqrt n$ converges in annealed $L^1$ to $2c_p$ in the successive limits. This uses the exponential tail estimates at $x=1\pm h$ in #9046 §4, which require only the diagonal bound. Gaussian integration by parts at fixed $n$ now involves exactly $C_{m,p}$ and its unit diagonal. Step 2 replaces its off-diagonal entries by $R^p$, and step 1 removes the tilt. Taking the test one first gives $2c_p=1-\mathbb E\langle R_{12}^p\rangle$.

For every bounded overlap test $f$ of $b$ replicas the resulting equality is
$$
 b\,\mathbb E\langle fR_{1,b+1}^p\rangle
 =\mathbb E\langle f\rangle\,\mathbb E\langle R_{12}^p\rangle+
 \sum_{j=2}^b\mathbb E\langle fR_{1j}^p\rangle .
$$
Only $p\ge2$ was used. The polynomials $x[1-(1-x^2)^k]$ contain no linear term and converge uniformly to $x$ on $[-1,1]$. Constants satisfy the identity automatically. Polynomial approximation gives the full identities and [Panchenko's theorem](https://arxiv.org/abs/1112.1003) gives ultrametricity. The finite rounding and cascade reconstruction argument in [#9046 §4](https://github.com/fykuang02/open-problem/blob/3a71890227962ab04405d57bed4859b1e19d9446/problems/PC-7387/README.md) then applies without change. Product ergodicity identifies this law also at almost every fixed disorder by using a countable determining family.

## Checks

Run **python -B -I -X utf8 check.py** for exact tests of sparse-shape counting, tensor expansion and the missing-power approximation. [Output](check_output.txt) · [Public work record](log.md). These checks do not establish an infinite-volume Gibbs-state classification by simulation.
