# A two-box criterion for sharpness in the bond-diluted XY model

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91591](https://openrsi.foundation/openrsi-physics/commons/p/PC-091591/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with derivation, source comparison, drafting and checks. This is a research note for expert review.

**Claim.** For the model of [Li's proposal #15777](https://github.com/OpenRSI-Foundation/physics-commons/issues/15777), for every $1/2<p<1$,
$$
 0<\beta_{\exp}=\beta_\chi=\beta_{\rm alg}<\infty.
$$
At and above the common inverse temperature the averaged correlation is bounded below by $c_{\beta,p}(1+\|x\|_\infty)^{-8}$ and the susceptibility diverges. The exponent is only a bound. The proof concerns thermal expectations normalized separately for each disorder sample. It gives no fixed-origin quenched divergence assertion.

This addresses the bond question in [Pei, §7](https://arxiv.org/pdf/2609.14201). I use the graph inequalities of [van Engelenburg and Lis, Lemmas 16 and 17](https://link.springer.com/article/10.1007/s00220-022-04550-3) and finiteness of the algebraic threshold as in Pei's Theorem 1.1. The step allowing a finite-size test after disorder averaging is to use the Lieb–Rivasseau bound twice, starting from opposite ends.

## Independent endpoint boxes

Fix $p,\beta$. Write $C_D(x,y)$ for the thermal cosine correlation on a finite free set $D$ with the retained edges inside it. This is exactly the graph XY model on the realized subgraph, with constant coupling on all its edges. Isolated vertices are included. Ginibre's inequality gives nonnegativity and monotonicity in the edges, the volume and $\beta$. Hence the infinite free correlation $C(x,y)$ is the supremum over finite volumes and is translation covariant, and $F(x)=\mathbb E C(0,x)$ is invariant under the square symmetries. All quantities are bounded by one.

For $r\ge1$ integer let $B_r(z)$ be the closed lattice sup-norm box about $z$, and $\partial B_r(z)$ its shell at radius exactly $r$. Put
$$
 S_r=\sum_{u\in\partial B_r(0)}\mathbb E C_{B_r(0)}(0,u),\qquad
 M_r=\sup_{\|x\|_\infty\ge r} F(x).
$$
Then
$$
 M_{2r+1}\le S_r^2,\qquad S_r\le 8r M_r. \tag{1}
$$

To prove the first inequality take $x$ of norm at least $2r+1$ and a finite volume $D$ containing both boxes $B=B_r(0)$ and $B'=B_r(x)$. In the realized graph Lemma 17 cited above bounds a correlation by a sum over inner boundary vertices of a product of a free subgraph correlation and a full graph correlation. Its graph boundary is included in the geometric shell, so we may sum over that shell by positivity. Thus
$$
 \begin{aligned}
 C_D(0,x)&\le\sum_{u\in\partial B} C_B(0,u) C_D(u,x)\\
 &\le\sum_{u\in\partial B}\sum_{v\in\partial B'}
 C_B(0,u) C_{B'}(x,v) C_D(v,u).
 \end{aligned}
$$
Here $u$ lies outside $B'$. Components disconnected in the full graph give zero left side, and the same inequalities apply componentwise. Bound the final full correlation by one **before** averaging. Each remaining factor depends only on edges internal to its own box. These sets of bonds are disjoint even for adjacent boxes, so independence and translation give $S_r^2$. Take the volume limit and supremum. The second inequality in (1) follows by free-volume monotonicity and shell size.

## A dichotomy at each temperature

Define $A_r=256(r+1)^2 M_r$. Then (1) gives
$$
 A_{2r+1}\le (r/(r+1))^2 A_r^2\le A_r^2 .
$$
If $S_r<1/[32(r+1)]$ for just one radius, (1) gives $A_{2r+1}<1$. Starting there at $s=2r+1$ and iterating gives $A_{s_j}\le A_s^{2^j}$ for $s_j=2^j(s+1)-1$. For $s_j\le n<s_{j+1}$ use $M_n\le M_{s_j}$ and $2^j>(n+1)/(2(s+1))$. This yields exponential decay, including the trivial case $A_s=0$. Conversely exponential decay makes $S_r$ smaller than the test threshold for large $r$.

In the absence of exponential decay we consequently have, **at every radius**,
$$
 \sum_{\|u\|_\infty=r} F(u)\ge S_r\ge \frac1{32(r+1)}. \tag{2}
$$
Summing proves susceptibility divergence. We next obtain a pointwise lower bound independently of the summability test.

## Joining and reflecting correlations

For each fixed disorder and vertices $x,y,z$,
$$
 C(x,z)\ge C(x,y)C(y,z).
$$
Work first in finite volume. By global rotation, fix the middle angle $\theta_y=0$, equivalently use angles relative to $y$. The cosine of the endpoint difference is the sum of the products of cosines and of sines. Ginibre's second inequality on the original graph gives
$$
 \langle\cos(\theta_x-\theta_y)\cos(\theta_z-\theta_y)\rangle
 \ge C_D(x,y)C_D(z,y).
$$
For the sine term, condition on all cosines of relative angles. Each sine then has fixed magnitude $b_i$ and a sign. The conditional signs have zero-field Ising weights with couplings $\beta\omega_{ij}b_ib_j\ge0$, since the cosine products are fixed and the single-site reference signs are fair. The middle sine vanishes. Sign correlations are nonnegative, as is immediate by expanding each edge weight as a positive constant times $1+\tanh(J_{ij})s_i s_j$ and summing signs. This proves the inequality, including by a direct check when vertices coincide. Pass to the limit.

Both factors are increasing in the independent retained bonds. Positive association (Harris inequality, or successive one-coordinate conditioning in finite volumes) therefore yields
$$
 F(v+w)\ge F(v)F(w). \tag{3}
$$
In (2) some shell point has correlation at least $1/[256r(r+1)]$. By symmetry take it as $(r,k)$, and reflect to $(r,-k)$. Using (3) gives
$$
 F(2r,0)\ge [256r(r+1)]^{-2}.
$$
Failure of exponential decay implies $\beta>0$, so $F(1,0)>0$ by comparison to a single retained edge (its correlation is positive by pairing opposite cosine values). One more application of (3) handles odd axis distances. Symmetry and $F(0)=1$ give a lower bound $c(1+|n|)^{-4}$ on both axes. Joining the two coordinate vectors proves the exponent eight for all points.

## Thresholds

For fixed $p$ the exponential regime is downward closed by monotonicity and relatively open in $[0,\infty)$ by the strict finite test, since each $S_r$ is continuous as a finite disorder average of finite-volume ratios. It includes zero. The algebraic regime is nonempty by the cited phase-existence result for $p>1/2$, and excludes exponential decay. At every inverse temperature outside the exponential regime, (2) and (3) give both divergent susceptibility and the asserted algebraic bound. Inside it the susceptibility is finite. These facts prove the three threshold identities with the common endpoint in the algebraic regime.
