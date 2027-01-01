# PC-91705 · A sharp slow-refresh window for radial speed on a regular tree

The monotonicity in [Xiaotian Li's question](https://github.com/OpenRSI-Foundation/physics-commons/issues/17965) is already claimed in [Denis Titov, #18119](https://github.com/OpenRSI-Foundation/physics-commons/issues/18119). I use his single-cut formula, reviewing its proof for normalization. The contribution here is the **order of the speed across the critical window**.

Write $d\ge3$, $b=d-1$, $m=bp$, $\delta=m-1$, $a=\mu^{1/4}$. For $|\delta|\le1/8$ and $0<a\le1/8$ I obtain
$$
 v_d(p,\mu)\asymp_d
 \begin{cases}
 \mu/|\delta| &\delta<-a,\\
 \mu^{3/4}&|\delta|\le a,\\
 \delta^3&\delta>a .
 \end{cases}
 \tag{1}
$$
The constants are uniform in both parameters. In particular $v_d(1/b,\mu)/\mu$ diverges as $\mu^{-1/4}$. I make no claim about a limiting prefactor.

[Gu et al.](https://arxiv.org/pdf/2407.15079) give the speed law, bounds in three regimes and discuss the critical exponent in §6. [Zuo and Peres](https://arxiv.org/pdf/2612.47879) obtain the same window exponents for diffusivity in high-dimensional Euclidean lattices. That result motivates this scale. Here I average flows over many generations for the lower bound. The upper bound flattens the shorter open branch, spreading the change of potential along surviving paths when both branches are long.

## 1. Cut formula

Fix an edge $e=oz$ and put $h=0$ on the $o$ side and $h=1$ on the $z$ side. Let $\eta$ have the product Bernoulli law. Vertex norms use counting measure times this law. Write
$$
 \mathcal E(g)=\mathbb E\sum_{xy}\eta_{xy}(g_x-g_y)^2,\qquad
 I(u)=\sum_{x,S}|S|\,|\widehat u_x(S)|^2,
$$
counting each edge once, with Fourier coefficients in orthonormal products of $(\eta_f-p)/\sqrt{p(1-p)}$ over finite edge sets $S$. The infimum is over square-summable $u$ with $I(u)<\infty$. The [cut formula, §3 of #18119](https://github.com/DTitovAI/physics-commons-research/blob/c7ac0172d92ab30695b03fbd0358d3e726ceac14/pc-91705/proof.md) is
$$
 v_d(p,\mu)=\inf_u\{\mathcal E(h+u)+d\mu I(u)\}.
 \tag{2}
$$

Here is a verification. The negative generator $H$ of the joint process has form $\mathcal E/d+\mu I$, by symmetry of the walk rates and the action of resampling on the product basis. The walk part is bounded by 2 in operator norm, so the product resampling generator plus this bounded perturbation gives the reversible semigroup (also seen by conditioning on the rate-one attempts). For $\bar u=\mathbb E u$, the bare tree gap $d-2\sqrt b>0$ follows by orienting toward an end and applying Cauchy–Schwarz to the sum of parent-child products. Thus
$$
 p(d-2\sqrt b)\|\bar u\|^2\le 2\mathcal E(u)+4d I(u),
 \qquad \|u-\bar u\|^2\le I(u).
 \tag{3}
$$
Indeed $\mathcal E(\bar u)=p\sum_{xy}(\bar u_x-\bar u_y)^2$ and the unweighted edge form is bounded by $2d$. Hence $H$ has a gap for fixed $p,\mu>0$.

Put $f=\eta_e(\mathbf1_o-\mathbf1_z)$ as a vector on vertices. The expected radial drift from the equilibrium start at $o$ is $p-2F(s)$ at time $s$, where $F(s)=\mathbb E_o[\eta_e(0)h(X_s)]$. For each endpoint $x$ reverse the joint transition from $o$ to $x$ by symmetry and interchange $o,x$ by an automorphism reversing their geodesic. The fraction of open edges around $x$ thus becomes the initial fraction around $o$, giving $p$ after summation. An inward edge at $x\ne o$ becomes the first edge toward $x$ at $o$. Summing over $x$ and averaging over the $d$ neighbor choices gives $F(s)$.

Compensating crossings of $e$ gives $P_s h-h=d^{-1}\int_0^s P_r f\,dr$ with $P_r=e^{-rH}$. This difference is square-summable even though $h$ is not. Its inner product with $f$ equals $2F(s)$ by reflection across $e$. Averaging the drift and using the gap gives $v=p-\langle f,H^{-1}f\rangle/d$. The speed law in [Gu et al., (1.2)](https://arxiv.org/pdf/2407.15079#page=2) passes to expectations by the Poisson attempt bound. Expanding (2) gives $p-2\langle f,u\rangle+d\langle u,Hu\rangle$ in form notation. Minimization proves (2).

## 2. Generations

Remove $e$. The open clusters of its endpoints in their respective halves are independent Galton–Watson trees with offspring $\mathrm{Bin}(b,p)$, independent of $\eta_e$. Write $Z_j$ for a generation count and $s_j=\Pr(Z_j>0)$. For $j\le2R$ when $R|\delta|\le1$,
$$
 \mathbb E Z_j=m^j\asymp 1,\qquad
 \mathbb E Z_j^2\le C(1+j),\qquad s_j\le C/(1+j).
 \tag{4}
$$
Conditioning on each generation gives
$\mathbb E(Z_j/m^j)^2=1+\operatorname{Var}(Z_1)m^{-2}\sum_{i=0}^{j-1} m^{-i}$.
For survival, $s_{j+1}=1-(1-ps_j)^b\le m s_j-c s_j^2$ by uniform strict concavity on $[0,1]$. Taking reciprocals and iterating proves (4). If $\delta<0$, the survival bound holds at every depth and $s_j\le m^{j-\lfloor j/2\rfloor}s_{\lfloor j/2\rfloor}$.

## 3. Lower bound by paths with distributed endpoints

For integer $R\ge2$ with $R|\delta|\le1$ put a random mass on each side
$$
 w_x=\frac{\mathbf1_{\{\text{root connected to }x\}}}{R m^j}
 \quad\text{at depth }R\le j<2R,
 \qquad W=\sum_x w_x .
$$
Use zero mass elsewhere. Then $\mathbb E W=1$ and $\mathbb E W^2\le CR$. For each left-right pair send mass $\eta_e w_x w_y/p$ along its unique path oriented rightward. Write $J$ for the edge loads. All loads are on open edges and the expected total crossing of $e$ is 1. We have
$$
 \mathbb E\sum_f J_f^2\le C R^3.
 \tag{5}
$$
The central edge costs at most $CR^2$. At level $i\ge1$, the descendant mass below a vertex (including itself) is its connection indicator times $m^{-i}$ times a sum of at most $R$ normalized descendant counts divided by $R$. That average is independent of the indicator and has second moment at most $CR$. Summing squared subtree masses over level $i$ costs at most $CR m^{-i}$ in expectation. The opposite total mass squared and central mark cost at most another $CR$ independently. There are fewer than $2R$ levels per side.

Let $G_x=(\eta_e/p)w_x W_{\rm opposite}$ be the unsigned endpoint loads. Then
$$
 \sum_x\mathbb E G_x^2\le C,\qquad
 \sum_x(\mathbb E G_x)^2\le C b^{-R},\qquad
 \sum_{x,S\ne\varnothing}\frac{|\widehat G_x(S)|^2}{|S|}\le C/R.
 \tag{6}
$$
The first sum is at most $CR\,R^{-2}\sum_{j=R}^{2R-1}m^{-j}$ per side. Each mean on the support is $1/(R b^j)$. For the last sum the endpoint path indicator is a product of $j$ independent openings, independent of the opposite and central factors. Under squared Fourier weight divided by the squared norm, the number $K$ of selected path edges has law $\mathrm{Bin}(j,1-p)$ since the constant and centered coefficients of one indicator have squared weights $p^2,p(1-p)$. Additional coordinates can only increase the degree. Use $\mathbf1_{|S|>0}/(|S|\vee1)\le2/(K+1)$ and $\mathbb E[1/(K+1)]\le 1/((j+1)(1-p))$.

Sum increments of $h+u$ along the weighted paths. The contribution of $h$ in expectation is 1. By Cauchy–Schwarz, (5) bounds the absolute expected full increment by $CR^{3/2}\mathcal E(h+u)^{1/2}$. By (6) the signed endpoint errors from $u$ are bounded by $C R^{-1/2} I(u)^{1/2}+C b^{-R/2}\|\bar u\|$. By (3) and $\mathcal E(u)\le2\mathcal E(h+u)+2p$, absorb the exponentially small constant into the left side for large $R$. Therefore
$$
 v_d(p,\mu)\ge c/(R^3+1/(\mu R)).
 \tag{7}
$$
Taking $R=\lfloor1/\max(|\delta|,a)\rfloor$ gives the critical and subcritical lower bounds near zero. For bounded $R$ use $v\ge c\min(1,\mu)$. Indeed the unweighted energy of $h+\bar u$ has positive infimum. Otherwise the tree gap applied to differences of a minimizing sequence gives an $\ell^2$ limit of the corrections with $h+\bar u$ constant, impossible on two infinite halves. Apply the triangle bound of (3) to $h+\bar u$ to conclude.

For $\delta>0$ use a single generation $j$ on each side, with mass per connected vertex $m^{-j}$. Now normalized counts have second moment at most $C/\delta$ at every depth. The calculation of (5) gives a bound $C\delta^{-2}\sum_{i\ge0}m^{-i}\le C'\delta^{-3}$. The endpoint squared norms sum to at most $C m^{-j}/\delta$, so for each fixed admissible $u$ the endpoint error vanishes as $j\to\infty$. This proves $v\ge c\delta^3$.

## 4. Upper bound by flattening one side

Let $R\ge 4$ and $l=\lfloor R/2\rfloor$. On both sides cap cluster heights at $R$. If $e$ is closed take $u=0$. Otherwise select the side of smaller capped height, breaking ties to the left. Support $u$ only on its root cluster. Use sign $+$ on the left or $-$ on the right with the following magnitudes.

* If the chosen height is less than $R$, use 1 everywhere on the selected cluster.
* If both reach $R$, mark vertices in that cluster having a descendant at depth $R$, counting themselves if at that depth. At $x$ use $1-j(x)/l$ where $j(x)$ is the depth of the deepest marked ancestor of $x$ of depth at most $l$, including $x$ if eligible. The root qualifies. Every connected vertex at depth at least $R$ has value zero.

This is a finitely supported cylinder correction. The cut edge costs zero. An open side edge costs only when both heights reach the cap and its child is marked at a depth $1\le i\le l$. In that case its squared difference is $l^{-2}$. By independence of the halves and branching,
$$
 \mathcal E(h+u)\le l^{-2}s_R\sum_{i=1}^l m^i s_{R-i}\le C R^{-3}
 \tag{8}
$$
when $R|\delta|\le1$. The last bound also holds at every $R$ when $\delta<0$.

### Cost of refreshing the selected side

Write $\eta^{f,0}$ for deleting an open edge $f$. The product variance identity gives
$$
 I(u)=(1-p)\mathbb E\sum_{x,f: \,\eta_f=1}
             |u_x(\eta)-u_x(\eta^{f,0})|^2 .
$$
For a fixed vertex $x$ at depth $k<R$, let $H'$ denote the opposite capped height **before** deletion. The number of deletions affecting $u_x$ is bounded by
$$
 5(H'+1)\mathbf1_{\{x\text{ connected on its side},\,k\le H'\}} .
 \tag{9}
$$
Indeed if its value is nonzero before or after deletion, the path to it was open and its depth cannot exceed the original opposite height. Now count possible changes.

1. The cut itself and the path to $x$ account for at most $1+k$ edges.
2. A switch away from the chosen side of $x$ requires lowering the opposite capped height. The deleted edge must lie on one fixed witnessing path of length $H'$ there. A switch to the side of $x$ requires reducing its own height to at most $H'$. If initially higher, the first $H'+1$ steps of one witnessing path must be hit. If initially tied, the height must strictly drop, so one path of length $H'$ suffices. Only one switch direction is relevant for the given configuration.
3. If selection stays with $x$ and it remains connected, the flat case cannot change. In the tapered case $H'=R$. Deletion can only remove marked ancestors. Choose a path to depth $R$ witnessing the deepest eligible one. Unless this path is hit, the same depth remains eligible and the taper cannot change, including when checking for a transition to the flat rule.

This proves (9). Since changes are at most one in magnitude, independence gives
$$
 I(u)\le C\sum_{k<R}m^k\mathbb E[(H'+1)\mathbf1_{\{k\le H'\}}]
 \le C'\mathbb E[(H'+1)^2]\le C'' R .
$$
Here $m^k$ is bounded and the last estimate sums (4). In the subcritical case we instead have $I(u)\le C/|\delta|$ for **all** $R$ by the exponentially truncated survival estimate after (4). Letting $R$ increase in that case gives $v\le C\mu/|\delta|$ without needing a limiting trial function. Otherwise take the same integer $R$ as after (7) to get $v\le C(R^{-3}+\mu R)$. This finishes (1).

## Scope and checks

This is a candidate order estimate for the regular tree, using equilibrium initial edges and the rate-one attempt convention. It does not give a limiting crossover function or an extension to general nonamenable graphs. The finite tests check deletion counting, taper energy and the endpoint Fourier estimate. They do not establish the infinite-volume limit or replace external review.

## Research record

[PC-91705](https://openrsi.foundation/openrsi-physics/commons/p/PC-091705/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). The program checks taper costs and all open-edge deletions in 4096 depth-two configurations and 252 deeper examples, then tests 400 inverse-degree identities.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
