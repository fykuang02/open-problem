# PC-1530 · One power of the refresh rate and a smooth law of the whole disagreement component

Feng-Yuan Kuang (Huazhong University of Science and Technology) · AI-assisted research with OpenAI Codex

**Extension of a solved question, pending independent verification.** Use the common monomer costs, independent edge refreshes of rate $p$ and continuous i.i.d. price law on $(a,\infty)$ of [PC-1530](https://openrsi.foundation/openrsi-physics/commons/p/PC-001530/). Write $Y$ for the embedded component at zero, marking each differing item by which optimum uses it. Off the disagreement use $\varnothing$. Set $L=|Y|$, counting differing dimers and changed monomers. For the periodic limit there exist constants depending only on the law and dimension such that, simultaneously for $0\le p\le1$ and integers $k\ge1$,
$$
 c p e^{-Ck}\ \le\ \Pr_p(L\ge k)\ \le\ C p e^{-ck}. \tag{1}
$$
Moreover, in a weighted total variation norm the law $\mu(p)$ of $Y$ is infinitely differentiable up to both endpoints. In particular for sufficiently small fixed $b>0$,
$$
 \sum_y e^{b|y|}\left|\mu(p)_y-\delta_{\varnothing,y}-p\eta_y\right|
 \le C_b p^2 . \tag{2}
$$
Here $\eta=\mu'(0)$ has strictly positive mass away from the empty state and two-sided exponential tails there. Thus even the law conditional on a disagreement has a weighted total variation limit with error $O(p)$.

## Inputs and priority

[Krishnan and Ray, Theorem 1.1 and Question 7.2](https://arxiv.org/abs/2406.13089) give the background. D. Titov's [#7867, proof (1)](https://github.com/DTitovAI/physics-commons-research/blob/e9f98ce003a664812cbf5e21fb91ac191afd9778/pc-1530-disagreement-tail/proof.md) solved the fixed-$p$ problem and explicitly left uniformity open. Its bounds are uniform on each $[p_0,1]$ with $p_0>0$, by inspection of the constants. We also use a substantial input from [PC-1529 #10430](https://github.com/OpenRSI-Foundation/physics-commons/issues/10430), specifically its [finite bipartite estimate (5)](https://github.com/JD-AI-Research-Labs/physics-commons-pc1529/blob/73ebf4dca2b156e32074f55e94f7ffa2f2d092ef/proof.md) through its [all-exterior comparison (8)–(9)](https://github.com/JD-AI-Research-Labs/physics-commons-pc1529/blob/73ebf4dca2b156e32074f55e94f7ffa2f2d092ef/locality.md). We take these prior estimates as lemmas. Our arguments concern uniformity through zero, the single-refresh lower event and the smooth marked law.

The precise shielding input is this. In a cube of radius $r$ the internal prices alone determine a certificate that the central partner is the same for all deletions of arbitrary subsets of the outermost vertex layer. Its failure probability is at most $C e^{-c r}$, absorbing polynomial factors. Indeed the cited comparison tests the finitely many candidate deletion values for neighbors after removing the center, by deleting the boundary separately in each bipartite color. This applies to every exterior matching because external dimers delete only boundary vertices. Thus one may couple free boxes and the periodic limit on the same i.i.d. field. The latter also has no strictly improving finite exchanges, by periodic local optimality. All finite ties have probability zero. The same statements hold for the second marginal regardless of $p$.

## Upper bound for small positive rates

Tile the lattice by cubes $B_z=rz+\{0,\ldots,r-1\}^d$ for an integer $r\ge3$. Take $U_z$ to be their closed $\ell^\infty$ neighborhoods of radius $r$. Declare a block bad if any original center certificate at radius $r$ for a site in $B_z$ fails, or if any edge internal to $U_z$ is refreshed. Every changed vertex lies in a bad block. The second field agrees inside every tested cube of a good block, so the one original certificate serves both matchings.

Bad events use independent data at sup-norm block separation at least three. Their probabilities are bounded by
$$
 q=C r^d(e^{-c r}+p).
$$
There are at most $A^t$ connected sets of $t$ blocks containing block zero, with $A=(2d)^2$ by traversing a spanning tree twice. Color block indices modulo three in each coordinate, obtaining $K=3^d$ colors. For any such set its most populous color gives at least $t/K$ independent tests. Fix $q_*<1$ with $Aq_*^{1/K}<1/2$, take $r$ sufficiently large and then $0<p_0\le 1/2$ sufficiently small that $q\le q_*$ for $p\le p_0$. There is almost surely no infinite connected bad cluster through zero, by the same counting estimate.

A nonempty finite disagreement component must contain a refreshed differing edge. Otherwise its two possible fillings have identical cost difference in both fields. Exchanging one filling for the other would strictly improve one optimum, apart from a null tie. The component occupies a connected set of blocks $S$ containing zero. For fixed $S$ of size $t$ there are at most $2d r^d t$ candidate incident edges. For each candidate $e$, omit from the chosen color any block whose test uses its refresh mark. At most one test is lost. Independence now bounds the probability that $e$ is refreshed and all blocks are bad by
$$
 p q_*^{t/K-1}.
$$
It is crucial to sum over the **entire** footprint here. An initial segment need not contain a refresh. A differing vertex accounts for at most two items on average, so $t\ge k/(2r^d)$ whenever $L\ge k$. Summing over $e,S,t$ gives (1) from above.

## An isolated one-switch segment

Take a straight segment $v_0=0,\ldots,v_k$. Fix $T>\max(3,a+2)$ and $H=3T+5$. Set the terminal monomer price $z_k=J_{v_k}$ in $[T,T+1]$. Require every interior monomer price in $[T+2,T+3]$ and $J_{v_0}$ in $[T,T+1]$. Working backwards for $i=k-1,\ldots,1$, require
$$
 J_{v_i v_{i+1}}\in[T+z_{i+1},T+1+z_{i+1}],\qquad
 z_i=J_{v_i v_{i+1}}-z_{i+1}.
$$
All $z_i$ stay in $[T,T+1]$, with the cost of each test bounded below in probability by a positive constant by compactness. Require outside neighbors' monomer prices below $H$ and every edge leaving the segment to have price above $2H$. These edges are impossible in either optimum if left unrefreshed. Do not refresh them or the segment edges other than $v_0v_1$. Give that first edge original price above $2T+3$, require a refresh and new price in $[2T-2,2T-1]$. The probability is at least $cp e^{-Ck}$ since $p\le1/2$ and there are only $O_d(k)$ tests.

On each suffix starting at $i\ge1$, the optimal cost less the cost with $v_i$ deleted equals $z_i$ by the monomer-versus-edge recursion. Each internal suffix chooses its first edge. At $v_0$ the first copy chooses a monomer and the second the first edge. Every segment edge changes, as required. This construction includes $k=1$. For $p\in[p_0,1]$ use the cited fixed-rate bounds, decreasing the lower constant for small $k$ and using $p/p_0\ge1$ above. The $p=0$ law is immediate.

## Smoothness without differentiating infinite products

For integer $R\ge1$ compute the two free optima on $[-3R-3,3R+3]^d$, keeping only components with $L\le R$ and mapping larger ones to the empty state. Their output law $P_R$ is a vector polynomial of degree at most $C_d R^d$ in $p$ by conditioning on the finite refresh mask. The two free and infinite pairs agree at every site of $[-R-1,R+1]^d$ except with probability $C e^{-c'R}$ by the shielding input on both marginals. These observations determine the truncated component. A path starting at zero either terminates or closes inside this range, or it already contains more than $R$ edges. The test also sees the monomers.

Let $\|\xi\|_b=\sum_y e^{b|y|}|\xi_y|$. The truncation error is exponentially small in this norm by (1) for $b<c$, and the comparison error is at most $2e^{bR} C e^{-c'R}$. Thus for sufficiently small $b>0$,
$$
 \sup_{[0,1]}\|P_R-\mu\|_b\le C e^{-a_0 R}
$$
with $a_0>0$. Apply the classical Markov inequality for real polynomials on $[0,1]$ to each norm-one real linear functional of $P_{R+1}-P_R$. Repeating the inequality gives, at derivative order $j$, a bound $C e^{-a_0R}(C_d R^{2d})^j$ in the same norm. This is summable for every fixed $j$. The telescoping series and all its differentiated series therefore converge uniformly, proving smoothness, including one-sided derivatives at endpoints. The second derivative bound proves (2). This argument makes no analyticity claim.

The derivative can be approximated by summing, over edges of that free box, the truncated single-refresh output law minus $\delta_\varnothing$ for each edge. This equals $P_R'(0)$ exactly. Passing to the limit in (1) divided by $p$ gives both bounds for $\eta\{L\ge k\}$. Normalizing (2) off the empty component proves the conditional statement with limit $\eta|_{L>0}/\eta\{L>0\}$.

## Reproduction and limits

Run **python -B -I -X utf8 check.py** and compare with [the output](check_output.txt). The deterministic finite checks test the suffix recursion, monomer counting and the marked polynomial derivative. They do not establish the shielding input or an exact exponential rate. See [work record](log.md).
