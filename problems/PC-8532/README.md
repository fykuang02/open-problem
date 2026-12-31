# Bounded energy windows have vanishing link diameter in probability

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-8532](https://openrsi.foundation/openrsi-physics/commons/p/PC-008532/). Related threads include [#5682](https://github.com/OpenRSI-Foundation/physics-commons/issues/5682).

## Result

Take the periodic cubic nearest-neighbor Gaussian Edwards–Anderson model in PC-8532, with $m$ bonds. Identify spin configurations with their link products $u_e\in\{-1,1\}$ and let $s$ be the almost surely unique ground link vector maximizing $J\cdot u$. Put
$$
 d(s,u)=m^{-1}\#\{e:s_e\ne u_e\},\qquad
 D(u)=\tfrac12 J\cdot(s-u).
$$
For every fixed finite $B\ge0$,
$$
                 \max_{2D(u)\le B} d(s,u)\longrightarrow 0
                    \quad\text{in probability and in every finite positive moment}. \tag{1}
$$
In particular this includes every fixed positive Palassini–Young strength and even simultaneous, disorder-dependent changes of the couplings of total absolute size at most a fixed constant. Indeed a new optimizer has original energy excess at most twice that constant. By the triangle inequality (1) also bounds the diameter of the entire low-energy set.

## Input and distinction from the earlier result

I use the empirical anti-concentration result in [Qingyun Qian, #5682](https://github.com/QingyunQian/OpenProblemHunter/blob/66c9f947d9b7a5adedcf68fedfb7a48a8d96f04e/problems/PC-008532-result/proof.md), specifically the end of “Return to finite boxes”. For one-link flexibilities
$f_e=\min_{u_e\ne s_e} D(u)$
and $c=\sqrt{2/\pi}$, it gives for every fixed $A<\infty$,
$$
 E_L(A)=\sup_{0\le x\le A}
 \left(m^{-1}\#\{e:f_e\le x\}-c x\right)_+\ \longrightarrow 0
 \quad\text{in probability}. \tag{2}
$$
Indeed every subsequential distributional limit of the empirical probability measures is dominated almost surely by $c\,dx$ there, so test first on a fixed finite grid and use monotonicity, then refine the grid. The prior uses the absence-of-criticality theorems in [Newman and Stein, Theorem 4.13](https://arxiv.org/abs/2510.27507) and [Corollary 4.10](https://arxiv.org/abs/2611.31584). I do not reprove these inputs. Direct application of (2) to the PY budget only reaches strengths below $1/c$. We will **reuse** the same local slope bound at increments of the strength.

## One-bond transfer

Write
$$
 G_T(J)=\max_u\{T d(s,u)-D(u)\},\quad T\ge0 .
$$
This is nonnegative and at most $T$. A maximizing configuration is precisely a PY minimizer of strength $T$, since the link overlap is $1-2d$. Assume for the moment that $G_T\to0$ in probability at a fixed $T$. For each bond set
$$
 A_e=\max_{u_e\ne s_e}\{T d(s,u)-D(u)+f_e\}.
$$
Then
$$
          m^{-1}\#\{e:A_e>\eta\}\ \longrightarrow 0
              \quad\text{in probability for every }\eta>0. \tag{3}
$$

To see this, freeze the other couplings. Let $a_e$ be the crossing value of $J_e$ between the two optimized sign scores. On either open side the ground vector is fixed, $f_e=|J_e-a_e|$, and $D(u)-f_e$ is constant for every opposite-sign competitor. Hence $A_e$ has two values $A_e^+,A_e^-$ determined entirely by the frozen data. If either exceeds $\eta$, then on the corresponding interval of length $\eta/2$ immediately adjacent to the crossing we have $G_T>\eta/2$. On $|a_e|\le K$ this conditional probability is at least
$$
 q(K,\eta)=\frac{\eta}{2\sqrt{2\pi}}\exp[-(K+\eta/2)^2/2].
$$
Consequently
$$
 \Pr(A_e>\eta)\le\Pr(|a_e|>K)+\Pr(G_T>\eta/2)/q(K,\eta).
$$
The thresholds are uniformly tight. Flipping one endpoint in either constrained maximizer shows that $|a_e|$ is no larger than the sum of the absolute values of the other incident couplings there. Average, take the volume limit with $K$ fixed and then send $K$ to infinity. Markov proves (3). No independence between different flexibilities is needed.

## Iteration

Fix $h>0$ with $ch<1$. For **any** $u$ satisfying $D(u)\le(T+h)d(s,u)$ let $R=d(s,u)$. Every changed bond obeys $f_e\le A_e+hR$. Thus, simultaneously over these $u$, for $0<\eta\le1$,
$$
 (1-ch)R\le m^{-1}\#\{e:A_e>\eta\}+c\eta+E_L(h+1).
$$
By (2) and (3), taking the limit at fixed $\eta$ and then letting it decrease to zero proves that even the largest such $R$ tends to zero in probability. Since any optimizer at $T+h$ satisfies this budget, $G_{T+h}\to0$ in probability. Start at $G_0=0$ and iterate any fixed number of times. Finally if $d(s,u)\ge r>0$ and $2D(u)\le B$, take an integer $k$ with $kh\ge B/(2r)$. Such a vector satisfies the budget at $kh$. This proves (1) by boundedness.

For PY minimizers at any fixed strength, translation and cubic symmetry give convergence of the expected disagreement at each fixed bond to zero. A union bound gives diagonal agreement in every fixed window in probability. This last argument uses covariant selection, and need not hold for an arbitrary adversarial choice in the energy window. The proof does not exclude exceptional volumes chosen after observing the full disorder. In particular (1) is a partial answer to the pathwise question.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
