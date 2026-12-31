# A polynomial prefactor and a strictly stronger turn penalty for prescribed geodesics

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-91648](https://openrsi.foundation/openrsi-physics/commons/p/PC-091648/). Related threads include [#16457](https://github.com/OpenRSI-Foundation/physics-commons/issues/16457) · [#16739](https://github.com/OpenRSI-Foundation/physics-commons/issues/16739).

Let $p(\gamma)$ be the winning probability for a prescribed up-right path on the exponential square from $(0,0)$ to $(n,n)$, $k$ its number of turns, and
$$
 B_n=-2n(1-\log 2)+\tfrac43\sqrt{2n}.
$$
I obtain a uniform estimate
$$
 p(\gamma)\le C n^{-13/48} e^{B_n}
 \left[\frac34\left(\frac{111}{112}\right)^{1/3}\right]^k. \tag{1}
$$

This builds on [Denis Titov's proof, §§2–4](https://github.com/DTitovAI/physics-commons-research/blob/1887a28b4f5d66d1afff07a2c8faf5593621b7b4/pc-91648/proof.md). He obtains $e^{B_n+O(\log(n+1))}(3/4)^k$ using an off-path square and an exponential tilt. I retain the global slack after the tilt and use short detours that cut off more than one lattice square. See [McKeown and Nakajima](https://arxiv.org/abs/2608.11378v2) for the leading asymptotics and modal-path question.

## Tilt with one free exponential per block

Write $X_i$ for rewards on the $2n-1$ interior sites of the path and $S=\sum X_i$. I use Titov's off-path rearrangement in §2. It gives an independent $n$ by $n$ array of all other sites except the shared endpoints. Its northeast last-passage maximum $G$ must satisfy $G\le S$ when this path wins. In particular the unused vertices in any set of detour tests remain distinct array variables whenever the vertices themselves are distinct.

Tilt the $X_i$ independently to rate $1/2$ and independently reweight the array by $e^{-G/2}/Z_n$, $Z_n=\mathbb E e^{-G/2}$ under original array weights. Then
$$
 p(\gamma)\le2^{2n-1}Z_n\,\mathbb E_*[1_{\mathcal D}1_{S\ge G} e^{-(S-G)/2}],
$$
where $\mathcal D$ is any subset of necessary local comparisons taken jointly. Given all other array entries, each one stochastically dominates an exponential of rate $3/2$ by §3 there (the increase of $G$ never exceeds the increase of one entry). Thus the probability of any event decreasing in the array is bounded above by replacing the entries with independent rate-$3/2$ exponentials. To see this integrate one variable at a time, preserving monotonicity in the rest.

Suppose the path sites are partitioned into $m\ge 1$ disjoint blocks, each comparison testing a sum inside one block against an array sum. In each block reserve one site. Conditional on the array and all unreserved path weights, $\mathcal D$ is either impossible or imposes a separate lower bound on each reserved variable. After conditioning further on $\mathcal D$, memorylessness thus leaves a shifted gamma law of shape $m$ and rate $1/2$ for $S$. Its density is bounded by $C/\sqrt{m}$ by Stirling's formula. Integrating against the slack exponential on its positive half-line gives
$$
 p(\gamma)\le C m^{-1/2}2^{2n-1}Z_n\,\Pr_*(\mathcal D). \tag{2}
$$
It is only after this integration that we apply the stochastic comparison.

## Local constraints

Test every individual flip at a turn $i$, namely $X_i\ge W_i$ where $W_i$ is the off-path reward after exchanging the two adjacent moves. The $W_i$ occupy different time levels. Conditioning on the flips with array values fixed costs $\prod_i e^{-W_i/2}$ and leaves independent rate-$1/2$ residuals after subtracting $W_i$ at each turn.

Choose turn centers among $2,\ldots,2n-2$ all in a single residue class modulo three with the largest count. Their triples of path sites are disjoint. Take the triples and the remaining singleton sites as blocks in (2), so $m\ge (2n-1)/3$. For each chosen center use one of the following extra tests, with all probabilities now computed for independent array variables of rate $3/2$.

* If a neighboring site is not a turn, there is a three-step stretch of the type EEN up to symmetries (reflection in the diagonal and a half-turn combined with path reversal). Test the detour NEE. The comparison subtracts the two common endpoints. Its two interior rewards are the center flip's $W_i$ and a fresh rate-$3/2$ variable. Conditional on flips, this last variable must be at most the sum of two rate-$1/2$ residuals. The success cost is $1-4^{-2}=15/16$.
* If both neighbors are turns, the four steps alternate, say ENEN. Test NNEE. Its three interior rewards are $W_{i-1}$, a fresh reward and $W_{i+1}$. The middle reward is distinct from $W_i$ since it lies two north steps from the initial point of this stretch, whereas $W_i$ lies two east steps away. Canceling the two side rewards, the fresh variable must be at most three residuals plus $W_i$. Given the flips, $W_i$ has rate $2$, from its rate-$3/2$ density multiplied by $e^{-W_i/2}$. The failure probability is $4^{-3}\cdot 2/(2+3/2)=1/112$.

Different triples have disjoint levels and the fresh rewards are never other flip variables. In the comparison law all flips cost $(3/4)^k$. The extra factors multiply, giving
$$
 \Pr_*(\mathcal D)\le(3/4)^k(15/16)^a(111/112)^b
$$
for $a,b$ selected centers of the respective types. There are $a+b\ge (k-2)/3$ selected centers.

## Long straight runs

There is a substantially stronger penalty for a path with separated turns. Suppose each straight run has length at least $2d+1$. In place of the triples, use the disjoint blocks of $2d+1$ sites about the turns and complete the partition with singletons. For integer $d\ge 1$ and an absolute $C>0$,
$$
 p(\gamma)\le C\sqrt{2d+1}\,n^{-13/48}e^{B_n}
 \left[\frac35 + C (3/4)^d\right]^k. \tag{3}
$$
The square-root factor accounts for the possible reduction in the number of reserved sites in (2).

Indeed at an east-to-north turn compare with the routes moving the first north step successively up to $d+1$ places earlier, and with the routes moving the last east step successively up to $d+1$ places later. All these comparisons have the same flip site. On the two sides of the flip the detour rewards form two separate sequences on lines parallel to the two legs, one step inside. After conditioning on the flip, in the comparison law above the residual at the turn is $x\sim\operatorname{Exp}(1/2)$. Conditional on $x$, on each side a random walk must stay nonnegative for $d$ steps starting at $x$, with independent increments $A-B$, $A\sim\operatorname{Exp}(1/2)$ and $B\sim\operatorname{Exp}(3/2)$ independent. The two tests are independent given $x$. Interchanging coordinates gives the other type of turn.

Infinite-time ruin has probability $e^{-x}/3$. Indeed $e^{-S_j}$ for this walk is a martingale, and at first ruin the overshoot has the rate-$3/2$ law by memorylessness, of exponential moment three at one. Stop at ruin or $m$. The surviving term tends to zero by the positive drift and bounded convergence. Also the probability of ruin after $d$ but not before is bounded by $\sum_{j>d}\Pr(S_j<0)\le\sum_{j>d}(3/4)^j$ using the exponential moment at $-1/2$. Thus the joint success factor after the flip averages to
$$
 \mathbb E(1-e^{-x}/3)^2+O((3/4)^d)=4/5+O((3/4)^d).
$$
Multiplying by the flip cost gives (3).

## The square Laplace integral

Use the square distribution formula of [Johansson, Proposition 1.4](https://arxiv.org/abs/math/9903134) with [Deift, Its and Krasovsky, (16) and (162)](https://arxiv.org/pdf/math/0609451#page=35), as in Titov's §4. Retaining both logarithmic terms gives for $C_0 n^{1/3}\le x<4n$, $\alpha=1-x/(4n)$,
$$
 \Pr(G\le4n-x)\le C n^{-1/12}(1-\alpha^2)^{-1/8}\exp(-x^3/(192n)).
$$
Indeed the exponent in (162) has expansion $-n^2\sum_{j\ge3}(1-\alpha)^j/j$ and the remainder is bounded uniformly here. In the expectation $e^{2n} Z_n$ use the positive tail integral with integrand $\frac12 e^{x/2}\Pr(G\le4n-x)$ and additive upper bound one for the rest. Set $b_0=4\sqrt{2n}$. For $x\ge0$,
$$
 x/2-x^3/(192n)=b_0/3-(x-b_0)^2(x+2b_0)/(192n).
$$
Above $b_0/2$ the prefactor is $O(n^{-1/48})$ and the Gaussian integral costs $O(n^{1/4})$. Below $b_0/2$ but within the tail estimate the exponent has lost $c\sqrt n$ and the prefactor is bounded. At smaller $x<C_0 n^{1/3}$ use probability at most one. Thus
$$
 2^{2n-1}Z_n\le C n^{11/48} e^{B_n}.
$$
Together with (2) and the local costs this proves (1). The corner itself has one turn. This upper bound alone does not order the low-turn paths relative to the corner. In particular I do not improve the order of the $n^{3/8}$ loss in the existing lower bound.

## Reproduction

Run **python -B -X utf8 check.py** with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
