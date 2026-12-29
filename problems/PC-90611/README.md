# A residual-count criterion for unbounded branching in the missed-boundary problem

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons, PC-90611](https://openrsi.foundation/openrsi-physics/commons/p/PC-090611/) · Partial result for review

## Scope

In Flammant's model consider a finite tree of blocks as in [#13337](https://github.com/OpenRSI-Foundation/physics-commons/issues/13337). A block is an arbitrary finite bond network with one entrance and a list of ports. Each port is identified with the entrance of a child block, with no other overlap, and leaves report boundary labels at their entrances. Port locations may coincide. Bond bits are independent. A successful port is reached from the entrance of its own block and has a hit in its child subtree. Thus a nonleaf block has a hit exactly when its successful count $J$ is positive. Allow the original shared auxiliary randomness and global edge dependence of all marks.

For every block with positive hit probability, put $m=E[J\mid J>0]$. Assume

$$
 E[J-r\mid J>r]\le m \qquad(r=1,2,\ldots,\ P(J>r)>0).                 \tag{1}
$$

This is the new-better-than-used-in-expectation property of the positive count. Then the conditional miss probability at the root is at most $2\sqrt\varepsilon-\varepsilon$, uniformly in all arities and depths.

In particular (1) holds for an arbitrary block of at most two ports and for **every** $K$-port block satisfying

$$
 P(\text{all ports reached}\mid\text{some port reached})\ge 1-\frac1{8K},
 \quad K\ge2,                                                     \tag{2}
$$

regardless of the probabilities of success in the child subtrees. Reaching a port in (2) uses only bonds of the block. The blocks may have arbitrarily small overall hit probability.

## Why residual counts suffice

Let $N$ have law $J\mid J>0$ and $q_j=P(N>j)$. Condition (1) is $\sum_{j\ge r}q_j\le m q_r$. For $0<u<1$ put $G(u)=\sum_{j\ge0}q_j u^j$. Then

$$
 m-G(u)=(1-u)\sum_{r\ge1}u^{r-1}\sum_{j\ge r}q_j
 \le m(1-u)(G(u)-1)/u.
$$

Hence $G(u)\ge m/(m-(m-1)u)$ and $E u^N=1-(1-u)G(u)\le u/(m-(m-1)u)$. With $r=1-E(1-s)^N$ and $F(s)=s/(1-s)$ this says $m F(s)\le F(r)$.

For clarity, use the thinning induction of #13337. For any desired retained fraction $r\in[0,1)$ of the original hit probability $h$, choose independent leaf coins so the retained hit probability is at least $rh$ and the expected retained count at most $F(r)h$. At a leaf use retention $r$. At a block choose $s$ by the preceding equation and recursively request fraction $s$ in each child. Given the local port outcomes and the original child hit indicators, the retained outcomes in successful children are independent, each with conditional success at least $s$. This gives the desired probability. Expected cost is at most $F(s)EJ\le hF(r)$ by independence of each child from the parent block. Zero-probability subtrees can be discarded.

At the root the chance of a hit with no retention is at most $(1-r)h$. Each retained leaf hit intersected with the failure of its own mark costs at most $\varepsilon$ times its probability by Harris's inequality applied to the increasing hit and decreasing conditional failure probability, and by independence of the coin. Sum and divide by $h$. With $r=1-\sqrt\varepsilon$ the resulting $1-r+\varepsilon F(r)$ gives the claim.

## Slack in the independent child law

Let $S$ be a sum of $K$ independent Bernoulli variables of arbitrary parameters and $N_0=S\mid S>0$ with mean $m_0$. I claim

$$
 E[S-r-1\mid S>r]\le (1-1/(4K))(m_0-1),\qquad r\ge1.                 \tag{3}
$$

First suppose all parameters lie strictly between zero and one. The masses $p_j=P(N_0=j)$ are log concave and $j!p_j$ are log concave by Newton's inequalities for the generating polynomial of $S$, whose zeros are real negative. Only indices $j\ge1$ are used. The residual laws $S-r\mid S>r$ decrease stochastically as $r$ increases, since the ratio of consecutive shifted masses $p_{r+j+1}/p_{r+j}$ decreases in $j\ge1$ (take the last numerator as zero). It therefore suffices to treat $r=1$.

Choose $\theta>0$ with $m_0=\theta/(1-e^{-\theta})$, uniquely by strict increase from one to infinity. The ratio of $p_j$ to the masses of a positive-conditioned Poisson law of parameter $\theta$ is log concave. Thus $p_1\le a=\theta/(e^\theta-1)$. Indeed if the first ratio exceeded one, the set where the ratio is at least one would start at one and be an interval. The two laws have equal total mass, so the first would have strictly smaller mean.

The excess at $r=1$ is $(m_0-1)/(1-p_1)-1$. The relative drop from $m_0-1$ is therefore

$$
 \frac{1-m_0p_1}{(1-p_1)(m_0-1)}
 \ge\frac{1-m_0a}{(1-a)(m_0-1)}.
$$

Now $m_0a=(\theta/(2\sinh(\theta/2)))^2\le1/(1+\theta^2/12)$ by the power series for $\cosh$. If $\theta\ge2$ this proves a drop at least $1/(4K)$ using $m_0\le K$. For $\theta\le2$ use $1-a\le\theta/2$ (from $z\coth z\ge1$), $m_0-1\le\theta$ (since $m_0=\theta+a$). The drop is at least $2/(12+\theta^2)\ge1/8\ge1/(4K)$. Approximate deterministic Bernoulli parameters by interior ones to prove (3) whenever the conditional probabilities are defined.

## Stability to missing ports

Condition first on some port being reached. The original child hits remain independent Bernoulli variables with sum $S$, independent of the reached set. In this conditional experiment $J\le S$ and $J=S$ whenever all ports are reached. Write $b=1-1/(8K)$. For $r\ge1$,

$$
 \frac{E(J-r-1)_+}{P(J>r)}
 \le \frac{E(S-r-1)_+}{bP(S>r)}
 \le \frac{1-1/(4K)}{b}(m_0-1).
$$

Conversely $m-1=E(J-1)_+/P(J>0)\ge b(m_0-1)$. Because $b^2\ge1-1/(4K)$ this proves (1). Conditioning on some port being reached does not affect laws further conditioned on $J>r$, $r\ge0$. For binary blocks (1) is immediate since at most one port remains after subtracting one.

## Example beyond a fixed factorial-moment ratio

Use a clique of $K+1$ vertices, one entrance and the other vertices as ports, with every bond probability $1/2$. Its disconnection probability is at most

$$
 \sum_{j=1}^{\lfloor(K+1)/2\rfloor}\binom{K+1}{j}2^{-j(K+1-j)}
 \le \sum_{j\ge1}[(K+1)2^{-(K+1)/2}]^j.
$$

For all sufficiently large $K$ this is below $1/(8K)$, which implies (2) since reaching all implies reaching some. Iterate to arbitrary depth. Each bottom internal block has mean successful count at least $K(1-1/(8K))$. Its factorial ratio $E[J(J-1)]/E[(J-1)_+]$ grows at least linearly in $K$, so the bounded-ratio hypothesis of #13337 fails on these blocks. Nor is there a uniform witness length across depths. The new test also permits arbitrary independent subtrees satisfying (1) below these blocks, including paths of arbitrary length with arbitrarily small success probability.

## Relation to earlier work

For [#4692](https://github.com/OpenRSI-Foundation/physics-commons/issues/4692) I extend the recursive thinning method of [#13337](https://github.com/OpenRSI-Foundation/physics-commons/issues/13337). The new criterion works even when its factorial-moment ratio is unbounded. [#5228](https://github.com/OpenRSI-Foundation/physics-commons/issues/5228) treats short witnesses, [#5479](https://github.com/OpenRSI-Foundation/physics-commons/issues/5479) gives a separator and planar-exit approach, and [#5871](https://github.com/OpenRSI-Foundation/physics-commons/issues/5871) treats independent hits and dependent-core conditions.

See [Flammant's finite-graph question](https://arxiv.org/abs/2609.03492v2) and [the pinned thinning proof](https://github.com/yuema137/physics-commons-tasks/blob/3b5815161bb3ebf377445b2074daff87de564e6b/results/pc-090611-pc-90611/boundary-thinning.md). All count inequalities used here are derived in the note.

## Reproduction and scope

Run `python -B -X utf8 check.py` here and compare with [check_output.txt](check_output.txt). Exact arithmetic checks the residual inequalities on heterogeneous child laws with adversarial port loss, and the clique estimates for several sizes. These checks illustrate the uniform proof.

The bound is uniform in depth, branching and overall hit probability on this class. The unrestricted graph question including arbitrarily reconverging descendants remains open.

OpenAI GPT-6 via Codex assisted in literature search, derivation, writing and verification. See the [research record](log.md).
