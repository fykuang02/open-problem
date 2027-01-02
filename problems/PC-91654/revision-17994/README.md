# Fixed-rate cutoff with a bounded window for the joint Ising and dynamical bond process

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Proposed full solution for [PC-91654](https://openrsi.foundation/openrsi-physics/commons/p/PC-091654/). Related threads include [#16471](https://github.com/OpenRSI-Foundation/physics-commons/issues/16471).

**Claim.** Write $V=N^d$ and let $d_N(t)$ be the worst-case total variation distance of the **joint** chain in [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/16471). For each $d\ge1$, $0<p<p_c(\mathbb Z^d)$ and fixed finite $\beta>0$, there is a $\lambda_0>0$ such that for every fixed $0<\lambda<\lambda_0$,
$$
 t_N(a)=\frac{\log V}{2\lambda}+O_{a,d,p,\beta,\lambda}(1),\qquad 0<a<1.
$$
In particular the requested ratio tends to one. This is a proposed full solution subject to review. The constants need not be uniform as $\lambda\downarrow0$.

Use independent unit-rate heat-bath clocks and uniforms for the spins, with plus probability $(1+\tanh(\beta\sum_{y\sim x}\eta_{xy}\sigma_y))/2$. Independently, bonds refresh at rate $\lambda$ from $\mathrm{Bernoulli}(p)$. We use exactly this normalization.

## Input and idea

The only non-elementary input is [Stauffer and Vavtar, arXiv:2607.02477v2, Proposition 3.1](https://arxiv.org/pdf/2607.02477v2#page=13) for this spin system (see also their Theorem 1.3 and Remark 1.4). On a torus of side $M$, start the bonds in their product equilibrium, and start the spins either all plus or all minus. **For every** $c_*>0$, if $\lambda$ is sufficiently small and $M$ sufficiently large, these two joint laws are at total variation distance at most $1/2$ at and after $c_*\lambda^{-1}\log M$. Take the two constant functions and accuracy $1/4$ in that proposition. By the coupling inequality, TV is small at times arbitrarily close to or earlier than the stated bound. Continuity and contraction of TV give the claim, without a monotonicity assumption on the failure probability of the paper’s coupling. The heat bath here is their nearest-neighbour ferromagnetic Ising example with potential $-\beta s_1 s_2$. Their bounded-subgraph hypothesis (1.3) holds because for fixed size there are finitely many graph types and each heat bath has positive probabilities for both signs at fixed finite temperature. We make just one choice $c_*=d/32$ and also require $\lambda\le1$.

The source treats the fixed-rate question as open. Waiting for the environment to mix and **then** coupling all spins can cost another positive multiple of $\log N$. Instead use the source on auxiliary tori to obtain a *local* exponential estimate with exponent larger than $2\lambda$. Reveal past bond trajectories only as needed to reconstruct the final spins, in the spirit of [information percolation](https://arxiv.org/abs/1401.6065). The entropy cost is computed in the direction with the stationary environment as the first law. This lets the local estimate pay for all the adaptive queries, even against initially deterministic bonds.

## 1. Local uncertainty in stationary bonds

Look backwards for an integer duration $r\ge1$ from one site. Trace the dependency cone of spin clocks, including **every** neighbour at an update without using the bond values. Declare escape if a backward chronological path can take $R=\lceil 8 e d(r+1)\rceil$ steps. Its probability is at most
$$
 \frac{(2dr)^R}{R!}\le 4^{-R}\le e^{-8r}.
$$
Indeed for each step sequence the expected count of ordered rings is $r^R/R!$, also for repeated sites by Poisson factorial moments. The test is local, using clocks within graph radius $R$. Off escape the final spin can be evaluated from the two constant initial configurations using only these clocks, their uniforms and bond histories in that ball. Call the test unresolved if it escapes or the two evaluations disagree. A resolved value holds for every possible starting spin configuration by monotonicity of the common-uniform updates given the bonds.

Here and in the rest of this section the bond histories have their stationary product path law. We show
$$
 \Pr(\text{unresolved at age }r)\le C_\lambda e^{-5\lambda r} \tag{1}
$$
whenever $N>4R+4$. All background parameters are suppressed in constants.

For proof use an auxiliary torus of side $M=\lfloor\exp(16\lambda r/d)\rfloor$. For sufficiently large $r$ (depending on the fixed rate) this is large enough for the source estimate, is much larger than $R$, and $c_*\lambda^{-1}\log M\le r/2$. The local test has exactly the same distribution on both tori. Pack $m\ge c_d(M/R)^d$ centres with pairwise disjoint radius-$(R+1)$ balls on the auxiliary torus. For each sign of the starting spins, replace the final spin at each centre by zero on escape, retaining its true value otherwise. The resulting variables are independent within that experiment, bounded by one in absolute value. By a union bound the error in TV for any subvector is at most its size times the escape probability. Use just
$$
 m'=\min(m,\lfloor e^{14\lambda r}\rfloor)
$$
centres and further take $\lambda_0\le1/4$. Then $m'=\lfloor e^{14\lambda r}\rfloor$ eventually, and $m'e^{-8r}=o(1)$.

By the source estimate and projection, the two truncated vector laws are within $3/4$ for all large $r$. Their sample averages have variances at most $1/m'$. If their means differ by $\Delta>0$, thresholding at their midpoint gives TV at least $1-8/(m'\Delta^2)$ by Chebyshev. Thus $\Delta\le\sqrt{32/m'}$. Using the same clocks, uniforms and bonds, the difference of means equals twice the chance of disagreement **off escape**, by monotonicity and translation invariance. Adding escape proves (1), enlarging the constant for the finitely many small ages. This argument does not assert that the source's coupling itself uses the common uniforms.

## 2. A backward relative entropy calculation

Compare two experiments on the actual torus at target time $t$. Under $P$ the initial joint law is stationary. Under $Q$ it is any deterministic spin and bond configuration. Under $P$ the bond marginal at zero is the product Bernoulli law by autonomy and uniqueness for the bonds. The spins may be correlated with it. We never reveal initial spins.

Give the two experiments the same observation rule. Reveal all spin clocks and associated independent uniform marks up to $t$, and all final bond states. For $r=1,\ldots,J=\lfloor 3t/4\rfloor$ run the age-$r$ test for each site still unresolved. Before these tests in round $r$, for each such centre request all bond paths with endpoints in its radius-$(R(r)+1)$ ball over $[t-r,t]$. Reveal only previously unseen parts, processing distinct edges in fixed order. A test can always be recomputed from scratch. Escape needs no exterior bond observations. The rule and requested sets are functions of data already revealed.

For one edge started at $\xi\in\{0,1\}$ under $Q$, the density of its path from time $s$ onwards relative to its stationary path law equals
$$
 h_s(X_s)=1+e^{-\lambda s}\left(\frac{{\bf1}_{X_s=\xi}}{\nu(\xi)}-1\right),
 \qquad \nu=\mathrm{Bernoulli}(p).
$$
This follows from the probability of zero refreshes followed by the Markov property. For an extension of its already seen suffix $[u,t]$ to $[s,t]$, $s<u$, the conditional likelihood ratio of $Q$ to $P$ is consequently
$$
 H=h_s(X_s)/h_u(X_u).
$$
This also follows by the backward martingale identity $E_P[h_s(X_s)\mid X_{[u,t]}]=h_u(X_u)$. It holds given the **whole** transcript to that point. Indeed conditional on the spin randomness the edges initially have independent path laws in either experiment. At each step the chosen extension is determined by the transcript. Conditioning one further edge on its extended suffix updates only that edge's conditional law, preserving the product of the still-hidden past kernels. This inductive description also covers skipped rounds and overlapping balls. The first, single-state revelation at $t$ uses $H=h_t(X_t)$.

For large $t$, $s\ge t-J\ge t/4$ ensures $|H-1|\le C_p e^{-\lambda s}\le1/2$, uniformly including the deterministic initial choice. Since $E_P[H\mid\text{past observations}]=1$, the conditional relative entropy in the direction $P$ versus $Q$ is at most
$$
 E_P[-\log H\mid\text{past observations}]\le 2C_p^2 e^{-2\lambda s}, \tag{2}
$$
by Taylor's inequality. In particular there is no first-order cost.

Let $\mathcal T$ be the transcript. There are $dV$ final bond observations, and the expected number of distinct path extensions in round $r$ under $P$ is bounded by
$$
 C_\lambda V(1+r)^d e^{-5\lambda(r-1)}.
$$
Indeed survival to round $r$ requires that the age-$(r-1)$ test be unresolved, a local event in the unconditioned stationary experiment. For $r=1$ use the trivial bound. This expectation estimate needs no independence between different tests. We only use $t=(\log V)/(2\lambda)+O(1)$ so all balls fit for large $N$. Summing (2) by the entropy chain rule (pad unused slots by null symbols) gives
$$
 D(P_{\mathcal T}\Vert Q_{\mathcal T})
 \le C_\lambda V e^{-2\lambda t}
 \left(1+\sum_{r\ge1}(1+r)^d e^{2\lambda r-5\lambda(r-1)}\right)
 \le C'_\lambda V e^{-2\lambda t}. \tag{3}
$$

## 3. Recover the joint chain and match the lower bound

Couple the transcripts maximally and sample the remaining variables conditionally. If the transcripts agree and every site resolved, all final spins and bonds match, regardless of the actual spins at the various starting times. Hence by Pinsker, (1) and (3), uniformly in the deterministic initial condition,
$$
 d_N(t)\le C_\lambda\sqrt V e^{-\lambda t}
              +C_\lambda V e^{-5\lambda J}. \tag{4}
$$
For $t=(\log V)/(2\lambda)+s$ the second term vanishes at each fixed $s$ and the first is $C_\lambda e^{-\lambda s}$. In this coupling only the failure probability under $P$ has to be added.

Starting instead with all bonds open for the lower bound, their number open at time $t$ is binomial with parameters $dV$ and $p+(1-p)e^{-\lambda t}$, versus stationary parameter $p$. The two variances are each at most $dV/4$. Testing at the midpoint of the means shows
$$
 d_N(t)\ge1-\frac{2e^{2\lambda t}}{dV(1-p)^2}.
$$
Taking fixed offsets of either sign and then making their magnitudes large gives the asserted bounded window for every accuracy with the same $\lambda_0$. No reversibility of the joint law, conditional equilibrium for spins, or mixing after a stopping time for the environment was assumed.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.

## Research record supplement · 2 January 2027

[Guide to the contemporaneous research excerpts](trace/README.md) · [Timestamped original events](trace/research.jsonl)

The selection includes original draft inputs and recorded tool results. It is redacted and incomplete. The guide and this note are retrospective.
