# PC-5216 · Boundary noise rules out Gumbel scaling at the square root of surface area

**Necessary condition.** In the [wired-box problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005216/), fix any $d\ge1$ and $0<\lambda<\infty$. If $(S_L-a_L)/b_L$ converges weakly to standard Gumbel, then
$$
 \frac{b_L}{L^{(d-1)/2}}\longrightarrow\infty.
$$
For $d\ge2$ any tight subsequential limit at a fixed positive multiple of this surface square-root scale has at least Gaussian mass in both tails. This excludes Gumbel there without assuming convergence of moments. The theorem gives no sufficiency result at larger scales. In one dimension it only excludes bounded scales.

[The complete-graph result, Theorem 3 and Sec. 1.2](https://arxiv.org/abs/2604.04747) motivates the question. Its sink probability varies with system size. Here we use vertices with order-one exit probability and keep an independent part of their terminal randomness hidden.

## Exact decomposition

Take a set $B$ of $N$ sites each having exactly $k>0$ outgoing directions leading to the sink. Set
$$
 p=\frac{\lambda}{1+\lambda},\qquad r=\frac{k}{2d(1+\lambda)},\qquad
 \theta=\frac{p}{p+r}.
$$
There exist integer random variables $U,M$, with $0\le M\le N$, such that
$$
 S_L\mid(U,M)\ \sim\ U+\operatorname{Bin}(M,\theta),
 \qquad \mathbb E M\ge (p+r)N .
$$
Here $U$ counts sleepers outside $B$. In fact, conditional on a random subset of $B$ and the final configuration off $B$, sites of that subset are independent Bernoulli with parameter $\theta$, and the rest of $B$ are empty.

Start with one active particle everywhere by [Levine and Liang, exact sampling theorem](https://arxiv.org/abs/2110.14008). Use independent instruction stacks. Each instruction is sleep with probability $p$, otherwise a uniform jump. Sleep instructions at multiply occupied sites consume one instruction and leave the state unchanged. Legal toppling orders give the same final state and consumed prefixes. Stabilization is almost surely finite in a wired finite box, for example by prescribing successive jumps decreasing the distance to the sink.

At a singleton active site of $B$, inspect whether its next instruction belongs to the group {sleep, exit}. If yes, pause it with that instruction still pending. Reveal nothing within the group. If no, execute the jump. Elsewhere execute ordinary legal topplings. If a paused site receives another particle, it loses the pause. Execute the pending instruction there at that time with the correct conditional probabilities, including the usual ineffective sleep rule at multiplicity at least two. A sink jump then has its ordinary effect. Use a fixed priority order for eligible sites.

When no eligible sites remain, every site of $B$ is empty or paused, since actual successful sleeps there have been postponed. Finish the paused instructions. None can affect another site. The algorithm is a legal order for each preassigned stabilizing stack realization. A pause either survives or is followed by consumption of a stack entry, so there is no infinite sequence of pauses. Conditional on the transcript before the final step, the within-group marks at the $M$ surviving pauses are still fresh independent coins. This follows by exposing separate group and within-group variables at each stack index, with no inspection of the surviving marks.

For any fixed $x\in B$, use a separate schedule holding back the last particle at $x$ while stabilizing everywhere else and toppling $x$ only at multiplicity at least two. This legal prefix ends with one active at $x$ and no other active particles. Its next instruction is fresh and sleep succeeds with probability $p$. Thus $\Pr(x\text{ occupied})\ge p$ by abelianness. Summing gives $\theta\mathbb E M\ge pN$. In particular
$$
 \operatorname{Var}(S_L)\ge\theta(1-\theta)\mathbb E M\ge p(1-\theta)N.
$$

## Why the scale must be strictly larger

Use open faces without their edges, so $k=1$, $N=2d(L-2)^{d-1}$ for $L\ge3$. For $d\ge2$, $N\to\infty$. With $c=(p+r)/2$, $\Pr(M\ge cN)\ge c$ by the mean bound and $M\le N$.

If $b_L=o(\sqrt N)$ along a subsequence, the maximal mass of any interval of length $2Kb_L$ conditional on $M\ge cN$ is $O_\theta((1+Kb_L)/\sqrt{cN})$ by the maximal binomial atom bound from Stirling's formula. For each fixed $K$ at least $c-o(1)$ of the unconditional mass escapes that interval. Tightness fails.

Now let $b_L/\sqrt N\to b\in(0,\infty)$ and suppose the normalized variables converge. Write $Y_L=(U+\theta M-a_L)/b_L$. The centered binomial remainder is tight by its bounded normalized variance. Thus $(Y_L,M/N)$ is tight and along a further subsequence converges to $(Y,D)$, with $\Pr(D\ge c)\ge c$. The conditional characteristic function of the remainder is
$$
 \left[(1-\theta)e^{-it\theta/b_L}+\theta e^{it(1-\theta)/b_L}\right]^M
 =\exp\left[-\frac{t^2\theta(1-\theta)M}{2b_L^2}+O_t(N/b_L^3)\right].
$$
Hence the limiting variable has law $Y+\sqrt{D\theta(1-\theta)}\,Z/b$ with $Z$ an independent standard normal. Choose $K$ with $\delta=\Pr(|Y|\le K,D\ge c)>0$. Each tail beyond $\pm x$, $x>0$, has mass at least
$$
 \delta\,\Phi\left(-\frac{b(x+K)}{\sqrt{c\theta(1-\theta)}}\right),
$$
where $\Phi$ is the standard normal CDF. This contradicts the Gumbel left tail $\exp(-e^x)$ for large $x$. Every bounded scale ratio has one of the excluded subsequences. For $d=1$ bounded $b_L$ would leave a fixed positive minimal spacing between atoms, impossible for a continuous full-support limit.

## Independent check

[Code](check.py) · [Exact results](check_output.txt) · [Record](log.md). Run `python -B -I -X utf8 check.py` with SymPy. The code solves the ordinary finite absorbing chain on a three-site line and a square of side two. It inverts the proposed binomial substitution separately at each outside count and checks the resulting coefficients, mean bound and variance decomposition over the rationals. Neither example assumes the paused schedule.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, sympy 1.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
