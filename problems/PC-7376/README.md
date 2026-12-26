# PC-7376 · Conditional exchanges and positive entropy in every line limit

**Partial result.** For the [point-source problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007376/) on $\mathbb Z$, every local subsequential limit $\mu$ has full support and strictly positive spatial entropy rate. The bounds below are uniform in the choice of subsequence. In particular the neighboring pair cannot converge along any subsequence to a law supported on equal spins. The actual pair probability and uniqueness of the limit remain open here.

Use $1$ for a sleeper, $0$ for a hole, $p=\lambda/(1+\lambda)$, $q=1-p$ and $c=q/2$. By [Hoffman, Richey and Son, Theorem 1.1 and Proposition 1.2](https://arxiv.org/abs/2601.07816), every such $\mu$ is shift invariant with $\mu(1)=\rho_c$. Write $h=1-\rho_c>0$ by [Asselah, Forien and Gaudillière](https://arxiv.org/abs/2210.04779). The joint law is the issue left by the one-site result, see also [Levine and Silvestri](https://arxiv.org/abs/2306.01698).

## An exchange estimate that keeps the exterior fixed

For adjacent $x,y$ and any event $A$ off them,
$$
 c\,\mu(A,10)\le\mu(A,01)\le c^{-1}\mu(A,10). \tag{1}
$$
This already holds before passing to a limit, for any finite number of initially active particles. Use independent stacks with probabilities $p,c,c$ for sleep, left, right. An instruction to sleep at multiplicity greater than one is consumed without effect. The abelian property used below is reviewed in Sec. 2 of [Hoffman et al.](https://arxiv.org/abs/2601.07816).

Partition finite stabilizations by the consumed stack prefixes at all sites. A realized array of prefixes determines a cylinder of probability the product of the instruction weights. Indeed one legal stabilizing sequence using those prefixes works for all their continuations. Distinct realized arrays are disjoint by uniqueness of the odometer. This also works on the whole line since a fixed finite point source stabilizes using almost surely finitely many instructions.

Start with a prefix array ending in $10$. The last instruction at $x$ is a successful sleep followed by no arrivals at $x$. In a witnessing legal order postpone that instruction to the very end. This leaves all other topplings legal. Replace the deferred sleep by a jump to $y$, now empty, and append one successful sleep at $y$. The resulting array realizes $01$ with the exterior unchanged. It has weight $cp/p=c$ times the original weight and the map is injective. Delete the final instruction at $y$ and restore the last instruction at $x$ to sleep to recover the input. Reverse the roles of the two sites for the other inequality. Pass first to exterior cylinders in a local limit, then to arbitrary exterior events by measure domination.

## Vacant intervals

For $R\ge1$ let $I_R=[-R+1,R-1]$. For every positive source size,
$$
 \Pr(I_R\text{ empty after stabilization})\le\frac{1}{1+\lambda R}. \tag{2}
$$
The argument uses a weak stabilization at the origin, as in the family of procedures discussed in [Junge, Kaufman and Meisel, ``2 and 4](https://arxiv.org/abs/2509.10616). Topple the origin only at multiplicity at least two until all other sites are stable. Starting from a nonzero point source this leaves one active at zero. Try its next instruction. Sleep ends the experiment with the origin occupied. After a jump, weakly stabilize again. If zero receives any arrivals, exactly one active remains there and we can retry. Otherwise stabilization is complete.

At a jump trial tag the particle making that jump. Stop counting trials as soon as this tag reaches distance $R$ before returning to zero, even if more work on the system remains. Conditional on a fresh trial the probability of this stop is at most $q/R$. Indeed after the first jump the unbiased walk hits distance $R$ before zero with probability $1/R$ by gambler's ruin. The tag can be delayed, put to sleep or woken, or its path can end early. To see the bound formally, preassign fresh independent fair directions for its subsequent actual jumps and use independent sleep flags. Choose the jumping particle before inspecting its direction. This generates the ordinary law and extends the tag's path beyond any interruption. Count a hit within that weak stabilization only.

On the vacant event, if no earlier stop occurred, the final trial has to make such a hit. No particle returned to zero in that trial and the tag finished outside $I_R$. At every trial the sleep stop has probability $p$. Summing the conditional bounds over trial starts gives hit probability at most $q/(pR)$ times the probability of a sleep stop. The stops are disjoint, yielding (2). The calculation applies also with sinks at distance at least $R$. Passing to the subsequence and using shift invariance gives (2) for every translate under $\mu$.

## Pair probability, entropy and longer patterns

Write $J=\mu(01)=\mu(10)$ by stationarity. For every integer $R\ge2$,
$$
 J\ge \frac{h-(1+\lambda R)^{-1}}{2R-2}. \tag{3}
$$
If the leftmost site of $I_R$ is empty, either the whole block is empty or some edge is $01$. Apply (2) and the union bound. A fixed sufficiently large $R$ gives a strictly positive bound.

Group a length-$2m$ word into disjoint adjacent pairs. Reveal each pair's sum and then the orientations of the mixed pairs in order. By (1), conditional on the sums and earlier orientations, either orientation of any mixed pair has probability at least $c/(1+c)$. The Shannon chain rule gives
$$
 H_\mu(\eta_1,\ldots,\eta_{2m})\ge 2mJ\,H_2(c/(1+c)),
$$
where $H_2$ is binary entropy. Dividing by $2m$ proves the entropy-rate claim.

For a word of length $m$ choose $L\ge 2m$, set $R=\lfloor(\lfloor L/m\rfloor+1)/2\rfloor$ and put
$$
 \delta=h-\frac{m-1}{L}-\frac{m}{1+\lambda R}.
$$
For large enough $L$, $\delta>0$. The chance of at least $m$ holes in an $L$-block is at least $h-(m-1)/L$ by its expected count. Fewer than $m$ sleepers forces one of $m$ disjoint intervals of length $2R-1$ to be vacant. Thus some block word containing at least $m$ of each kind has probability at least $\delta\,2^{-L}$. Bring the desired letters into its first $m$ positions successively by at most $mL$ adjacent exchanges. Applying (1) gives the prescribed word probability at least $c^{mL}\delta\,2^{-L}$. This argument allows nonergodic limits.

## Check

[Code](check.py) · [Output](check_output.txt) · [Record](log.md). Run `python -B -I -X utf8 check.py` with SymPy. Exact absorption equations on wired intervals check all directed adjacent exchanges at fixed exterior and all centered vacant intervals out to the sinks. The legal order always chooses the rightmost active, independently of the two proofs.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, sympy 1.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
