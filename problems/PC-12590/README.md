# Joint fluctuations of optimal weight and the two extremal matching sizes at critical dilution

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-12590](https://openrsi.foundation/openrsi-physics/commons/p/PC-012590/) · Research extension · Not independently refereed

## Result

The atomless scalar question is answered in [A-rated #7868](https://github.com/OpenRSI-Foundation/physics-commons/issues/7868). I use the switching and simplicity argument in [its proof, sections 2, 4 and 5](https://github.com/DTitovAI/physics-commons-research/blob/53a8396aff54aa3a98d2a26ea6e3080a7a92db93/pc-12590-switching-clt/proof.md). Here the optimizer can have extensive ties. Locality will come from extinction, without the message comparison for atomless laws. For other settings see [Jing, Lam and Sen](https://arxiv.org/abs/2609.39219) for exponential weights and [Glasgow et al.](https://arxiv.org/abs/2402.05851) for the cardinality problem on a sparse random graph.

Use the question's uniform simple graph with prescribed degrees $d_i\le D$, $N=\sum_i d_i\ge n$. Write
$$
 \kappa_n=\frac{\sum_i d_i(d_i-1)}{N}.
$$
Assign independent nonnegative weights with common law within each row $n$. Assume their squares are uniformly integrable, each of $0,1,2$ has probability at least a fixed $\epsilon>0$, and with $p_n=\Pr(W>0)$ assume
$$
 \liminf\kappa_n>0,\qquad \limsup p_n\kappa_n\le1.
$$
Delete zero edges. Let $H$ be maximum total weight, and $C_-,C_+$ the smallest and largest numbers of **positive edges** in any matching of weight $H$. Removing zero edges leaves all three statistics unchanged with this convention. For $F=(H,C_-,C_+)^\top$, let $\Sigma$ be its annealed covariance. Then
$$
 c n I_3\preceq \Sigma\preceq C n I_3,\qquad
 \Sigma^{-1/2}(F-\mathbb E F)\Rightarrow\mathcal N(0,I_3).
$$
Also $\mathbb E(C_+-C_-)\ge c n$ for large $n$. For example a cubic graph with respective probabilities $1/2,1/4,1/4$ is exactly at the threshold. Row perturbations approaching this threshold from either side are covered. There is no assertion about a fixed supercritical positive-edge network.

## 1. Increments and the local approximation

Work first in the uniform pairing of the $N$ stubs, ignoring loops, retaining multiple edges. For a single positive-edge insertion or removal the change of $H$ is bounded by that edge's weight and each cardinality changes by at most one. To prove the second assertion, compare optimal matchings before and after insertion, each optimized lexicographically for $(H,+C)$ or each for $(H,-C)$. Their symmetric difference consists of alternating paths and even cycles, allowing two-edge cycles. On any component not containing the inserted edge a flip is feasible for both matching problems, so both the weights and cardinalities on that component agree by lexicographic optimality. The remaining component changes size by at most one. This proof does not require a unique optimizer.

Consider any sequence of deterministic unit directions $u_n$ and $f=u_n^\top F$. Generate edge weights as quantiles of sums modulo one of two independent uniform stub marks. Use the lazy proposal of #7868, with probabilities $1/2,1/4,1/4$ for identity, refreshing one uniform stub mark, or transposing two uniform distinct labels in the pairing only. Each proposal deletes and reinserts at most two pairs. For $\delta=f(X')-f(X)$, the preceding bound gives uniform integrability of $\delta^2$, by domination by a constant plus the sum of at most four affected weights, each marginally of the given row law. The Poincaré estimate (3) there gives $\operatorname{Var} f\le CN$.

After removing the affected pairs, explore the positive-edge components of their at most four exposed endpoints in the common remaining graph. If none reaches distance $R$ from the starting set, compute both statistics vectors on their union with the old and new pairs respectively, and subtract. All other components cancel by additivity. Otherwise return zero. Project onto $u_n$ and clip at a fixed $B$. This is a bounded-radius proposal function $g$, zero for identity. The rule examines the same bounded-radius data even when it fails.

Pass to a subsequence on which degree frequencies and $p_n$ converge. For each fixed radius the endpoint explorations have the usual size-biased local limit. Indeed exposure of boundedly many mates has collision chance $O_{R,D}(1/N)$ and a new vertex has degree $j$ with probability $j\#\{i:d_i=j\}/N+o(1)$. Conditional on the pairing the remaining marks produce independent positive-edge indicators. Suppress null moves involving only one pair for a transposition. Each limiting tree has offspring a binomial thinning at limiting $p$ of the size-biased degree minus one. Its mean is $\lim p_n\kappa_n\le1$ and it has positive zero-offspring probability because $p\le1-\epsilon$. Thus extinction is almost sure even at equality. The failure probability tends to zero when $n$ then $R$ tend to infinity. Uniform integrability and clipping give
$$
 \lim_{R,B\to\infty}\limsup_n\|\delta-g\|_2=0 .
$$
No rate of decay of critical component tails is needed.

## 2. Three independent directions of variation

There are order $n$ vertex-disjoint three-edge paths in expectation in the pairing model. Indeed the expected number of oriented stub paths with distinct vertices is
$$
 \frac{\sum_{i,j,k,l\ {\rm distinct}}d_i d_j(d_j-1)d_k(d_k-1)d_l}
 {(N-1)(N-3)(N-5)}=\Theta(n)
$$
by the lower bound on $\kappa_n$ and bounded degrees. A greedy choice loses only a bounded factor since each vertex occurs in boundedly many paths. Make this selection without inspecting weights.

Condition on the graph and on every weight outside the selected path edges. A path is isolated for our purpose when every other incident edge has zero weight, including chords and parallel edges. This occurs with probability at least $\epsilon^{4D}$. Given this information the isolated path vectors are independent of one another and of the remainder. On a path the following outcomes have probabilities at least $\epsilon^3$ each:
$$
 (0,0,0)\mapsto(0,0,0),\quad
 (0,1,0)\mapsto(1,1,1),\quad
 (0,2,0)\mapsto(2,1,1),\quad
 (1,2,1)\mapsto(2,1,2).
$$
The three nonzero vectors form an invertible matrix. The independent-copy formula for variance against the zero outcome gives a fixed positive lower bound for every unit projection. Conditional variance and averaging give $\sigma^2=\operatorname{Var}f\ge cn$ in the pairing model. The last outcome also gives an extensive expected size gap. For the simple graph the same path count follows by forcing the three pairs and checking simplicity. Conditional on a prescribed distinct-vertex stub path, the remaining uniform pairing has degrees reduced by the path incidences, the same limiting degree frequencies, and its simplicity probability tends to the same positive constant by section 5 of #7868. Repeating any of the three prescribed edges has probability $O(1/N)$ by bounded degrees. These estimates are uniform over paths by subsequence extraction. Thus the expected count remains $\Theta(n)$ given simplicity, and the isolation argument applies there too.

## 3. Applying the switching CLT

For clarity, the relevant hypotheses of the switching proof concern increments rather than the definition of $f$. A proposal changes the data of only boundedly many stubs, so for two adjacent states the local $g$ can differ only for proposals within bounded graph distance of these sites, probability $O_{D,R}(1/N)$. Transporting the initial proposal through identical future moves conjugates transpositions and either preserves or overwrites a mark refresh. Conditional on future labels the transposition pair stays uniform and refresh labels carry at most mass $1/N$ each. Consequently the $L^2$ approximation holds uniformly for each transported increment $\delta_j$. As in (6) of #7868, the conditional expectation of the product of the initial and transported local approximants given the starting state has variance $O_{D,R,B}(1/N)$ by the Poincaré bound.

In detail, for $Z=(f-\mathbb E f)/\sigma$, bounded smooth test $h$ with two bounded derivatives and $m=\lfloor aN\rfloor$, the reversible covariance identity (7) of #7868 gives
$$
 \mathbb E[Z h(Z)]
 =\frac1{2\sigma^2}\sum_{j<m}\mathbb E[h'(Z)\delta\delta_j]+o(1)+O_h(e^{-c a}).
$$
Here $a$ is fixed as $n$ tends to infinity. Taylor error vanishes by the uniform squared-increment integrability and $\sigma^2\asymp N$. The product variance estimate and local approximation allow factoring out $\mathbb E h'(Z)$ with total error $o(1)$, taking the approximation error to zero after the fixed-radius limit. The linear test in the unexpanded identity makes the remaining normalized sum $1+O(e^{-c a})$. Sending $a$ to infinity proves the normal characterization.

To condition on simplicity, forcing any fixed compatible tuple of loop and double-edge prescriptions needs boundedly many pair switches. Each changes $f$ by bounded expected absolute value by section 1, uniformly in the tuple since forcing is independent of marks. Thus bounded Lipschitz expectations for $Z$ change by $O(N^{-1/2})$. The factorial moment inclusion-exclusion of #7868 section 5 applies unchanged, giving conditional normal convergence with pairing normalization. Since $\mathbb E Z^2=1$ and the limiting normal has second moment one, $Z^2$ is uniformly integrable, also after conditioning on the event of asymptotically positive probability. Conditional mean and variance normalization therefore work as stated.

Every subsequence has the required further subsequence. The argument holds for varying unit directions, so taking directions proportional to $\Sigma^{-1/2}v$ for fixed $v\ne0$ proves the joint assertion. This does not determine a limiting covariance per vertex.

Run `python -B check.py` to enumerate a tied path and all four-vertex simple weighted graphs on the alphabet $\{0,1,2\}$ and check the insertion bounds, including tie cases.

Research, derivation, drafting and checks were carried out with OpenAI Codex. See the [research record](log.md), [check program](check.py) and [recorded output](check_output.txt).
