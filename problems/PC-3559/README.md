# A one-arm bound for boundary influence below q = 1 and the full anisotropic self-dual limit

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Proposed full solution for [PC-3559](https://openrsi.foundation/openrsi-physics/commons/p/PC-003559/). No same-problem submission was identified in the Commons and GitHub checks.

**Answer.** Yes, for every $0<q<1$ and every positive finite pair of odds $v_a,v_b$ with $v_a v_b=q$. The free and wired box laws converge to the nonpercolating self-dual Gibbs law of [Glazman and Lammers, Remark 2.8](https://arxiv.org/pdf/2306.01527#page=14). In fact convergence is uniform over arbitrary partitions of the boundary, even nonplanar ones. This also confirms the isotropic local-limit assertion for finite switches.

I use the finite graph ideas in OpenAI, *Self-dual random-cluster interfaces below one*, [site pressure and boundary gluing](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Self-dual-random-cluster-interfaces-below-one-September-23-2026/build/sections/01-pressure.tex). In particular the positive pressure, rooted coverage, adjacent-edge inequality and wired-target comparison below are theirs. I include derivations to isolate what is needed. Their [Proposition 8.7, planar part](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Self-dual-random-cluster-interfaces-below-one-September-23-2026/build/sections/06-physical.tex) uses annular screens for isotropic weights. My argument compares rooted laws **after arbitrary local edge conditionings**, then averages over histories under a nonpercolating reference. It requires no crossing estimates or interface scaling limits. It does not attempt to verify the torus insertion or SLE assertions.

## The quantitative claim

Let $G$ be finite, with positive edge odds $v_e$ and boundary vertex set $S$. For a partition $\pi$ of $S$, let $P^\pi$ give open sets $A$ weights proportional to $q^{k(A)}\prod_{e\in A}v_e$, counting components, including isolated vertices, after identification within blocks. Let $P^w$ denote full wiring. For a vertex $a$, let $H_a$ be the event of an open path from $a$ to $S$ in the base graph, allowing length zero. Wiring cannot change this event for a fixed configuration, by stopping at the first boundary hit.

Let $Q$ be any mixture of the laws $P^\pi$. For any finite list $F$ of distinct interior edges choose one endpoint $a_e$ of each. I prove
$$
 \left\|P^\pi|_F-Q|_F\right\|_{\rm TV}
 \ \le\ \sum_{e\in F}\frac{v_e}{1+v_e}(q^{-1}-1)\,Q(H_{a_e}). \tag{1}
$$
Total variation uses the supremum over events. The right side contains only the reference law. This bound also applies on general graphs.

## Finite pressure identities

Here $H$ denotes any finite graph, possibly a contraction minor. Write $u=1-q$, and take independent edges of probabilities $v_e/(1+v_e)$ for the expectation $E_0$. Put
$$
 F_H(x)= E_0\prod_C(1-u\prod_{i\in C}x_i),
 \qquad -\log F_H(x)=\sum_{m\ne0} c_m x^m
$$
where $C$ ranges over components and $m$ is a vector of nonnegative integer multiplicities. The coefficients are nonnegative. Here are details of the sign argument from the cited site-pressure proof.

Discard loops and combine parallel edges using the product of $1+v_e$ for one plus the effective odds. Write $y_i=x_i\prod_{e\ni i}(1+v_e)^{-1}$. The polynomial in $y$ is multiaffine. Its coefficient on a set $T$ equals
$$
 \prod_{e\in E(T)}(1+v_e)
 \sum_{A\subseteq E(T)}(-u)^{k(T,A)}\prod_{e\in A}v_e.
$$
Indeed all edges leaving the selected union of components must be closed. The change of variables counts each internal edge twice.

To compute a mixed derivative at zero make $m_i$ labeled copies of each type $i$. Allow two sets $A,B$ of edges between adjacent types, independently chosen and each with product weights $v_e$, and a set $L$ of edges joining identical types, each of weight $-1$. Multiply by $(-u)^{k(A)}$ on all copies. On any subset of the copies this sum equals the corresponding derivative of the polynomial in $y$. A repeated type gives zero by cancellation over a same-type edge. Otherwise $B$ contributes the prefactor above. The weights multiply across components of the union, so the derivative of the logarithm is the sum restricted to connected unions, by the labeled exponential formula.

Fix $D=A\cup B$ with $b$ components. Summing over $A,B$ gives $\prod_{e\in D}v_e$ times a product over components of their random-cluster partition functions at cluster weight $-u$ and odds $1+v_e$. Each connected graph at these parameters has negative partition function. This follows by deletion-contraction from a single vertex, since loops have positive factors, contracting a bridge extracts the positive factor $1+v_e-u$, and both minors for an ordinary nonbridge stay connected. The sum over $L$ connecting the $b$ components has sign $(-1)^{b-1}$ or vanishes. Indeed it is the linear coefficient of the chromatic polynomial of the multigraph of allowed links after contracting the components, by inclusion-exclusion. The sign follows by chromatic deletion-contraction, with loops giving zero and disconnected graphs having zero linear coefficient. Thus the logarithm has nonpositive coefficients. Positive rescalings preserve the sign.

The univariate series $-\log F_H(z,\ldots,z)$ has nonnegative coefficients and no positive real singularity up to one, since the defining expectation stays strictly positive there. By Pringsheim's theorem the radius exceeds one. Thus the multivariate series and first derivatives converge absolutely on the closed unit polydisc.

For a root $a$ the numbers $\mu_H^a(m)=(q/u)m_a c_m$ form a probability distribution. Indeed evaluate $-x_a\partial_a\log F_H$ at all ones. Each component factor is $q$, and differentiating the one containing $a$ gives the ratio $u/q$. Instead set the variables on a nonempty vertex set $B$ to zero and the rest to one. Components meeting $B$ now have weight one, which differs from the law wiring $B$ together by a common normalization. Differentiation counts only cases where the root component misses $B$. Taking complements gives
$$
 \mu_H^a(\text{support meets }B)
   = P_{H/B}(a\leftrightarrow B). \tag{2}
$$
In particular $B=\{b\}$ tests ordinary two-point connectivity. Identifying vertices inside $S$ has **no effect on the coefficients supported off $S$**. Set the variables of $S$ to zero before comparing the two polynomials. For a fixed edge configuration only components missing $S$ contribute nontrivial factors and these are unchanged. This reasoning also works with parallel edges and loops kept separately.

## Why a fully wired target suffices

For completeness the finite comparison needed is
$$
 P^w(H_a)\le P^\pi(H_a). \tag{3}
$$
First, two distinct edges at a common vertex have nonpositive covariance. Remove that vertex, regard it as a hub and put $s_i=\prod(1+v_e)$ over the spokes from the hub to $i$. Given the other graph, summing over the spokes contributes a hub factor $q$ and, per component $C$, the factor $\prod_{i\in C}s_i-u$. Thus the only term in the log partition function contributing a mixed derivative in two distinct spoke odds is $\log F_H(1/s)$ for the graph without the hub. Its expansion is a negative sum of products of inverse powers of one plus each spoke odds. Hence the mixed derivative is nonpositive, proving the covariance assertion. Loops are independent.

Consequently increasing an edge weight incident to $o$ increases, weakly, the probability of $a\leftrightarrow o$. Indeed the derivative of log partition in an extra test-edge odds from $a$ to $o$ at zero equals $q^{-1}-(q^{-1}-1)P(a\leftrightarrow o)$, and that derivative is nonincreasing in the original incident odds.

To prove (3), work on the quotient for $\pi$ with the boundary image as target. Use induction on the number of edges. If no nonloop touches the target the assertion is immediate. Choose such an edge $e$. Wiring the entire target decreases its opening probability weakly by the adjacent-edge inequality, since the wiring can be made by adding arbitrarily strong links from the target endpoint of $e$. Given the state of $e$, induction on deletion or contraction bounds the hit probability below by its fully wired conditional counterpart. In the fully wired graph the conditional probability of hitting is higher for $e$ open than closed, weakly, by the preceding connection monotonicity at the target, with equality for a resulting loop. Averaging proves (3).

## Comparison of histories and conclusion

For $a,b$ in the interior, compare any two boundary wirings. By (2), the probability that $a$ connects to $b$ is the mass of multisets containing $b$ in the rooted distribution at $a$. The portion missing $S$ is common to both wirings. The remaining mass is at most $P^w(H_a)$ under either wiring, again by (2) since wiring all of $S$ overrides prior identifications. The absolute difference is therefore at most $P^w(H_a)$.

For an edge $e=ab$ the opening probability satisfies
$$
 P(e\text{ open})=\frac{v_e}{1+v_e}
 \left[q^{-1}-(q^{-1}-1)P(a\leftrightarrow b)\right].
$$
Connectivity here uses the full graph. This identity follows by separating closed-edge states according to connectivity of the endpoints and inserting $e$ with relative weight $v_e$ or $v_e/q$. It holds also for loops.

Now reveal the queried edges in order. Under any common history, delete previously closed edges and contract previously open edges. This leaves exactly the same base minor for every boundary partition. In particular the identification of the boundary can be postponed until after these operations. The two-point argument and the last identity give a diameter bound on the next conditional opening probability, equal to the prefactor in (1) times the fully wired hit probability **in this minor**. By (3) this last probability is bounded by the hit probability conditional on the history under $Q$, which is a mixture with updated weights. The event in the minor indeed represents the original hit event with the history fixed, since the contracted edges are known open.

Telescope the joint probability kernels on $F$, using $Q$ on the prefix and the fixed partition law on the suffix. The suffix cannot increase total variation, and the prefix averages the conditional hit probability exactly to $Q(H_{a_e})$. This proves (1).

Finally take $Q$ to be the finite-box marginal of the nonpercolating full-plane Gibbs law of Glazman and Lammers for $v_a v_b=q$. I take their Remark 2.8 as the existence input, as in the question. I do not rederive the extension from the symmetric case treated in detail in their paper. The Gibbs rule conditional on the exterior induces a boundary partition, hence the required mixture. Every fixed vertex has finite open component almost surely. Its probability of reaching the boundary tends to zero as that boundary recedes. Equation (1) proves the result, and also uniqueness among Gibbs laws with this conditional specification. For the isotropic finite-switch statement take a growing inner square around the query and condition on every exterior switch. As in the [positive loop law of the isotropic preprint](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Self-dual-random-cluster-interfaces-below-one-September-23-2026/build/sections/00-conventions.tex), a fixed planar completion of the outer ports gives a primal boundary partition. Indeed the boundary curves of a planar thickening of the open primal graph and the cap trees number $2k_\pi(A)+|A|+c$, by Euler characteristic, where $c$ is independent of the inner edge set $A$. Loop weight $\sqrt q$ therefore gives exactly the inner FK weights up to a common factor, with both odds $\sqrt q$. Each queried switch is the local pairing specified by its primal edge. Bound (1) is uniform in the induced partition, so averaging the exterior preserves the limit. This use of nonpercolation as an input differs from inferring it from uniqueness.

## Original session evidence

The [timestamped excerpts](trace.md) give the source lookup, the initial proof draft containing the choice of one endpoint and the common-minor argument, the finite check and its output, a contemporaneous progress message and the manuscript readback. They are selected original events. The key paragraphs are in the 20:26:54 UTC tool message. The 20:27:58 UTC counts are checks on a finite graph only.

## Reproduction

Run **python -B -X utf8 check.py** from this directory with the Python 3 standard library. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check covers selected steps only.
