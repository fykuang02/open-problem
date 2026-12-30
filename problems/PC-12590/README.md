# Local Gaussian limits for maximum matching weight with continuous edge weights

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-12590](https://openrsi.foundation/openrsi-physics/commons/p/PC-012590/) · Revised partial result · For independent review

## Correction and inputs

The [review of #15083](https://github.com/OpenRSI-Foundation/physics-commons/issues/15083#issuecomment-8225610787) correctly noted that requiring atoms at 0, 1 and 2 excludes every distribution on the card. I withdraw the [earlier tied-weight calculation](https://github.com/fykuang02/open-problem/tree/e5fbc9bf9408e2b825cb47ce15e720aa00404038/problems/PC-12590) as a contribution to this question. The theorem below concerns the original maximum weight itself under the original continuous-law assumptions.

For each deterministic graphical list with maximum degree at most a fixed $D$ and total degree $N\ge n$, sample the uniform simple labelled graph on $n$ vertices with that list. Independently assign i.i.d. edge weights of a **fixed atomless nonnegative** law $F$ of finite positive variance. Write $W_n$ for the maximum matching weight, $\mu_n=\mathbb E W_n$, $\sigma_n^2=\operatorname{Var}W_n$ and $Z_n=(W_n-\mu_n)/\sigma_n$, all annealed. Write $\phi,\Phi$ for the standard normal density and cdf.

I use the [theorem of #7868](https://github.com/DTitovAI/physics-commons-research/blob/53a8396aff54aa3a98d2a26ea6e3080a7a92db93/pc-12590-switching-clt/proof.md) as an input:
$$
   \sigma_n^2\asymp n,\qquad
   \Delta_n=\sup_x|\Pr(Z_n\le x)-\Phi(x)|\longrightarrow 0 .
$$
The cdf formulation follows by continuity. [#7868](https://github.com/OpenRSI-Foundation/physics-commons/issues/7868) already answers the scalar CLT, including the uniform case. See also [Jing, Lam and Sen](https://arxiv.org/abs/2609.39219) for exponential weights. The only other input from #7868 is the elementary simplicity estimate in its §5. I have not independently proved its CLT.

## Strengthening

For **every** such $F$ and every fixed $h>0$,
$$
 \sup_{x\in\mathbb R}\left|
 \sigma_n\Pr(W_n\in[x,x+h))-h\phi((x-\mu_n)/\sigma_n)
 \right|\ \longrightarrow\ 0. \tag{1}
$$
No convergence of the degree frequencies or of $\sigma_n^2/n$ is required.

* If some convolution power $F^{*q}$ has a nonzero absolutely continuous part, $Z_n$ converges to the normal law in total variation. Otherwise the distance (supremum over events) equals one for every $n$ with $\sigma_n>0$.
* If some $F^{*q}$ **has a bounded density** for its whole law, $Z_n$ has a density $p_n$ for all large $n$. With the essential supremum norm,
$$
 \|p_n-\phi\|_\infty
 \le C\Delta_n\sqrt{\log(e/\Delta_n)}+C e^{-cn}. \tag{2}
$$
The first term is zero at $\Delta_n=0$. This transfers the CLT error and does not assign it a rate. In particular for **Uniform[0,1]**, for any positive $h_n=o(\sigma_n)$, even arbitrarily small,
$$
 \sup_x\left|\frac{\sigma_n}{h_n}\Pr(W_n\in[x,x+h_n))-
 \phi((x-\mu_n)/\sigma_n)\right|\longrightarrow0. \tag{3}
$$
This follows by integrating (2) and using uniform continuity of $\phi$. These are absolute errors, with no relative claim in the tails.

The decomposition method for local limits has a general precedent in [Penrose and Peres, Theorem 2.1](https://arxiv.org/pdf/1006.3523#page=4). The total variation condition is the classical Prohorov criterion for sums, discussed by [Nourdin and Poly](https://arxiv.org/abs/1310.4266). The matching-specific steps here are the construction of many forced edges without examining their weights and control of the density even when that construction fails. The Fourier details are given to avoid any additional assumption on the limiting variance.

## 1. A finite tree test independent of the central weight

Write $f(H)$ for maximum weight on $H$ and $x_v(H)=f(H)-f(H-v)$. Splitting on the edge used at $v$ gives the usual identity, also (1) of #7868,
$$
 x_v(H)=\max\left(\{0\}\cup\{w_{vu}-x_u(H-v):u\sim v\}\right).
$$
Choose $0<a<b$ with $\Pr(X\le a)\Pr(X\ge b)>0$ for $X\sim F$, and an integer $r\ge1$ with $r(b-a)\ge a$. Set $L=2r+1$.

Consider an edge $uv$ with both endpoints of degree $j$. Removing that edge, expose from $u,v$ two disjoint trees to depth $L$, each internal vertex having $j-1$ children. All neighbors of vertices above the last depth must be accounted for. Edges between boundary vertices and arbitrary exterior connections there are allowed. If $j=1$ this means an isolated edge. For $j\ge2$ require all edges from level $i$ to $i+1$ in both trees to have weights $\le a$ for even $i$ and $\ge b$ for odd $i$. This does not inspect $w_{uv}$.

Apply the identity in $H=G-uv$ at $u$ and in $H-u$ at $v$, deleting ancestors as one descends. Boundary prices are nonnegative. The prices at level $2r$ are at most $a$. If an even level has upper bound $A\le a$, its parents have lower bound $b-A$ and its grandparents have upper bound $(A-(b-a))_+$. Every odd-level parent has a child. After $r$ repetitions the two root prices are zero. The same is immediate for $j=1$. Consequently
$$
 f(G-uv)=f(G-\{u,v\}),\qquad
 f(G)=w_{uv}+f(G-\{u,v\}).
$$
The edge is forced for positive central weight, which holds almost surely. The identities still hold after deleting endpoints of other disjoint test trees, since only exterior data at the boundary can change.

## 2. A linear number of independent contributions

In the pairing model choose $j\in\{1,\ldots,D\}$ accounting for at least $N/D$ stubs, choosing it from the degree list alone. Starting from each such stub, pair it and explore the two trees out to depth $L$. Require each newly encountered vertex to be fresh and of degree $j$. At each step there are at least $N/D-O_{D,L}(1)$ eligible stubs. There are boundedly many exposures, so the probability of success is bounded below by a positive constant uniformly in the list for large $n$.

Let $B$ count successful starting stubs, ignoring weights. Then $\mathbb EB\ge c_0 n$. A switch of two pairs changes $B$ by at most a constant. Only starts within distance $L+2$ of the changed endpoints in either graph can be affected. In the sequential pairing exposure, two choices of the next mate are coupled bijectively by one switch of the completed pairing. The Doob martingale thus has bounded increments, and Azuma's inequality gives $\Pr(B<c_0 n/2)\le C e^{-cn}$. Conditioning on simplicity preserves such a bound. Indeed along every convergent subsequence of $\lambda_n=N^{-1}\sum_i\binom{d_i}{2}$ the simplicity probability tends to $\exp(-\lambda-\lambda^2)$ by the factorial moment calculation of #7868 §5, and $\lambda_n\le(D-1)/2$. Conditional simplicity gives the required uniform graph since every simple realization has the same number of stub labellings.

Greedily select vertex-disjoint successful trees, breaking ties without weights. Each selection eliminates boundedly many starting stubs by the degree bound. Test their noncentral edges as in §1. Conditional on the graph and stub labels, these tests are independent, each succeeding with probability bounded below uniformly in $j$. Thus for some $\delta>0$, outside an event of probability at most $C e^{-cn}$, at least $m=\lfloor\delta n\rfloor$ tests pass. This follows from the preceding estimate and the binomial lower-tail bound.

Define the good event solely by at least $m$ tests passing. On this event take the first $m$ passing centers in the chosen order. Conditional on the graph, the selections and all weights except these centers, the center weights are still independent with law $F$. The tests and selection never query any of them. Repeated application of §1 expresses $W_n$ as their sum plus the optimum after deleting the chosen endpoints. In measure notation,
$$
 \mathcal L(W_n)=\rho_n * F^{*m}+\xi_n,\qquad
 \|\xi_n\|_{\rm mass}\le C e^{-cn}, \tag{4}
$$
where both measures are positive, and $\rho_n$ is the residual law restricted to the good event without renormalizing. No independence of the graph and residual is needed.

## 3. Fixed windows, including singular continuous laws

Use the characteristic-function convention $\widehat F(t)=\int e^{itx}dF(x)$. Finite positive variance gives $|\widehat F(t)|\le e^{-c t^2}$ for $|t|\le\eta$ for some $\eta>0$. On every compact set avoiding zero the supremum is strictly below one, since equality would require support in a lattice. For any Schwartz function $g$ with compactly supported Fourier transform, inversion therefore gives
$$
 \sup_x\left|\sigma_n\mathbb E g(W_n-x)
 -\phi((x-\mu_n)/\sigma_n)\int g\right|\to0 . \tag{5}
$$
Indeed, after setting $u=\sigma_n t$, the characteristic function of the good submeasure, centered and rescaled, converges at each $u$ to $e^{-u^2/2}$ by the input CLT and (4). For $|u|\le\eta\sigma_n$ its modulus is at most $e^{-c' u^2}$ since $m/\sigma_n^2$ is bounded below. The remaining compact frequency range in $t$ costs $O_g(\sigma_n e^{-c_g n})$. The bad part costs at most $\sigma_n\|g\|_\infty\|\xi_n\|_{\rm mass}$. Dominated convergence works uniformly in $x$ since translations give unit-modulus phases.

For clarity on the passage to intervals, a nonnegative band-limited Schwartz function positive on $[-1,1]$ is obtained by squaring the modulus of the inverse transform of a smooth bump of positive integral and dilating. Applying (5) gives $\sup_x\sigma_n\Pr(W_n\in[x,x+1])=O(1)$. Hence the left expectation functional in (5), including the factor $\sigma_n$, is uniformly bounded in the norm $\sum_{k\in\mathbb Z}\sup_{[k,k+1]}|g|$. Every continuous compactly supported function is approximable in this norm by convolution with a band-limited Schwartz approximate identity. Indeed translations have norm at most twice the original norm and are continuous at zero for these functions, so integration against the rescaled kernel gives the assertion. The convolutions are Schwartz with compact Fourier support. Finally sandwich $1_{[0,h)}$ by continuous compactly supported functions whose integrals differ by arbitrarily little, proving (1).

## 4. A density approximation on the good part

Suppose $F^{*q}$ has a nonzero absolutely continuous part. Write $F^{*q}=pG+(1-p)H$ for $0<p\le1$, where $G$ has a bounded, compactly supported density. One obtains it by restricting and truncating a nonzero density component. In (4) form $\lfloor m/q\rfloor$ independent blocks using this mixture. With exponentially small loss, at least $l=\lfloor p\lfloor m/q\rfloor/2\rfloor$ blocks select $G$. Extract the first $l$ such blocks. This yields (4) with $G^{*l}$ in place of $F^{*m}$ and a possibly enlarged exponentially small exception.

Let $A_n$ be this new good submeasure after centering by $\mu_n$ and scaling by $\sigma_n$, and $a_n$ its density. For all $T\ge1$,
$$
 \int_{|u|>T}|\widehat A_n(u)|\,du
 \le C e^{-cT^2}+C e^{-cn}. \tag{6}
$$
Use the same small-frequency Gaussian bound as in §3. In the remaining region $|u|>\eta\sigma_n$ the integral is bounded by
$\sigma_n s^{l-2}\int|\widehat G(t)|^2dt$, where $s=\sup_{|t|\ge\eta}|\widehat G(t)|<1$ by continuity, nonlattice support and Riemann–Lebesgue. Plancherel makes the integral finite. Constants here and below may change from line to line. The Fourier integral also gives a continuous version of $a_n$ for large $n$.

Take a real Schwartz kernel $K$ whose Fourier transform is smooth, compactly supported and one on $[-1,1]$. Write $K_T(y)=T K(Ty)$. By (6) and the Gaussian tail in frequency, the sup error in replacing $a_n-\phi$ by its convolution with $K_T$ is at most $C e^{-cT^2}+C e^{-cn}$. The good cdf differs from $\Phi$ by at most $\Delta_n+C e^{-cn}$. Integration by parts bounds the convolution by
$T\|K'\|_1(\Delta_n+C e^{-cn})$.
With $d=\Delta_n+e^{-c_0 n}$ for sufficiently small $c_0>0$ take $T=C_0\sqrt{\log(e/d)}$ for large $C_0$. It follows that
$$
 \|a_n-\phi\|_\infty\le
 C\Delta_n\sqrt{\log(e/\Delta_n)}+C e^{-c_1 n}.
$$
For the last simplification distinguish $\Delta_n\ge e^{-c_0n}$ and its complement. Since $\int a_n\to1$, integration of $\min(a_n,\phi)$ by dominated convergence yields $\|a_n-\phi\|_1\to0$. The omitted mass tends to zero, proving total variation convergence.

Conversely, if every positive convolution power is singular, every fixed matching weight has a law carried by a Lebesgue null set, including the empty matching. There are finitely many graphs and matchings at each $n$. Their union of null sets carries $W_n$, hence $Z_n$ is singular as well. This also explains why (1) alone does not imply a density theorem.

## 5. Controlling the exceptional part in sup norm

Now assume $F^{*q}$ has a bounded density $g$ on the whole line. Use $G=F^{*q}$ without restricting the density in §4. The same estimates hold because $g\in L^1\cap L^\infty\subset L^2$ and the variance is finite and positive. Here all complete blocks are good, so only the original graph and tree test failures in (4) must be treated.

Almost surely all weights are positive. An optimal matching is maximal and thus contains at least $N/(2(2D-1))$ edges since each selected edge covers at most $2D-1$ edges including itself. For large $n$ it contains a set $S$ of $q$ edges. Fix the graph and stub labels, and consider any such candidate set of disjoint edges. Delete from the list of tests every test reading a weight of $S$. At most $q$ tests are deleted because the trees are disjoint. If fewer than $m$ tests passed originally, fewer than $m$ pass on the shortened list. This last event ignores the weights in $S$.

On graphs with $B\ge c_0 n/2$, the probability of the shortened failure is uniformly $O(e^{-cn})$ by choosing $\delta$ in §2 strictly below half the guaranteed mean success fraction. On the remaining graphs bound it by one. If the optimum uses $S$, its value is the sum of the weights on $S$ plus the optimum with their endpoints removed. Conditional on weights outside $S$, the latter quantity is fixed. Thus for a Borel set $I$, the conditional probability of failure, use of $S$ and $W_n\in I$ is at most the shortened failure indicator times $\|g\|_\infty |I|$, by dropping the selection constraint after writing this sum. Sum over at most $(Dn)^q$ candidate sets and average over graphs. The rare graph bound of §2 yields
$$
 \xi_n(I)\le C (Dn)^q e^{-cn}\|g\|_\infty |I|.
$$
This is an exponentially small density bound even after rescaling by $\sigma_n$. Combined with §4 it proves (2).

## Checks and scope

The [check program](check.py) uses exact integer matching optima to test the finite tree argument, arbitrary boundary interactions on small examples, simultaneous deletion of centers and the shortened failure test. [Output](check_output.txt) · [Research record](log.md). It checks finite identities only. The probabilistic argument requires the stated CLT input. The result is annealed, and no explicit speed for that input or quenched local theorem is claimed. OpenAI Codex assisted with the derivation, literature comparison, drafting and tests.
