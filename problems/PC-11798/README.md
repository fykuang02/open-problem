# PC-11798 · Gaussian front fluctuations at every fixed order in the gates

## Results and relation to the existing solution

Use the circuit and probes of the problem. Expose independent Haar layers in operator propagation order. For a coherent time process use prefixes in this order. Each one-time marginal is the one in the question, with the matching chosen at the starting site. Let $F_t=X_t-\mathbb E X_t$. Decompose it orthogonally by subsets of **individual independent gates** (Hoeffding or ANOVA decomposition). Let $F_t^{[k]}$ be the sum of terms involving exactly $k$ gates. This definition uses the actual Haar variables, without modeling them by independent classical noise fractions.

Write $p=(1+q^2)^{-1}$, $r=1-p$, $\kappa=4pr$. There are universal coefficients for this ensemble
$$
 b_k\ge0,\quad b_1>0,\quad \sum_{k\ge1} b_k<\infty,\qquad
 c_k=\frac{8b_k}{\sqrt{\pi\kappa}} .
$$
For every fixed finite set of positive orders, jointly as processes on $0\le u\le1$,
$$
 T^{-1/4} F_{\lfloor Tu\rfloor}^{[k]}
 \ \Longrightarrow\ \sqrt{c_k}\,B_k(\sqrt u),
 \tag{1}
$$
with independent standard Brownian motions. The process statement uses the paired centre defined below with a uniformly negligible difference for the actual centre, as proved in §6. Variances at $u=1$ converge to $c_k$ in this normalization.

For a second circuit $G_\alpha$ independently keeping each gate of $G$ with probability $\alpha$ and redrawing it otherwise, **without changing either marginal**, we get for $0\le\alpha<1$
$$
 \lim_{t\to\infty} t^{-1/2}\mathbb E[F_t(G)F_t(G_\alpha)]
 =\sum_{k\ge1} c_k\alpha^k .
 \tag{2}
$$
The conditional mean $\mathbb E[F_t(G_\alpha)\mid G]$ itself has a Gaussian limit at scale $t^{1/4}$ with variance $\sum c_k\alpha^{2k}$. In particular the first-order term is a nondegenerate, explicitly specified Gaussian contribution to the original front. The result is independent of the chosen normalized traceless initial operator.

[Qian, #2881](https://github.com/OpenRSI-Foundation/physics-commons/issues/2881) already obtained the almost-sure diffusive-scale profile, two-sided $t^{1/4}$ centre bounds and a weak noise description. I use the microscopic current and contact estimates from that work, recalled below. The additions concern limiting laws, cross-covariances and their coefficients. The unresolved issue is variance escaping to arbitrarily high order. Equations (1)–(2) do **not** assume that this escape is absent. The original white-noise question is in [Nahum, Vijay and Haah, §II.B](https://arxiv.org/abs/1705.08975). Compare also the replica studies listed on the card, [arXiv:2506.10191](https://arxiv.org/abs/2506.10191) and [arXiv:2611.23207](https://arxiv.org/abs/2611.23207).

## 1. Microscopic current and contact estimates

Let the gate at centre $z$ process layer $s$ to $s+1$, and let $\mu_s(z)$ be the total weight ending in its two sites. The normalized Hilbert–Schmidt operator vector, projected onto identity on the strict right and the traceless pair space at $z$, has reduced positive matrix $R_{s,z}$ on the pair after tracing out the left. Its trace is $\mu_s(z)$. Let $Q$ project onto traceless-left times identity-right, of dimension $q^2-1$. With $\mathcal U$ the fresh Haar adjoint on the pair, put
$$
 J_s(z)=\operatorname{Tr}(Q\mathcal U R_{s,z}\mathcal U^\dagger)-p\mu_s(z).
$$
These gate variables are conditionally centred given earlier layers, by irreducibility of the adjoint on traceless matrices (matrix units follow by diagonal phases and two-level rotations). Given the past they are independent within a layer. Each depends on only its own gate in that layer. The paired weights send $p\mu+J$ to $z-1$ and $r\mu-J$ to $z+1$. The paired centre $Y_t=\sum z\mu_t(z)$ therefore satisfies
$$
 Y_t-\mathbb E Y_t=-2\sum_{s<t,z}J_s(z),\qquad |X_t-Y_t|\le1/2.
 \tag{3}
$$
The relevant operators are supported in finite cones at every finite time.

Translate the initial centre to zero. Let $P$ be the biased walk with probabilities $p,r$ for left and right, $h_s=P^s\delta_0$, $u_s=\sum h_s^2$, and $K_s=\sum_z(h_s(z-1)-h_s(z+1))^2$. Then
$$
 K_s=(u_s-u_{s+1})/(pr)=O((s+1)^{-3/2}),\qquad
 u_s\sim(\pi\kappa s)^{-1/2}.
$$
Indeed $u_s$ is the average of $(1-\kappa\sin^2\theta)^s$ over a period. Scale near both maxima and use Gaussian domination. In particular $\sum K_s=1/(pr)$.

For completeness, $S_s=\mathbb E\sum_z\mu_s(z)^2\le C/\sqrt{s+1}$. Conditional current variance is bounded by $(pr-\delta)\mu_s^2$ for some $\delta>0$: after normalizing the incoming matrix to trace one, the outgoing fraction $l$ has mean $p$, and $\mathbb E l(1-l)>0$ by connectedness and full support of Haar measure. Compactness gives a uniform gap. By iteration of (3)'s mass rule and orthogonality,
$$
 S_s=u_s+\sum_{i<s} K_{s-1-i} B_i,\quad
 B_i=\mathbb E\sum_z J_i(z)^2\le(pr-\delta) S_i.
$$
For $s-i\le\epsilon s$ use induction with the bound $C/\sqrt{i+1}$ and choose $\epsilon$ small enough that $(1-\delta/(pr))/\sqrt{1-\epsilon}<1$. For older terms use $S_i\le1$ and the kernel tail. This proves the assertion. A consequence needed below is
$$
 \limsup_{n\to\infty}\sqrt n\,\mathbb E\|P^R\mu_n-h_{n+R}\|_2^2
 \ \le C/\sqrt R,\qquad R\ge1.
 \tag{4}
$$
The same iteration gives the sum over $i<n$ of $K_{n+R-1-i}B_i$. For $i<n/2$ use $K=O(n^{-3/2})$ and $\sum B_i=O(\sqrt n)$. For later terms sum the kernel tail.

## 2. Mixing through an averaged strip

Here is a local statement accounting for all string degrees of freedom, including the possibility of incoming coherences. Call a gate centre **occupied at the right edge** if it contains the last nonidentity symbol. Fix an integer $h\ge1$ and condition on the last $h$ layers through the current gate $(s,z)$ inclusive. Its conditional mean is denoted $J_s^{(h)}(z)$. One may disregard the other gates of layer $s$. Further reveal all layers strictly before $n=s-h+1-R$, leaving $R\ge1$ consecutive complete layers averaged, and denote the resulting conditional mean $J_s^{(h,R)}(z)$.

After averaging one full layer an arbitrary incoming operator outer product becomes a diagonal law on strings. Indeed each gate twirl projects the local outer product onto its identity and traceless scalar blocks, independently on disjoint pairs. A nonempty pair outputs a uniform nonidentity pair symbol, an empty pair stays empty. The mean over the $R$ layers thus uses this classical update from the initial diagonal law. We can take a product operator basis with one identity and $q^2-1$ traceless symbols.

The following features of that update will be useful.

1. Start from a single occupied site. After at least one layer, conditional on the left and right endpoints, their symbols are uniform nonidentity and the intervening symbols are independent uniform among all $q^2$ choices. When they coincide use just one nonidentity symbol. For induction the two edge pairs either coincide or separately redraw nonempty pairs. Conditional on an edge advancing to the outer site its other symbol is unrestricted uniform. Conditional on moving inward the outer site is empty. All complete interior pairs preserve uniform product law. Mixtures over earlier endpoints preserve the stated conditional law.
2. For a general initial string start a second process from just its rightmost symbol. Couple both by using the same random output whenever a pair is nonempty in both. At every layer the two strings agree from the second process's **left** endpoint to the far right. Indeed the pair containing that endpoint is active in both and all pairs to its right have identical inputs. Thus the right endpoints coincide.
3. For the single seed the two marginal endpoints move apart at mean speed $2(r-p)>0$, up to bounded offsets. Each gate-centre marginal is an ordinary biased walk. Binomial tails and a union bound show that their separation after $R$ layers is at most any fixed $a$ with probability $\le C_a e^{-cR}$.

For a basis string at the top of the averaged strip, the current after the remaining gates is a bounded function of a patch of size $O(h)$ around $z$ and is zero unless its right endpoint is within $O(h)$ of $z$. To verify this, the measurement defining the current has identity operator-space observable on the entire left, the pair projection at the gate, and vacuum projection on the strict right. Conjugating it backwards through $h-1$ layers leaves the two exterior factors unchanged outside the expanding patch. A vacant patch and vacant right cannot produce the required nonempty output. This also gives the support statement.

In evaluating this function replace the input pattern behind the endpoint in the patch by uniform equilibrium symbols as in item 1. By items 2–3, for each initial paired centre $x$ the replacement error at $z$ is bounded by a nonnegative kernel of $z-x$ with $\ell^1$ norm $C_h e^{-cR}$. Explicitly take twice the probability of the bad separation event with the endpoint within the required distance of $z$, summed if needed over the two seed positions in the original pair. Summing over $z$ costs only a fixed number of sites. This bound is uniform in the retained gates and in earlier data. The equilibrium-symbol approximation itself is a linear function of $P^{R-1}\mu_n$: from a centre $y$ at the penultimate slice, the actual endpoint lands on its left or right site with probabilities $p,r$, and the inward pattern is now fixed in distribution. Each coefficient is bounded and supported on $|y-z|\le C_h$. This describes the entire kernel without conditioning on a rare endpoint.

Subtract the same approximation with earlier gates averaged. Young's inequality and $S_n=O(n^{-1/2})$ control the two error kernels. For the main part use (4) with $R-1$. Since $n=s-O_{h,R}(1)$,
$$
 \limsup_{s\to\infty}\sqrt s\sum_z
 \mathbb E|J_s^{(h,R)}(z)-J_s^{(h)}(z)|^2
 \ \le C_h(R^{-1/2}+e^{-cR}),\quad R\ge2 .
 \tag{5}
$$
The constant can grow with $h$. No uniform mixing claim for arbitrary retained depth is used.

## 3. Finite windows and their response coefficients

For a fully averaged past use the same single-seed law after $s-h+1$ layers. The penultimate distribution is $h_{s-h}$. Replacing it locally by $h_s(z)$ gives a fixed bounded function $j_h$ of the retained gates in the patch, translated to the final gate, with
$$
 \sum_z \mathbb E|J_s^{(h)}(z)-h_s(z)j_h(G_{s,z})|^2=o(s^{-1/2}).
 \tag{6}
$$
Here $G_{s,z}$ denotes the translated window. More explicitly, compute $j_h$ by summing over all allowed penultimate centres within reach, **unit mass at each centre**, producing the two endpoint sites and the uniform inward symbols as in §2, then applying the last $h-1$ operator gates and the current. This uses only a finite-dimensional Haar integral for any fixed $h$. Contributions outside the window vanish. To check (6), the bad-separation contribution decays exponentially, and for each fixed permitted offset $a$ the squared $\ell^2$ error between $h_{s-h}(z+a)$ and $h_s(z)$ is $O_h(s^{-3/2})$. Expand $h_s=P^h h_{s-h}$ and telescope the finitely many lattice shifts by two using $K_{s-h}$. All offsets have the matching parity.

For independent variables the orthogonal decomposition is obtained by multiplying, for each gate, either its expectation operator or identity minus that expectation. Denote the orthogonal projection onto total order $k$ by $\Pi_k$. These products commute with conditional averaging on any set of gates. Every nonzero component of $J_s(z)$ uses the terminal gate $(s,z)$ and no other gate on that layer. This remains true after both window projection and order projection. Thus terms with distinct terminal gates are orthogonal, and terms from different orders are orthogonal as well.

Set $b_{h,k}=\mathbb E|\Pi_k j_h|^2$. By (6) and the contact asymptotic,
$$
 \lim_{s\to\infty}\sqrt{\pi\kappa s}\sum_z\mathbb E|\Pi_k J_s^{(h)}(z)|^2=b_{h,k}.
$$
Increasing $h$ retains more orthogonal terms, so these constants increase to $b_k$. Their sum over all $k$ is bounded uniformly in $h$ by the contact bound, hence $\sum b_k<\infty$. At order one the only possible gate is the terminal gate. The equilibrium input matrix at unit incident mass is $rQ/(q^2-1)+p(I-Q)/(q^2(q^2-1))$, since the arriving left-site endpoint came from the previous right outcome. It follows that
$$
 b_1=q^{-4}\operatorname{Var}_{\mathcal U}
 \operatorname{Tr}(Q\mathcal U Q\mathcal U^\dagger)>0.
$$
The identity and swap give different values, and the function is continuous.

## 4. Removing the window for fixed order

Fix $k$. Choose $k$ disjoint consecutive age intervals starting at age 1, where age zero is the terminal layer. If the next interval starts at $h$, take its length $R$ so large that the right side of (5) is below $\epsilon/k$. Then continue starting at $h+R$. Let $H$ be one more than the largest covered age. A term of order at most $k$ reaching age at least $H$ contains the terminal gate and must skip every gate of at least one whole chosen interval. For that interval the term occurs in $J_s^{(h,R)}-J_s^{(h)}$. Thus by orthogonality and the union bound on **squared norms**,
$$
 \limsup_s\sqrt s\sum_z
 \mathbb E|\Pi_k(J_s(z)-J_s^{(H)}(z))|^2\le\epsilon .
$$
This argument permits arbitrarily poor dependence of the mixing constant on the fixed window length. It yields the exact order-$k$ asymptotic for the untruncated current. Summing over layers and using (3) gives $t^{-1/2}\operatorname{Var}\Pi_k Y_t\to c_k$. Doob's inequality bounds the mean square of the maximum over prefixes of the normalized discarded current by $O(\epsilon)$ in the limit, since the difference is a martingale.

## 5. Gaussian processes

For fixed $h,k$ replace the centred paired position at order $k$ by the martingale with increments
$$
 -2\sum_z h_s(z)(\Pi_k j_h)(G_{s,z}).
$$
Finitely many initial layers can be omitted. Equation (6), terminal orthogonality and Doob's inequality give a negligible maximal error at scale $T^{1/4}$. Each increment is bounded by a constant depending on the fixed window, since $\sum h_s=1$. Its conditional variance is bounded by $C_h u_s$ by independence of the current terminal gates conditional on earlier rows. Its expectation is $4b_{h,k}u_s$. Conditional cross-variances for different orders have mean zero. All conditional variance entries for rows separated by more than $h$ are independent. The variance of the sum of these entries up to $T$ is consequently at most $C_h\sum_{s<T}u_s^2=O_h(\log(T+1))$. After dividing the bracket by $\sqrt T$ this gives convergence in probability to the diagonal functions $8b_{h,k}\sqrt u/\sqrt{\pi\kappa}$. Uniform convergence follows by monotonicity for each fixed linear combination and continuity of the limits, then polarization.

The [martingale functional central limit theorem](https://arxiv.org/abs/0712.1929) now applies: bounded normalized jumps tend to zero, predictable brackets converge to deterministic continuous functions, and the limiting time change is $\sqrt u$. Equivalently apply the ordinary linear-bracket theorem at times $\lfloor T u^2\rfloor$ and undo that time change. The limiting coordinates are independent Brownian motions with the displayed variances. Letting $h$ increase, the maximal estimate of §4 gives the corresponding assertion for the full fixed orders.

## 6. The actual centre and the unresolved high orders

The correction from the paired to the physical centre at time $t\ge1$ is a deterministic constant plus $\sum_z J_{t-1}(z)$ up to the sign convention for the shift. It is bounded in absolute value by $1/2$. Its order projection need not be bounded pointwise by the same constant. Instead apply §§4–5 to the paired process: its **maximum normalized one-step increment** converges to zero in probability because its limit is continuous. The projected correction is half that increment in magnitude after centering. This proves (1) for the physical centre, and the bounded unprojected correction is negligible also for the fixed-time variance.

For independent gate replacement the conditional expectation operator acting on order $k$ is multiplication by $\alpha^k$, by expansion of the commuting gate averages. Equation (2) follows from orthogonality and the uniform $O(\sqrt t)$ total variance in §1: after order $K$ the normalized tail is at most $C\alpha^{K+1}$. The same argument in $L^2$ proves the Gaussian statement for the conditional mean. In particular,
$$
 \liminf t^{-1/2}\operatorname{Var}F_t\ \ge\ \sum c_k.
$$
Equality with a limit is equivalent to absence of escaping normalized variance in the orthogonal tail. Under that additional condition the unmodified centre also has the corresponding Gaussian limit by truncation. No such condition has been imposed in the results above.

## Reproduction

Run `python -I -B check.py` with NumPy. The check enumerates the conditional symbol laws on small cones, tests the terminal response by explicit adjoint matrices and checks the accumulated contact normalization. It does not fit a limiting fluctuation law.
