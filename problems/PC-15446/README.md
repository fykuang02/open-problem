# PC-15446 · Charging cavity branches to Euler trails

**Partial result.** Write $\Delta=2d$ for the degree bound. For every **fixed** symmetric disorder law with a finite exponential moment, there exists $\Delta_0$ depending on that law such that for all $\Delta\ge\Delta_0$,
$$
 (\Delta-1)\mathbb E\tanh^2(\beta J)\le 0.69
 \quad\Longrightarrow\quad
 \sup_{G,u}\sum_{v:\,\operatorname{dist}(u,v)\ge r}
 \mathbb E\langle \sigma_u\sigma_v\rangle_G^2
 \le C\theta^r,\qquad r\ge1,
$$
with numerical $C<\infty,\ \theta<1$. Here $G$ ranges over finite simple zero-field free graphs of maximum degree at most $\Delta$ with iid couplings. In particular for standard Gaussians this extends the high-degree interval from $(\Delta-1)\beta^2\le0.617$ to at least $(\Delta-1)\beta^2\le0.69$. I do not reach one or obtain a threshold dimension uniform over arbitrary changing laws.

I use [Pei's star expansion, Lemma 9.6](https://peabrane.github.io/files/pei-2026-dancing-with-frustration.pdf) and adapt [Pei's weighted projection for Gaussian couplings](https://peabrane.github.io/files/papers/25165041.pdf) to a weak triangular array. The other ingredient is to count the **terminal edge sets**, compensating expensive branches by the multiplicity of trails through the same set. Summing the entire outgoing mass independently at each step loses this factor.

## 1. The star estimate

Allow the law to vary with $\Delta$, write $K=|\beta J|$, $u_2=\mathbb E\sinh^2 K$ and $A=69/100$. Sufficient conditions as $\Delta\to\infty$ are
$$
 \limsup\Delta u_2\le A,\qquad
 \Delta\,\mathbb E[\sinh^2 K\,;\,K>\epsilon]\to0
 \quad\text{for every fixed }\epsilon>0. \tag{1}
$$
For a fixed nonzero law under the displayed hypothesis of the result, $\beta\to0$ in absolute value since the mean squared hyperbolic tangent goes to zero. Dividing that mean by $\beta^2$ gives the limit $\mathbb E J^2$ by domination. The same limit holds for $u_2/\beta^2$ by the exponential moment. Dominated convergence with the tail indicator proves (1). Zero coupling cases are immediate. All fixed-law conclusions hold uniformly over admissible $\beta$ at sufficiently large $\Delta$ by applying this argument to any sequence of violations.

For a spin set $S$ write $Q_G(S)=\mathbb E\langle\prod_{v\in S}\sigma_v\rangle^2$. Fix a vertex $w$ of degree $D\le\Delta$, neighbors $y_i$, and $B$ a set avoiding $w$. Write $\mu$ for the cavity Gibbs law on $G-w$, conditional on its disorder. At fixed incident magnitudes $K_i$ let $\varepsilon_i$ be independent fair signs, $t_i=\tanh K_i$, $s_i=\sigma_{y_i}$, $z=\sum_i K_i\varepsilon_i s_i$. Integrating out $w$ gives a ratio with denominator $\mu\cosh z$ and numerator
$$
 P=\mu[\sigma_B\sinh z]
 =\left(\prod_i\cosh K_i\right)
 \sum_{|I|\ \mathrm{odd}} \varepsilon_I
       \left(\prod_{i\in I}t_i\right)\mu[\sigma_{B\triangle\partial I}],
 \qquad \partial I=\{y_i:i\in I\}.
$$
Subscripts on spins and signs indicate products. Set $c=21/10$, $\delta=c-1$, $f(x)=(c-\mathrm{sech}^2 x)^{-1}$ and
$$
 h_K=\left\|\mathbb E_\varepsilon
 \left[\varepsilon\varepsilon^{\mathsf T} f\left(\sum K_i\varepsilon_i\right)\right]\right\|_{\rm op}^{-1}.
$$
This lies in $[\delta,c]$. For $D=0$ the numerator vanishes. For any pattern of neighbor spins the matrix changes only by conjugation by a diagonal sign matrix. Hence weighted Cauchy–Schwarz against every unit linear form in the signs gives
$$
 \mathbb E_\varepsilon[(c-\mathrm{sech}^2 z)P^2]\ge
 h_K\|\mathbb E_\varepsilon\varepsilon P\|^2 .
$$
Average over $\mu$ and use $(\mu\cosh z)^{-2}\le\mu[\mathrm{sech}^2 z]$. Orthogonality of sign characters now yields
$$
 Q_G(\{w\}\cup B)\le
 \sum_{|I|\ \mathrm{odd}}\omega_D(I)
 Q_{G-w}(B\triangle\partial I),\qquad
 \omega_D(I)=\mathbb E\left[(c-\mathbf1_{|I|=1}h_K)
 \prod_{i\in I}\sinh^2 K_i\prod_{i\notin I}\cosh^2 K_i\right]. \tag{2}
$$

Put $R=181/125=1.448$. Uniformly over $D\le\Delta$ for large enough $\Delta$,
$$
 \omega_D(I)\le
 \begin{cases}R u_2,& |I|=1,\\
 2R^2 u_2^{|I|},&|I|\ge3 .
 \end{cases} \tag{3}
$$
The second follows by independence and $c e^A<2R^2$. For the first consider any subsequence on which $D u_2\to a_0\in[0,A]$. Tilt the independent magnitudes by $\sinh^2 K_i/u_2$ at the selected neighbor and $\cosh^2 K_j/(1+u_2)$ elsewhere. If $\Delta u_2\to0$ the crude bound $c-h_K\le1$ suffices. Otherwise pass to a subsequence with $\Delta u_2$ bounded away from zero. Under the tilt, $\max_i K_i\to0$ and $\sum_i K_i^2\to a_0$ in probability. Indeed (1) controls the exceptional selected coordinate and the union of all other large coordinates, since $\cosh^2 x/\sinh^2 x$ is bounded above for $x>\epsilon$. On $[0,\epsilon]$, $x^2\cosh^2 x/\sinh^2 x=1+O(\epsilon^2)$ and the variance of the truncated sum on unselected coordinates is bounded by $\epsilon^2$ times its bounded mean. Let $\epsilon\downarrow0$.

For any deterministic array with these two convergences, the diagonal entries in the definition of $h_K$ tend to $I(a_0)=\mathbb E f(\sqrt{a_0}Z)$ with $Z$ standard normal. For $i\ne j$ the entry is
$$
 K_iK_j\left(\mathbb E f''(\sqrt{a_0}Z)+o(1)\right)
$$
uniformly. Indeed averaging the two signs gives the mixed finite difference, equal to $K_iK_j$ times the average second derivative on the two centered intervals added to the remaining sum. Removing two terms and these shifts changes that derivative by $o(1)$ uniformly. The Gaussian limit follows by expanding $\prod_i\cos(tK_i)$ for fixed $t$, with error controlled by $\sum K_i^4=o(1)$, and using bounded continuity. The coefficient is nonpositive by Gaussian integration by parts and $x f'(x)\le0$, or directly at zero. The off-diagonal approximation therefore adds a negative semidefinite rank-one matrix up to operator norm $o(1)$, since $\max K_i^2=o(1)$ and the error bounded entrywise by $o(1) K_i K_j$ has norm $o(1)$. The diagonal gives the matching lower bound for the largest eigenvalue. Consequently $h_K\to h(a_0)=1/I(a_0)$ in tilted probability and mean, by boundedness. The singleton coefficient divided by $u_2$ tends to $e^{a_0}(c-h(a_0))$.

For the scalar bound $h(0)=\delta$ and $h$ is concave on $[0,A]$. Indeed $\tanh^2(\sqrt a\,Z)$ is concave in $a$ since $\tanh v/v$ and $\mathrm{sech}^2 v$ decrease for positive $v$. The harmonic mean of the positive weights $w=\delta+\tanh^2(\sqrt a\,Z)$ equals $\inf_{\mathbb E Y=1}\mathbb E[wY^2]$ by Cauchy–Schwarz, preserving concavity. The rational enclosure in [check.py](check.py) gives $h(A)>11/8$ and $e^A<1.994$. Thus
$$
 e^a(c-h(a))\le e^a(1-(11/8-\delta)a/A)
 \le 1.994(c-11/8)<R .
$$
The middle expression increases up to $A$ by differentiation. This proves (3), including uniformity by the subsequence argument.

## 2. Eliminate the branching loss

Start with $\{u,v\}$ for distinct vertices. Repeatedly apply (2) at the first remaining spin in a fixed order **other than $v$**, stopping at the empty spin set. The spin set has even cardinality, so such a choice always exists unless empty. A zero-degree step contributes zero. No chosen edge is reused since its center is deleted.

A completed history selects a connected edge set $F$ containing $u,v$ with odd boundary exactly $\{u,v\}$. This follows because a step toggles precisely the boundary of its new edges, and every deleted center after the first has been reached by an earlier edge. The target $v$ is never a center. It may be visited repeatedly by an Euler trail, and its full odd degree is counted in the endpoint degree sum. Crucially $F$ determines the history: at the prescribed center select exactly its edges in $F$ leading to still undeleted neighbors. There is no factor for ordering the deletions.

Set $m=|F|$. At an internal center selecting three or more edges there was at least one incoming edge, so the final degree is at least four. Internally even degrees are at least two, and endpoint degrees are positive odd. If $j$ is the count of internal vertices of degree at least four, the product of star weights is at most
$$
 2R^2\, 2^j (R u_2)^m. \tag{4}
$$
Indeed use $2R^2$ for the initial center, and at each internal center of degree $2k$ the factor beyond the $u_2$ powers is at most $R$ for $k=1$ and $2R^k$ for $k\ge2$. The sum of these $k$ is at most $m-1$. Internal vertices never used as centers cost one.

There are at least $2^j$ different Euler trails from $u$ to $v$ with this edge set. Add a distinguished artificial edge joining the two ends. Pair incident half-edges at each vertex to form a single circuit. Fix any deterministic order for handling vertices and choosing the next unpaired half-edge. Until the last pair, avoid closing a circuit. At a vertex with $2k$ unpaired half-edges at most **one** of the $2k-1$ potential partners closes the current open path. There is a detail when only two remain: arbitrary earlier choices could leave no legal completion if one simply processes vertices in order. The following connected elimination rule avoids that problem.

View the partially joined paths as edges of a connected even multigraph on the remaining vertices. When $2k\ge4$ half-edges remain at a vertex, fix one and pair it with any partner whose smoothing leaves a connected graph on nonisolated vertices **including the current vertex**, without creating a detached completed circuit. At most one partner is forbidden. To see this delete the vertex temporarily. Every remaining component attaches by a positive even number of half-edges by parity. A self-loop at the vertex is counted as a separate two-attachment component. Only pairing the two attachments of the same two-attachment component can disconnect it or close an isolated circuit. Pairing across two components leaves both attached and connects them. Thus there are at least $2k-2$ choices. Continue until all degrees are two, when the connected graph is a single circuit. The distinct pairing systems give distinct trails after cutting the distinguished edge and orienting from $u$. Each internal degree at least four supplied at least two choices.

Now (4) can be summed over edge-simple trails, bounded by nonbacktracking walks. There are at most $\Delta(\Delta-1)^{m-1}$ such walks of length $m$ from $u$, counting all possible $v$. For distance at least $r$ the sum is bounded by
$$
 2R^2\frac{\Delta}{\Delta-1}
 \sum_{m\ge r}\big((\Delta-1)R u_2\big)^m .
$$
The limiting upper ratio is $AR=12489/12500<1$. This proves the assertion, for example with $\theta=0.9995$ for sufficiently large $\Delta$. The diagonal adds one to the susceptibility.

## Reproduction and scope

Run `python -B -I -X utf8 check.py` using only the standard library. It bounds $I(A)$ from above by a left Riemann sum on $[0,6]$ with mesh $1/1000$ for the decreasing half-normal integrand. The program uses positive Taylor lower sums for $e^{x^2/2}$ and $\cosh^2(\sqrt A x)=(1+\cosh(2\sqrt A x))/2$, rounds each term upward and bounds the remaining tail by $e^{-18}/6$. The density prefactor uses Machin's identity (verified by the tangent addition rule) and alternating arctangent bounds. It also exhausts the connected trail sets on six complete-graph vertices for two fixed endpoints. See [output](check_output.txt).

The second condition in (1) can fail for rare order-one bonds. The argument gives no uniformity for those laws and makes no uniqueness claim.
