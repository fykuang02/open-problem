# A comparison with one ordinary level sample

Use the notation of [Comparison](comparison.md). There is no need to match the two susceptibility levels exactly. The following test keeps **one original thermal draw** and replaces the other shape's level by an independent uniform draw. The resulting distribution of its forward displacement is determined by only two correlation rows.

Take
$$
 S\sim\pi_A,\qquad T\sim\operatorname{Unif}[M,2M]\ \text{independent of }S,
 \qquad Y\mid T=t\sim L_{B,t}
$$
with the last draw independent of $S$. Here $R_{A,s}(w)$ denotes the reverse return sum at level $s$, and $L_{B,t}$ the conditional forward law at level $t$. Then
$$
 \boxed{\quad
 \mathbb E\,\frac{R_{A,S}(Y)}{R_{B,T}(Y)}
       \le C_A' \frac{W_B(M)}{W_A(M)},\qquad
 \Pr(Y=w)=\frac{G_{B,b_B(2M)}(w)-G_{B,b_B(M)}(w)}M .
 \quad}                                                       \tag{1}
$$
This is a bound for the ratio, with no unknown disconnection probabilities needed to define the two reverse experiments. Each starts at the same realized displacement, using its own temperature. Both returns use the fair sign convention.

## 1. Proof and a more general sampling rule

Put $c_M=\int_1^\infty ds/(M^2+s^2)$ and let $\omega_M$ denote the normalized law of this integrand. At arbitrary $s,t$, the conditional mean of the ratio, given these levels, is bounded by
$$
 \sum_{w\ne0}\frac{A_{B,t}(w) R_{A,s}(w)}{\mathcal A_B(t)}
     \le C_A \frac{\mathcal A_A(s)}{\mathcal A_B(t)} .
$$
In this display the sum is exactly the conditional mean, by [Kernel (2)](../signed-drift/kernel.md). The upper bound uses [Domination (1)](domination.md). Changing the $S$ law by the factor $\mathcal A_A(s)$ leaves $c_M\,d\omega_M(s)/(2W_A)$. Thus one can more generally sample $T$ from any kernel $K(s,dt)$ satisfying
$$
 \int\omega_M(ds)K(s,dt)\ \le\ C_0\,\omega_M(dt)
$$
as measures. Indeed the resulting integral is bounded by $C_A C_0 W_B/W_A$. This kernel extension applies to the expectation bound. The endpoint formula in (1) uses the specified uniform marginal of $T$ under the actual experiment. The identity kernel gives [Comparison (2)](comparison.md) by Markov. The independent uniform draw works with $C_0=5\pi/2$ since $c_M\le\pi/(2M)$. To obtain the second equality of (1), integrate $\partial_t G_{B,b_B(t)}=L_{B,t}$ with respect to uniform $t$. Both rows have value one at the origin. Their nonnegative difference sums to $M$.

## 2. A necessary pattern on an ordinary interval

Suppose $W_A/W_B\ge M^\delta$, $\delta>0$, and fix $0<\epsilon<\delta$. Then
$$
 \Pr\{R_{B,T}(Y)\le M^{\delta-\epsilon} R_{A,S}(Y)\}
      \le C_A' M^{-\epsilon}.                                  \tag{2}
$$
Consequently, outside a set of pairs $(s,t)$ of $\pi_A\otimes\operatorname{Unif}[M,2M]$ probability $O(M^{-\epsilon/2})$, at least $c_B M^{3/2}$ different root displacements in the region (5) of [Comparison](comparison.md) at level $t$ satisfy the strict reverse inequality. Indeed at such a pair the conditional failure probability is at most $M^{-\epsilon/2}$. Use (4)–(6) of that note with $t$ in place of $s$. The count now depends on $M$ even when the first shape samples atypical susceptibility levels.

A related statement fixes the set of displacements **before** sampling either level. For the marginal law of $Y$ in (1), outside a set of mass $O(M^{-\epsilon/2})$, each $w$ satisfies
$$
 \Pr\{R_{B,T}(w)>M^{\delta-\epsilon}R_{A,S}(w)\mid Y=w\}
     \ge 1-M^{-\epsilon/2}.                                     \tag{3}
$$
Here the conditional density of $T$ is proportional to $L_{B,t}(w)$ on the ordinary interval, while $S$ retains its original law. This follows from (2) by conditioning on the displacement first. By (4) of [Comparison](comparison.md) averaged over $t$, the good set again contains at least $c_B M^{3/2}$ sites for large $M$.

## 3. An explicit sufficient comparison

For the independent draws above it would suffice that, in each ordering of the shapes, the event $R_{B,T}(Y)\le e^{o(\log M)}R_{A,S}(Y)$ has probability at least $e^{-o(\log M)}$. This follows from (1), without assuming existence of an exponent to deduce $D_n\to0$. One concrete sufficient condition is that the comparison hold on a set with probability bounded below after deleting arbitrary $o(M)$ total length from the uniform interval and $o(M^{3/2})$ displacements at each pair of levels. Indeed such deletions together remove $o(1)$ probability.

There is still an essential asymmetry. A uniform draw on the **first** side would not cancel its density factor. And even with the second side freely randomized as above, we have no lower bound on the probability of comparable returns at arbitrary fixed coupling ratios. Thus the signed criterion has been relaxed, with no proof that it always holds.
