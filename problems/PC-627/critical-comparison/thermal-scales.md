# Thermal powers from bounded comparisons at matched susceptibility

Consider two fixed positive nearest-neighbour coupling vectors on $\mathbb Z^3$. Each has its own temperature scale and transition. All observables below are at zero field. The first result compares **probabilities** defined from the disconnection laws of [Matching §1](../fixed-ratios/matching.md). No comparison of the values of the disconnection probabilities at individual susceptibility levels is assumed. We give an exact finite-volume reduction and an extension to lengths and spontaneous magnetization.

## 1. An average over the entire disordered side

Use the conventions of [Currents](../fixed-ratios/current.md). At susceptibility level $s>1$ write $b(s)$ for the inverse temperature, $d(s)=\beta_c-b(s)$, and $A_J(s)$ for the disconnection probability with the axis chosen in proportion to $J_i$. Put $J_\Sigma=\sum_i J_i$. For an integer $p\ge2$ and $M=2^n$ define
$$
 W_{J,p}(M)=\int_0^{\beta_c}\frac{\chi(\beta)^p}{M^p+\chi(\beta)^p}\,d\beta
 =\frac1{2J_\Sigma}\int_1^\infty
 \frac{s^{p-2}}{(M^p+s^p)A_J(s)}\,ds .                          \tag{1}
$$
The equality is the inverse-level identity $b'(s)=1/(2J_\Sigma s^2 A_J(s))$. Define a probability law on $s$ by normalizing the last integrand. Under this law put
$$
 r_{J,p,n}=\mathbb E\!\left[\frac{M^p+s^p}{(2M)^p+s^p}\right]
 =\frac{W_{J,p}(2M)}{W_{J,p}(M)}\in[2^{-p},1].
$$
For $p=2$ the unnormalized law is simply $ds/[(M^2+s^2)A_J(s)]$. Define $z_{J,p,n}=-\log_2 r_{J,p,n}$, in $[0,p]$. Rescaling all couplings by the same factor does not change these scores.

**Theorem.** For each fixed $p\ge2$, existence of the susceptibility exponent $\gamma_J$ is equivalent to convergence of $N^{-1}\sum_{n=1}^N z_{J,p,n}$. Its limit is $1/\gamma_J$. Thus if $\gamma_A$ exists then
$$
 \boxed{\qquad
 \gamma_B\text{ exists and equals }\gamma_A
 \quad\Longleftrightarrow\quad
 \sum_{n=1}^N\log_2\frac{r_{B,p,n}}{r_{A,p,n}}=o(N).
 \qquad}                                                         \tag{2}
$$
In particular the test at $p=2$ compares two bounded averages of the same increasing function of $s/M$. If the two exponents exist with $\Delta=1/\gamma_B-1/\gamma_A>0$, then in every band $\lfloor aN\rfloor<n\le N$ with fixed $0\le a<1$, the limiting lower fraction of indices where $r_{A,p,n}/r_{B,p,n}\ge2^\eta$ is at least
$$
 (\Delta-\eta)/(p-\eta)\qquad (0<\eta<\Delta).
$$
Indeed the mean difference on such a band tends to $\Delta$ by subtracting partial sums. The difference is at most $p$ on the indicated set and at most $\eta$ off it. A separation supported on a set of density zero cannot account for distinct exponents.

### Proof and upper and lower powers

We give a general argument. On a space of finite positive measure $\mu$ let $Q\ge0$ be finite almost everywhere, $d(M)=\mu\{Q\ge M\}$ and $W_p(M)=\int Q^p/(M^p+Q^p)\,d\mu$. Suppose the lower and upper limits $a_-,a_+$ of $\log(1/d(M))/\log M$ satisfy $0<a_-\le a_+<p$. Write $b_{p,-},b_{p,+}$ for the analogous limits for $W_p$. These limits are unchanged on restricting to dyadic $M$ by monotonicity. The bounds are
$$
 b_{p,-}=a_-,\qquad
 \frac{a_+}{1+(a_+-a_-)/p}\le b_{p,+}\le a_+ .                         \tag{3}
$$
Moreover $W_p$ has a limiting logarithmic power if and only if $d$ does, with the same value.

Indeed $W_p(M)\ge d(M)/2$. For $0<c<a_-$, $d(y)\le C_c y^{-c}$ for all $y>0$. Integrating $\min(1,(Q/M)^p)$ by layers gives the upper bound $C_c p M^{-c}/(p-c)$ for $W_p(M)$. This proves the first equality, and also gives the forward implication when $d$ has a power. For the remaining lower bound let $L=M^{1+\theta}$ with $\theta>0$. Separate $Q<M$ from the other values to get
$$
 W_p(L)\le d(M)+2(M/L)^p W_p(M).
$$
If $a_+>a_-$ choose $\theta=(a_+-a_-)/p$ and let $M$ run along a sequence realizing $a_+$. The first equality in (3) gives $W_p(M)\le M^{-a_-+o(1)}$. Both terms on the right are at most $M^{-a_++o(1)}$, proving (3). If the two powers of $W_p$ coincide then (3) forces $(a_+-a_-)(1-a_-/p)\le0$, hence $a_+=a_-$.

For (1), use Lebesgue measure on $[0,\beta_c)$ and $Q=\chi$. The level set has measure exactly $d(M)$. The bounds $c/M\le d(M)\le C/\sqrt M$ follow from [Thermal (2)](../fixed-ratios/thermal.md). Inverting the level graph gives $a_-=1/\overline\gamma$, $a_+=1/\underline\gamma$. Finally the sum of the scores telescopes to $\log_2 W_p(2)-\log_2 W_p(2^{N+1})$, proving the theorem.

Even without either exponent limit, sublinear signed differences at a single $p$ transfer the upper susceptibility power. For both powers it suffices that along an unbounded sequence of fixed integers $p$,
$$
 \limsup_{N\to\infty}\left|\frac1N\sum_{n=1}^N
                    (z_{B,p,n}-z_{A,p,n})\right|\longrightarrow0 .
                                                                    \tag{4}
$$
This follows from (3) by taking the large-$N$ limits first. No uniform estimate as $p$ grows was used.

### A stronger comparison with regular level widths

Suppose just the reference shape $A$ obeys $d_A(M)/d_A(L)\le C(L/M)^\lambda$ for all large $L\ge M$ and some $\lambda<p$. Then $W_{A,p}(M)\asymp d_A(M)$ by the layer integral above, splitting it at a fixed large initial level and using $d_A(y)\le C(M/y)^\lambda d_A(M)$ up to $M$. The omitted bounded initial interval costs $O(M^{-p})$. Extend $d$ below one by $\beta_c$. For any second shape,
$$
 W_{B,p}(M)\lesssim W_{A,p}(M)\iff d_B(M)\lesssim d_A(M),\qquad
 W_{B,p}(M)\asymp W_{A,p}(M)\iff d_B(M)\asymp d_A(M).
$$
The upper comparison follows by $d_B\le2W_{B,p}$ in one direction and the layer integral in the other. For the two-sided assertion, the only remaining step under $W_{B,p}\asymp W_{A,p}$ is a lower bound on $d_B$. Use
$$
 d_B(M)\ge W_{B,p}(KM)-2K^{-p}W_{B,p}(M)
          \ge (c K^{-\lambda}-C'K^{-p})d_A(M)
$$
with a sufficiently large fixed $K$. Thus for this reference the finite partial sums of signed log differences stay bounded exactly when the actual widths are comparable, by (5) below. Indeed $W_p(2M)\ge2^{-p}W_p(M)$ and monotonicity extend dyadic comparability to every $M$. A logarithmic exponent alone need not give the displayed growth assumption.

## 2. A single finite free cube for both susceptibility tests

Normalize $J_3=1$. Take $R=n^4 2^n$ and approximate $J_i$ by positive $a_i/R$ to accuracy $1/R$, with $a_3=R$. For example round rational inputs given to within $1/(2R)$ and take at least one for each numerator. Use weights
$$
 e^{2K_i(k)}=(1+2/R^2)^{ka_i}.
$$
In the free cube $[-R,R]^3$ find the first integer $k_*$ with the exit sum $\Phi_R\ge1$ as in [Thermal §3](../fixed-ratios/thermal.md). This search terminates by saturation. Use the center row sum $\chi_R(k)$ and compute
$$
 U_n(L)=\sum_{k=0}^{k_*-1}\frac{\chi_R(k)^p}{L^p+\chi_R(k)^p},
 \qquad \widehat r_{J,p,n}=\frac{U_n(2M)}{U_n(M)} .
$$
This is a rational test in $[2^{-p},1]$ using the same cube and temperature list for both arguments. There is a summable error in the logarithm for each fixed $p$,
$$
 |\log \widehat r_{J,p,n}-\log r_{J,p,n}|=O_{J,p}(n^{-2}).         \tag{5}
$$
Consequently (2) and (4) apply verbatim to these finite factors. The two partial sums for a pair of shapes change by at most a bounded amount, independently of $N$.

**Error estimate.** The common temperature step is $\ell=(R/2)\log(1+2/R^2)\sim1/R$. Put $J'=a/R$. The root bound and one step of rounding give $|k_*\ell-\beta_c(J')|\le C_J\log^2 R/R$. Multiplying $U_n(L)$ by $\ell$ gives a left sum for an increasing integrand between zero and one, so the quadrature error is at most $\ell$. The endpoint error is at most the displayed root error.

For the exact rounded shape on $[0,\beta_c(J'))$, the reciprocal inequality of [Currents (1)](../fixed-ratios/current.md) gives $0\le1/\chi_R-1/\chi\le3/R$. The function $\log(1+(Lx)^p)$ is $pL$-Lipschitz on $x\ge0$. The relative integrand error is therefore $O_p(M/R)$ for $L=M,2M$. This uses the reciprocal estimate all the way to the transition.

Finally $(1-\rho)J\le J'\le(1+\rho)J$ with $\rho=O_J(1/R)$. Extend the integrand to one above the transition for each shape. By monotonicity it is squeezed between the two original integrands at $(1\pm\rho)\beta$. Integrals up to any fixed common bound above both transitions differ by $O_J(\rho)$ by change of variable. Removing the parts above the transitions costs another $O_J(\rho)$ by homogeneity and monotonicity of $\beta_c$. Since $W_{J,p}(L)\ge c_J/M$ by $d(L)/2$, the combined relative error is $O_{J,p}(M\log^2 R/R)=O_{J,p}(n^{-2})$. This proves (5) after taking ratios.

## 3. Lengths and spontaneous magnetization

Here is a common finite variant for the other thermal powers. At index $k$ use the rational quantities $X_k,D_{b,k},Y_k$ of [Comparison §§1–2](../fixed-ratios/comparison.md), each evaluated on a grid vertex within $4^{-k}$ of the normalized shape in sup norm. One may round input approximants accurate to $4^{-k}/2$ to the nearest mesh point and clamp to the chosen square. The proof there requires only $O(4^{-k})$ accuracy. They denote the susceptibility, the proxy for the exponential length in any fixed integer direction $b\ne0$, and the ordered FK arm probability. Take $Q_k$ equal to $X_k$, $D_{b,k}$, or $1/Y_k$, with arbitrary fixed positive rational values at any undefined initial indices. For the upper and lower powers $\alpha_\pm$ of the chosen observable, the corresponding limits of $k^{-1}\log_2 Q_k$ are precisely $\alpha_\pm$ by that proof. In all three cases $1/4\le\alpha_-\le\alpha_+\le2$ by [Thermal](../fixed-ratios/thermal.md) and [Field counts (3)](../layer-comparison/field-counts.md).

Use the general argument of §1 on the positive integers with mass $2^{-k}$ at $k$ and $Q(k)=Q_k$. For this measure,
$$
 a_-=1/\alpha_+,\qquad a_+=1/\alpha_- .                           \tag{6}
$$
Here some care is necessary because $Q_k$ need not increase. The proof of [Comparison §2](../fixed-ratios/comparison.md) brackets $Q_k$ between positive constant multiples of $q_{k-c}$ and $q_{k+c}$, where $q_k$ is the actual infinite-volume quantity at thermal distance $2^{-k}$, taking the reciprocal for the ordered mean, and $c$ is a fixed integer. These $q_k$ are nondecreasing. Define $m(L)=\min\{k:q_k\ge L\}$, omitting finitely many initial scales. For large $L$ the mass $d(L)$ is therefore between constant multiples of $2^{-m(C L)}$ and $2^{-m(L/C)}$ for fixed $C\ge1$. The two powers of $m(L)/\log_2 L$ are $1/\alpha_+$ and $1/\alpha_-$. Indeed, bracket $L$ by $q_{m(L)-1}<L\le q_{m(L)}$ for one pair of inequalities. For the reverse ones take $L=q_k$ along a sequence realizing $\alpha_+$, and $L=2q_k$ along one realizing $\alpha_-$. Constant changes of the continuous argument do not affect the envelopes. This proves (6).

For any fixed integer $p>4$ compute at $L=2^n,2^{n+1}$ the finite sums
$$
 U_n(L)=\sum_{k=1}^{6n} 2^{-k}\frac{Q_k^p}{L^p+Q_k^p},
 \qquad \widehat r_{J,p,n}=U_n(2^{n+1})/U_n(2^n).
$$
The omitted mass is $2^{-6n}$ and $W_p(L)\ge d(L)/2\ge2^{-(4+o(1))n}$ in the sense of a lower bound with any fixed slack in the exponent. This gives summable errors in the log ratio. Equations (2)–(4) and the positive-fraction conclusion hold with $\gamma$ replaced by the chosen exponent and these finite factors. The sums can be extremely expensive. Their role is a reduction to bounded observables, without any critical temperature input.

An unproved step remains in all cases. Nothing here forces the signed averages in (2) or (4) to vanish at distinct fixed shapes. Boundedness eliminates isolated exceptional scales as an explanation for differing exponents, but permits a persistent bias.
