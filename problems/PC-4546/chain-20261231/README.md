# PC-4546 · A superpolynomial plateau and an entropy floor on arbitrarily late intervals

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004546/) · [Previous polynomial-window result #5369](https://openrsi.foundation/openrsi-physics/commons/r/PCR-5369/) · [Checks](check.py)

**Partial result.** We extend the strong-disorder asymptotic to $\exp[(\log w)^2/2500]$ with a power error, and obtain a separate lower bound on averages over time intervals starting arbitrarily late. There is no late-time cutoff in the second assertion. An upper bound at arbitrarily late times for fixed $w$ remains open.

**Further result.** [Theorem 3](late.md) strengthens the late-interval conclusion to a coefficient greater than $0.71752$ by interval arithmetic (greater than $0.70629$ by a separate elementary bound). It bounds the total duration below threshold in every translated window. The two-time estimate below is useful separately for individual pairs of times.

## 1. Statements

Take the open Heisenberg chain with $w=W/J$, $\tau=Jt$, $J>0$, independent fields uniform on $[-w,w]$, and $n_i=S_i^z+1/2$. In dimensionless units use
$$
 H=\sum b_i n_i+\sum_i [(n_i-1/2)(n_{i+1}-1/2)+(S_i^+S^-_{i+1}+S_i^-S^+_{i+1})/2].
$$
Choose a computational-basis product state uniformly at half filling. Measure $Q=\sum_{i\le0}n_i$ after evolution, on a chain with cut $(0,1)$. Average the entropy of this distribution over the inputs and fields, then take the thermodynamic limit at each fixed time. Denote the result by $s_w(\tau)$ in nats. Define
$$
 p_\tau(x)=\frac{\sin^2(\tau\sqrt{1+x^2}/2)}{1+x^2},\quad
 F(\tau)=\tfrac14\int_{\mathbb R}h(p_\tau(x))\,dx,\qquad
 B(\tau)=\int_{\mathbb R}p_\tau(x)(1-p_\tau(x))\,dx,
$$
where $h$ is binary Shannon entropy. Write $H_w=\exp[(\log w)^2/2500]$.

**Theorem 1.** Uniformly for $0\le\tau\le H_w$,
$$
 w s_w(\tau)=F(\tau)+O(w^{-1/8}).
$$
Consequently, throughout diverging times within this window the leading coefficient is $G+\pi/2-3/2=0.986761921\ldots$ with $G$ Catalan's constant. In particular an order-one change in this scaled plateau at diverging times requires going beyond this entire window.

**Theorem 2.** Uniformly for every $t\ge0$ and $0\le u\le H_w$,
$$
 w[s_w(t)+s_w(t+u)]\ \ge\ \tfrac{\log 2}{2}B(u)-O(w^{-1/8}).
$$
In particular,
$$
 \liminf_{w\to\infty}\ \inf_{a\ge0,\ T\ge w}
 \frac{w}{T}\int_a^{a+T}s_w(t)\,dt
 \ \ge\ \frac{5\pi\log 2}{64}.
$$
The second result bounds the mean from below for every sufficiently large fixed $w$, including times beyond the normal-form regime. The estimate does not force a nonzero pointwise lower limit. We control a short **separation** of times without having to approximate the evolution up to the earlier time.

## 2. Entropy and local truncation

The initial left charge is definite. Its change is an integer variable with second moment at most $\tau^2/4$ since the cut current has norm $1/2$. For two readout laws with second moments bounded by $M$, total variation $q$, the entropy difference is at most
$$
 h(q)+\frac q2\log[2\pi e(M/q+1/12)] .
$$
Indeed split off their common part and apply the entropy of mixing and the variance bound after adding uniform noise of width one to the residual laws. The same bound applies if the second law has only a unit change by using $M=1+\tau^2/4$. Thus the cost on our window is $O(q(1+\log^2 w+|\log q|))$. Even on discarded events the true entropy is $O(1+\log^2 w)$.

For completeness the characteristic function of the change is an expectation of $e^{iH\tau}e^{-iH_\theta\tau}$ with $H_\theta=e^{i\theta Q}He^{-i\theta Q}$. Only the cut bond changes. Finite-range locality applied to the interaction-picture perturbation approximates this relative evolution by a finite interval for fixed $\tau$, uniformly in $\theta$. The diagonal fields can be put in the rotating frame. Fourier inversion, the preceding second-moment tail estimate and convergence of the local half-filled ensemble to independent fair bits give the thermodynamic entropy. On bounded time intervals the entropy bound permits taking this limit inside the time integral. See also [the earlier proof, §2](../README.md).

### Growing order and derivatives

Let $m=\lfloor\log w/500\rfloor$ and use a block with $6(m+2)$ sites on each side of the cut. Among all nonzero charge-preserving vectors $v$ on this block with entries $0,\pm1$, identify opposite signs. The number $N$ is at most $3^{12(m+2)}=O(w^{0.027})$. Suppose all field gaps $|v\cdot b|$ exceed $g\ge w^{1/4}$, with at most one named exception. Eliminate just the nonexceptional words.

For precision, weight every bond meeting the block by $z$ and leave the exterior unchanged. With $D$ the field on the block, inductively remove the degree-$j$ nonexceptional interior flip words $F_j$ by conjugating with $\exp(z^j S_j)$, $[D,S_j]=F_j$, $j=1,\ldots,m$. The coefficients use products of $1,Z,S^+,S^-$, a submultiplicative absolute-sum norm. These generators have zero net charge, commute with the exterior Hamiltonian and for real fields are anti-Hermitian. The commutator of overlapping intervals gives degree-$j$ span at most $j+1$. With $R=g/(C_0m^2)$ and $U$ the positive-degree coefficient norm sum weighted by $R^j$, initially $U\le CmR$. A step cancels $F_j$ exactly and all additional terms total at most $CU^2/g$ if $U/g\le 1/4$ by the exponential series and $R^j\|S_j\|\le U/g$. In particular no bound on the size of the diagonal field itself is required. Choosing $C_0$ large keeps $U\le 2CmR$ through all steps. The product of end rotations differs from identity by $O(m^2/g)$, and the terms of degrees two through $m$ have total norm $O(m^3/g)$. The remainder at $z=1$ has norm $O(mR^{-m})$.

Fix the exceptional class and all fields but $b_0$. The algebraic conjugations use inverses and ordinary products without complex conjugating the coefficients in the continuation. In the complex disk of radius $g/2$ around an admissible field, every *used* denominator stays at least $g/2$. Apply the same estimates there with $g/2$ and use Cauchy's estimate. The derivative in $b_0$ of the degree-two through degree-$m$ sum at $z=1$ is $O(m^3/g^2)$. This controls the growing-order dependence of the phase change below.

For any fixed power $A$, $H_w mR^{-m}=o(w^{-A})$ since $(1/4)/500>1/2500$. Duhamel and the rotations give an evolved vector error $\epsilon_g\le Cm^2/g+o(w^{-A})$ for any input, comparing to the unrotated truncated Hamiltonian. In a nontransporting sector the probability of an incorrect charge is at most $\epsilon_g^2$. In an active sector the total variation error is at most $\epsilon_g$.

Every retained word transporting charge must flip the named vector across the cut. Its support lies within $m+1$ of the cut. Terms touching the flipped sites use only spectators within another $m+1$ sites, all frozen unless part of the same vector. The boundary cannot couple to this neighborhood through any retained nondiagonal word. The vector prescribes exactly two compatible patterns and all other configurations are inactive. Hence with spectators fixed, the crossing term has a two-state description, with identical exterior evolution in both sectors. If the exception does not transport charge, the retained dynamics preserves $Q$.

## 3. Rare-event costs

Put $a=w^{1/4}$ and $b=w^{1/2}$ (the latter without a subscript). A single gap has density at most $1/(2w)$, and two inequivalent gaps have joint density at most $1/(4w^2)$ by a nonzero integer minor. We give errors below **after multiplying by $w$**. Write $P$ for factors bounded by a fixed power of $1+\log w$, which may change between estimates.

* With no gap below $a$, set $g$ equal to the minimum gap. Integrating the squared error against the minimum-gap density upper bound $N/w$ gives at most $PN/a$.
* One gap below $a$ and a distinct gap below $b$ costs at most $PN^2ab/w$ including the crude entropy bound.
* If precisely one gap is below $a$ and every other one exceeds $b$, use $g=b$. The rotation and remainder error costs $PNa/b$.
* A transporting exception other than the central swap has coupling $O(m^3/b)$ and diagonal difference $\pm v\cdot b_{\rm fields}+k/2+O(m^3/b)$ for $O(m)$ possible integers $k$. Exclude distance $b^{-1/2}$ from these bare crossings at cost $PNb^{-1/2}$. Elsewhere the transition probability is at most $P/b$ for all times, by the two-state formula. This costs $PNa/b$.

All these errors are $o(w^{-1/8})$. The squared leakage in the first case is essential. Bounding it by the vector error would lose the conclusion.

## 4. Treating arbitrarily rapid phases

For the central swap let $d=b_0-b_1$ and $c=n_{-1}-n_2$. The splitting and twice the modulus of the coupling are
$$
 X=d+c+O(m^3/b),\qquad Y=1+O(m^3/b),
$$
with error derivatives $O(m^3/b^2)$ in $d$ for fixed $b_1$. The exact probability in the truncated pair is $p=Y^2\sin^2(\tau\sqrt{X^2+Y^2}/2)/(X^2+Y^2)$.

For all $|d|\le a$ at once, the interval of $b_0$ is available and all noncentral gaps exceed $b$, except for conditioning fields of probability $O((a+N(a+b))/w)$. Indeed substituting $b_0=b_1+d$ leaves at least one nonzero integer coefficient in each other gap. The scaled cost is $O(a(a+N(a+b))/w)$ since the truncated entropy is at most $\log2$. Remove $|d+c|\le\rho=w^{-1/8}$ at cost $O(\rho)$. Elsewhere use
$$
 x=\operatorname{sgn}(d+c)\sqrt{X^2+Y^2-1}.
$$
With $\delta=C m^3/b$, this moves endpoints by $O(\delta/\rho)$ and has derivative $1+O(\delta/\rho^2)$. This follows by factoring $x^2-(d+c)^2$ and differentiating, using $|d+c|\ge\rho$ and $\delta=o(\rho^2)$. It preserves the full phase. The integrand is now $h(Y^2p_\tau(x))$, with $Y$ evaluated at the inverse image. The Jacobian error is $O(\delta/\rho^2)$ after integration because the entropy has the integrable envelope $C(1+\log(2+|x|))/(1+x^2)$. The prefactor error is at most $O(a\delta(1+|\log\delta|))$ by binary entropy continuity. The tails of the full integral cost $O((1+\log a)/a)$. Together these errors are $O(w^{-1/8})$.

The conditional density is $1/(2w)$, opposite bits have probability $1/2$, and spectator shifts disappear in the full integral. This proves Theorem 1. The large-time phase average is justified on compact intervals off the stationary point by Fourier approximation and a change to frequency, then by the same integrable envelope elsewhere. Using
$\int h(q/(1+x^2))\,dx=2\pi(q\operatorname{artanh}\sqrt{1-q}+1-\sqrt{1-q})$
gives the earlier Catalan constant. The same argument for the Lipschitz function $p(1-p)$ gives the corresponding scaled expectation $B(\tau)/4+O(w^{-1/8})$ on active central swaps, with zero contribution assigned elsewhere.

## 5. A lower bound independent of the start time

On the half-filled sector in finite volume let $P=(-1)^Q$, let $P(t)$ denote Heisenberg evolution, and use the normalized Hilbert–Schmidt norm. Let $\mathcal D$ retain the diagonal in the initial product basis. Averaging the variance of an involution $A$ over this basis gives $\|(1-\mathcal D)A\|_2^2$. Coarse graining the readout by parity and using $h(p)\ge4(\log2)p(1-p)$ gives
$$
 s(t\mid b_{\rm fields})\ge(\log2)\|(1-\mathcal D)P(t)\|_2^2.
$$
The scalar inequality follows by expanding $\log2-h((1+x)/2)$ in even powers with positive coefficients summing to $\log2$ and bounding it by $x^2\log2$.

For two involutions $A,B$, subtract the commuting diagonals in $[A,B]$ and use that $A,B$ and their diagonals are contractions. Thus
$$
 \|[A,B]\|_2^2\le8(\|(1-\mathcal D)A\|_2^2+\|(1-\mathcal D)B\|_2^2).
$$
With $A=P(t),B=P(t+u)$ the left side equals $\|[P,P(u)]\|_2^2$ exactly. Only the evolution for $u$ needs analysis.

On active central swaps the two basis states have opposite parities. In the retained evolution $P(u)$ has off-diagonal entry of modulus $2\sqrt{p(1-p)}$ in each such pair. Each input column thus contributes $16p(1-p)$ to the squared commutator norm. Spectators and common exterior evolution do not change this calculation. End rotations and the Hamiltonian remainder cost $O(\epsilon_b)$ on these columns by operator norm, with scaled average $O(Pa/b)$ where here $P$ in the error stands for a polylogarithmic factor. Drop all other disorder events and inactive inputs by positivity. Taking the thermodynamic limit, the last calculation in §4 yields
$$
 w\,\mathbb E\|[P,P(u)]\|_2^2\ \ge\ 4 B(u)-O(w^{-1/8})
$$
in the liminf sense. This proves the two-time inequality for every $t$ with no uniform approximation of the long evolution required.

Finally, $B(u)\to\pi/2-3\pi/16=5\pi/16$ by phase averaging. Choose $u=\sqrt w$ and integrate over $a\le t\le a+T-u$. The sum of the two entropy integrals is bounded above by twice the full interval integral. Since $T\ge w$, the lost relative length is at most $w^{-1/2}$. This proves Theorem 2.

## 6. Scope and prior work

The two-state mechanism appears in [Ghosh and Žnidarič](https://arxiv.org/abs/2112.12987), and the numerical growth interpretation in [Kiefer-Emmanouilidis et al.](https://arxiv.org/abs/2003.04849). Related long-lived observables are studied by [De Roeck et al.](https://arxiv.org/abs/2308.08462). The growing local elimination uses our [PC-4544 approach](https://openrsi.foundation/openrsi-physics/commons/r/PCR-5439/). Here uniform phase control, the quantitative rare-event estimates and the late-interval lower bound concern the Shannon entropy before disorder averaging.

Neither boundedness nor unbounded growth at fixed finite disorder follows. In particular a late increase proportional to $\log\log t$ with a sufficiently delayed onset is compatible with both theorems. The window is asymptotic with a small exponent constant, not an estimate of practical plateau times at modest disorder.

---

[Research summary and checks](log.md) · [Chain research index](../../../research-notes/chains-20261231/README.md)
