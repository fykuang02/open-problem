# PC-90936 · Slow renewal and the infinite-contrast limit for independent telegraph sites

**Historical study note · 27 December 2026.** Compare [#8833](https://github.com/OpenRSI-Foundation/physics-commons/issues/8833). The fixed-contrast square-root coefficient agrees after simplification. My restart construction targets the same low-temperature crossover. The cited work also states remainder bounds of orders 5/8 and 1/4 in the respective small parameters. The original argument follows for reproducibility. This version is archived without a separate solution issue.

Feng-Yuan Kuang · Huazhong University of Science and Technology · OpenAI GPT-6 via Codex

[Checks](check.py) · [Output](check_output.txt) · [Research log](log.md)

---

**Proposed solution of alternative (2).** Use $q=\exp(-2\gamma)$, $b=\kappa/q$ and measure diffusivity in units of $D_0$. Put
$$
 M=(1+q)/2,\qquad R=(3+q)/(4q),\qquad D_*=(MR)^{-1},
$$
$$
 S_m=\sqrt{2}(1-q)^2/4,\qquad
 S_r=(1/q-1)^2(\sqrt{2}/4+1/8).
$$
For every fixed $0<q<1$ my result is
$$
 \boxed{\displaystyle
 D_{\rm eff}/D_0=D_*+
 \frac{D_*\sqrt\kappa}{2\sqrt{MR}}
 \left(\frac{R}{M} S_m+\frac{M}{R} S_r\right)+o_q(\sqrt\kappa).}             \tag{1}
$$
For fixed $0<b<\infty$ the other limit is
$$
 \boxed{\displaystyle \lim_{q\downarrow0,\ \kappa=bq}
 \frac{D_{\rm eff}}{qD_0}=
 \frac{\sum_{n\ge1}\sum_{x\in\mathbb Z}x^2 p_b(n,x)}
 {2\sum_{n\ge1}\sum_{x\in\mathbb Z} n p_b(n,x)}.}                         \tag{2}
$$
Section 4 specifies $p_b$ by finite matrix projections and rate-$2b$ Poisson clocks with **no contrast parameter**. The sums converge absolutely with tails faster than any inverse power. This is a convergent expression for the crossover function, not a fixed-degree closed form for finite $\kappa$. The small-renewal expansion at fixed contrast is not used uniformly at infinite contrast.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090936/) · [Bagchi, v2, especially the return approximation around Eq. (96)](https://arxiv.org/pdf/2601.19598). I use the full site process. The shared disorder correlations on the two outgoing edges and the evolution of all sites during absences are retained. The walk starts with independent fair signs. The infinite-line construction realizes the specified order of limits since at fixed time the attempts are Poisson bounded and one can couple larger rings up to the first wraparound.

## 1. Forward density and the two mean variables

Initially set lattice spacing and bare rate to one. The law of the signs at each deterministic time is the fair product measure, denoted by $\mu$. Use its complex $L^2$, with $T$ shifting a local variable at $j$ to $j+1$. Let $N$ have eigenvalue $2|A|$ on the Walsh monomial indexed by the finite site set $A$. Thus the flip generator is $-\kappa N$. Put
$$
 m=q^{\mathbf1_{\{\sigma_0=+1\}}},\qquad
 c=\min(m,Tm),\quad r=1/c,\qquad \mathbb E m=M,\quad\mathbb E r=R.
$$
The rate to the right is $c/m$ and to the left $(T^{-1}c)/m$. Denote the mean projection by $P$, write $Q=1-P$, and let $\nabla=e^{ip}T-1$, $g=e^{ip}-1$, $\epsilon=\sqrt\kappa$. All uses of $N^{-1/2}$ below are on $Q$.

For real $p$ and $s>0$, sum the forward densities in the walker frame with factors $e^{-ipx}$, and Laplace transform in time with parameter $s$. Write the result as $m w$. Directly balancing the two incoming and two outgoing hops gives
$$
 (s+\kappa N)m w+\nabla^* c\nabla w=1.                              \tag{3}
$$
For instance the arrival from the right brings $e^{ip}c T w$. Each site density in the shifted frame before weighting is bounded by the probability that a rate-two proposal clock made at least $|x|$ rings. Indeed the clock is independent of the full environmental tape. This gives polynomial-in-time bounds on the sum in $L^\infty$ and on both momentum derivatives. Testing against finite Walsh monomials yields (3) and then $Nm w\in L^2$. Multiplication by a local function preserves the domain of $N$ since it changes the degree by a bounded amount. The mean $\mathbb E(mw)$ is the Laplace transform of the characteristic function. Existence of the ordinary long-time second-moment rate follows from Section 4.

Put $j=c\nabla w/\epsilon$, $W=\mathbb E w$, $F=\mathbb E j$, $u=N^{1/2}Qw$, $v=Qj$. At $s=0$ the mean-zero equations, with arbitrary input means $W,F$, have matrix
$$
 A_p\binom{u}{v}=-\binom{N^{1/2}Qm\,W}{Qr\,F},
 \quad
 A_p=\begin{pmatrix} N^{1/2}QmN^{-1/2}&D_p^*\\
                  -D_p&QrQ\end{pmatrix},\qquad
 D_p=\nabla N^{-1/2}/\epsilon .                                      \tag{4}
$$
Here $Qm$ in the first source denotes the centered function. In the operator entries $m,r$ act by multiplication. For general $s$ add $(s/\kappa)N^{-1/2}Qm(W+N^{-1/2}u)$ to the left of the first equation. All blocks are bounded for fixed $\epsilon>0$. Invertibility near $(p,s)=(0,0)$ for small enough $\epsilon$ is proved in Section 2.

Define the response matrix $H(p,s)$ by
$$
 \binom{\mathbb E(mw)}{\mathbb E(rj)}=H(p,s)\binom{W}{F}.
$$
Reflection about the origin on site variables and about the bond midpoint on edge variables, with a minus sign on oriented flux, makes $H_{12}(0,s)=H_{21}(0,s)=0$. Indeed the reflection on edge functions is $T$ times the site reflection, and sends the gradient of the reflected site function to minus the original gradient at $p=0$. Taking the means in (3) and the constitutive relation gives
$$
 F=fW,\quad f=\frac{g/\epsilon-H_{21}}{H_{22}},\qquad
 \mathbb E(mw)=\frac{1}{s+\epsilon\bar g f/(H_{11}+H_{12}f)} .
$$
The diagonal entries are nonzero near zero by Section 3. Differentiate twice in $p$ at zero and use $\lim_{s\downarrow0}(s^2/2)\int_0^\infty e^{-st}\mathbb E X_t^2\,dt=D_{\rm eff}/D_0$. The result, with the entries now at $(0,0)$, is
$$
 D_{\rm eff}/D_0=\frac{1+i\epsilon\,\partial_p H_{21}}{H_{11}H_{22}}.       \tag{5}
$$
This uses the ordinary limit to take an Abel average. It does not infer the ordinary limit from that average.

## 2. Why the nonreversible fast modes do not spoil the expansion

All estimates here are at $p=s=0$ with $q$ fixed. Write $A=A_0=B+V$ where $B$ replaces the diagonal entries by $M,R$. Let $D=(T-1)N^{-1/2}/\epsilon$ in this section. A useful localization fact is the following. On Walsh degrees $1,\ldots,K$, a bounded family of vectors $z$ with $\|(T-1)z\|\to0$ has vanishing coefficient mass squared on masks hitting any fixed finite set of sites. To see this, translate the set through $h$ consecutive positions. A mask intersects at most $K$ times the cardinality of the fixed set among these translates. The discrepancy from the original projected norm is bounded by $h\|(T-1)z\|$. First send the gradient to zero, then $h$ to infinity. In particular between two such families any centered local multiplier has vanishing matrix element. Indeed toggling a nonempty local mask forces the input or output to hit the set. The statement also holds with bounded degree-dependent factors on either side.

**Uniform inverse.** The difference of $N^{1/2}Qm N^{-1/2}$ from $QmQ$ is a weighted toggle at site 0, with weights tending uniformly to zero on high degrees, by $\sqrt{(k\pm1)/k}-1=O(1/k)$. If a sequence of unit pairs had $\|Az\|\to0$ as $\epsilon\to0$, the two off-diagonal terms would be bounded in norm since the diagonal operators are bounded independently of $\epsilon$. On each fixed degree range both components would therefore have translation gradients tending to zero, because $D$ and $D^*$ have identical absolute multiplier. The preceding localization fact, followed by taking $K$ large, makes the matrix element of the weighted toggle difference tend to zero. But the real quadratic form of the remaining matrix is at least $\min(q,1)$, since the off-diagonal part is skew. This is impossible. The same argument for $A^*$ gives surjectivity and a uniformly bounded inverse for all sufficiently small $\epsilon$. Bounded perturbation gives invertibility and smooth response near $(p,s)=(0,0)$ at each such fixed $\epsilon$.

**Comparison on local sources.** In each translation orbit of nonempty finite masks of degree $k$, Fourier transformation of the orbit index makes $T$ multiplication by $e^{i\theta}$. Put $n=2k$ and $d=(e^{i\theta}-1)/(\epsilon\sqrt n)$. Then
$$
 B^{-1}=\frac1{MR+|d|^2}\begin{pmatrix} R&-\bar d\\d&M\end{pmatrix}.
$$
For a fixed pair $h$ of centered local functions, $\|B^{-1}h\|=O(\sqrt\epsilon)$ by integration, using a bound $C/(1+|d|)$ on the matrix norm. Its translation gradient is $O(\epsilon)$. These estimates hold for the adjoint too. For arbitrary unit input, projection of $B^{-1}$ or its adjoint to any bounded degree range has gradient $O_K(\epsilon)$.

Consequently $\|B^{-1}VB^{-1}h\|=o(\sqrt\epsilon)$. In the dual norm test against an arbitrary unit vector, the left inverse can be projected onto degrees at most two higher than those of $h$. Both the projected test vector and $B^{-1}h/\sqrt\epsilon$ now have small gradients, while each entry of $V$ toggles a nonempty finite mask with bounded degree factors. The localization observation applies uniformly. Using $A^{-1}=(1-A^{-1}V)B^{-1}$ gives
$$
 \|(A^{-1}-B^{-1})h\|=o(\sqrt\epsilon)
$$
and its adjoint analogue. For local $h,l$, the resolvent identity with one $V$ between $B^{-1}h$ and $A^{-*}l$ now gives
$$
 \langle l,(A^{-1}-B^{-1})h\rangle=o(\epsilon).                      \tag{6}
$$
Indeed one first replaces the adjoint vector with the free one, then applies localization to both vectors normalized by $\sqrt\epsilon$. For one momentum derivative at zero the error in (6) is $o(1)$: the differentiated inverse is a product of two inverses with the common middle derivative of norm $O(1/\epsilon)$, so replacing each outer vector by the free one costs $o(1)$.

## 3. Extraction of the coefficient

For a finite Laurent polynomial $P$ the elementary approximate-identity formula is
$$
 \int_{-\pi}^{\pi}\!\frac{P(\theta)}{MR+|d|^2}\frac{d\theta}{2\pi}
 =\frac{\epsilon\sqrt n}{2\sqrt{MR}}P(0)+o(\epsilon).
$$
This follows by scaling $\theta=\epsilon\sqrt n\,y$ and bounding by a constant times $(1+y^2)^{-1}$. In the off-diagonal response $H_{21}$ the free differentiated multiplier is a derivative with respect to $\theta$ since $p$ shifts $\theta$. Integrating by parts moves the derivative onto a fixed polynomial. The undifferentiated off-diagonal multiplier is bounded and tends to zero almost everywhere. Therefore $\partial_p H_{21}=o(1)$ including the error of Section 2.

For $H_{11}$ the factors $N^{-1/2}$ in the observable and $N^{1/2}$ in the source cancel in each free fiber. The centered site mass is $-(1-q)\sigma_0/2$. The resistance fluctuation is $(1/q-1)(\sigma_0+\sigma_1-\sigma_0\sigma_1)/4$. The two singletons lie on one translation orbit and their coefficients must be added **before squaring**, whereas the pair lies on a different orbit with $n=4$. Applying the formula to (4) gives
$$
 H_{11}=M-\epsilon R S_m/(2\sqrt{MR})+o(\epsilon),\qquad
 H_{22}=R-\epsilon M S_r/(2\sqrt{MR})+o(\epsilon).
$$
Substitution in (5) yields (1). The coefficient is strictly positive for $0<q<1$. Neither a reversible environment viewed from the walker nor independent bond rates were assumed.

## 4. A contrast-uniform regeneration and an explicit crossover function

Use time $u=qt$. The rate in either direction is now 1 for an uphill step and $1/q$ otherwise. Use independent always-accepted unit clocks in both directions (slow rings), plus additional clocks of rate $\lambda=1/q-1$ accepting only non-uphill moves (fast rings). Signs are independently refreshed to fair signs at rate $2b$, exactly equivalent to flips at rate $b$. In this section $b$ is fixed positive, with no restriction on its magnitude. The following proof also supplies the ordinary long-time limit at each fixed parameter in Section 1.

### 4.1 A restart rule

Keep a list of exposed site signs. At fast rings expose the present sign and that of the proposed destination, even on refusal. Erase a listed sign on refresh until next queried. Unlisted signs have independent fair values conditional on the exploration. This follows by deferred sampling of fresh independent coins. Some tests below additionally expose signs or watch refreshes on a specified finite set. For a test that needs the last coin, inspect it at test time, listing the site. A requirement of freshening alone never inspects the new coin. The fixed restart law has just three exposed signs $(+,-,+)$ at offsets $-1,0,1$ from the walker. The very first trial for the originally asked walk starts with empty list.

Here are precise choices to define the probabilities in (2). For current list size $k$, set
$$
 p_0=e^{-4b}/4,\quad H=2(k+\lceil\ln(16)/p_0\rceil+2),\qquad
 p_1=(1-e^{-2b})^2/4,
$$
$$
 R_k=2\lceil\ln(16(2H+1))/p_1\rceil+2,\quad
 K=k+2H+2R_k+20,\quad h_k=\lceil\ln(4K)/(2b)\rceil .
$$
Each trial lasts $3+h_k$ time units whether or not successful. Run ordinary dynamics throughout. Any slow ring fails the trial. Once any test fails, omit all subsequent auxiliary tests in that trial, continuing ordinary walk queries. Times below are relative to the trial start.

1. Require the walk to remain within distance $H$ of its start throughout the first unit. At time 1 query all sites within $R_k$ of its new position. On each side seek the nearest pair of consecutive sites with low sign $-$ nearer the walker and high sign $+$ farther away, both strictly on that side. Require both pairs to exist. They confine the fast walk as long as unchanged. Denote the interval between the low sites, inclusive, by $I$.
2. Keep all four barrier sites unrefreshed until time 2. Keep the two outer high sites unrefreshed also from time 2 to 3. Require the whole interior of $I$ to be low at time 2, querying the interval. Mark $y=X_2$ in the new time units.
3. From time 2 to 3 require no refresh in $I$ except that each neighbor of $y$ lying in $I$ refreshes exactly once, to high. Neighbors outside $I$ already have high sign. Require the walker to be at $y$ at those specific neighbor refresh times and at time 3. On success the three signs centered there form the restart pattern.
4. For the final $h_k$ units require no refresh on this triple and at least one refresh at every other site on the list at time 3. The walker is trapped. Thus the final list consists exactly of the triple and every unknown sign is fresh or still unexposed.

For definiteness, in steps 2 and 3 one may defer checking each unit's refresh and sign requirements until its end, exposing the current signs being tested and using the refresh counts and walker positions at relevant refreshes in that unit. On failure any additionally inspected current signs stay listed until a refresh. In step 4 only refresh counts and ordinary walk queries are used. In step 1 do the auxiliary query only if the preceding requirements are still satisfied. Slow-ring failure or leaving the first-unit range can be flagged immediately. The tests use the same convention at every trial. There is no conditioning on the unseen future at a trial boundary. A completed success starts an independent copy with the restart law in translated coordinates.

**Uniform success estimate.** Conditional on the past, success has probability at least $c_b(k+2)^{-C_b}$ independently of $\lambda$. To see this, first require no slow rings, with probability $e^{-2(3+h_k)}$. Among disjoint successive pairs on either side in the first $H$ sites, at most $k$ are touched by the initial list. Each untouched pair provides a permanent outward barrier during the first unit with probability $p_0$ independently. This bounds the failure of the range test by $2/16$. At time 1 any fixed pair, irrespective of initial signs, has probability at least $p_1$ of being an outward barrier by refreshing both sites. Use disjoint pairs and a union bound for both sides and every possible center in range. The probability of missing such a pair is at most $2/16$. These two estimates are on the underlying independent tape, with no stationarity assumption on the location. No extra sites are inspected in the algorithm for these probability estimates.

Steps 2 and 3 cost at most an exponential in $R_k=O_b(\ln(k+2))$ in reciprocal probability for all specified environmental events. Conditional on the clock environment after time 2 the fast walk, until a neighbor turns high, is a symmetric reflecting walk on a finite low interval containing $y$. After that change it is again such a walk on the remaining interval if it is at $y$ at the change. A diagonal transition probability on an interval of length $l$ is at least $1/l$ at every time, by the spectral decomposition including the constant eigenvector. Requiring position $y$ at each change and time 3 thus has probability at least $(2R_k+1)^{-3}$. The list at time 3 on success so far contains at most $K$ sites by the range and confinement tests. Outside the triple the last refresh requirement costs at most a failure probability $K e^{-2b h_k}\le1/4$, independent of retaining the triple of probability $e^{-6b h_k}$. These estimates prove the claim.

### 4.2 Uniform tails

Let $T$ be the first success time from restart or from the empty list, and $Z$ the net displacement up to $T$. For every $m$ the tail of $T$ is $O_{m,b}(n^{-m})$ at integer $n$, uniformly in the fast rate. Here are details which address the possibility of a large exposed list.

Use the underlying independent physical tapes, including refresh times whether observed or not. On each unit of the first $n$ units the number of slow rings is at most $C\log n$ except on an event of probability $O(n^{-m})$. Simultaneously, for every integer center in $[-n^3,n^3]$ in each such unit, there are outward permanent pairs within $C\log n$ on both sides. This follows from the disjoint-pair bound at the start of the unit and a union bound, omitting pairs touching the three initially prescribed sites. The product spin process is autonomous. The same statement holds for the initially empty list. The constant $C$ may be increased at each use depending on $b,m$. Hence paths move at most $C'\log^2 n$ in any such unit, by splitting at slow rings. Starting at zero this keeps them inside the indicated range for large $n$. All sites in that range have refreshed in each window of $\lceil C\log n\rceil$ whole units, except again with probability $O(n^{-m})$.

Inspection radii are at most $O_b(\log n)$ there: by induction all inspected sites stay in $[-n^3,n^3]$, since trial starts there have $k\le 2n^3+1$ and the actual path stays inside $O(n\log^2 n)$. The $H$ test just observes the path and never queries that whole interval. Thus the list at every integer time has size $O_b(\log^3 n)$ on this event, because only sites inspected in the last $O(\log n)$ units, or the untouched initial list at short times, can contribute. All trial lengths are $O_b(1+\log\log n)$ there. If $T>n$, at least $\lfloor\sqrt n\rfloor$ trials must have failed starting with such small lists for large $n$. The probability of this last event is at most
$$
 (1-c(1+\log n)^{-C'})^{\lfloor\sqrt n\rfloor}
$$
by conditioning only at the successive trial starts, not on future tape regularity. This proves the tail estimate. The same path bound through time $n$ combined with the tail of $T$ gives all moments of maximal excursion before success uniformly in $\lambda$, for example by using $n=\lfloor\sqrt x\rfloor$ for an excursion threshold $x$.

Reflection makes the conditional mean of $Z$ given $T$ zero. Thus, writing $\mathbb E_*$ for a cycle starting at the triple, the diffusion rate in these time units is
$$
 \frac{\mathbb E_* Z^2}{2\mathbb E_* T}.                            \tag{7}
$$
Indeed completed cycle displacements have zero cross terms conditional on durations by independent restarts. The expected sum of their squared displacements per unit time tends to the ratio of the two means by the law of large numbers and uniform integrability (there are at most $t+1$ cycles by time $t$ and fourth moments are bounded). The squared excursion of the last incomplete cycle has expectation at most the expected maximum over the first $\lfloor t\rfloor+1$ cycles, which is $O(\sqrt{1+t})$ by fourth moments. Cauchy–Schwarz disposes of its cross term. The initial cycle from empty list has finite moments as well and changes no limit. Multiplication by $q$ restores the original time units.

### 4.3 Computing the weights in (2)

Here is a series prescription for $p_b(n,x)$ which requires neither an infinite-time simulation nor a limit of diffusivities. Start at the triple. For each integer horizon $n$ restrict to the sites $[-B,B]$, dropping paths on exiting the box or querying beyond it. Track the walk, listed sites and signs, and the finite trial flags through time $n$. Equivalently sample initially independent fair signs except the triple, using the list to mark which ones have been inspected. Generate only the slow and refresh clocks up to time $n$ and their independent coins. Between consecutive slow or refresh events or deterministic test instants, replace the fast dynamics by the following matrix $P$ on the finite augmented states.

Freeze the tape and use rate-one attempts each way, moving if the step is non-uphill, updating the list on every attempt and recording any failure of the range test. Write $G$ for this finite generator including a cemetery state. Set $P$ equal to the projection onto its recurrent classes with their stationary laws, weighted by absorption probabilities. These are obtained by linear systems on the transient and recurrent classes. Equivalently $P$ is the constant term at infinite time of $e^{tG}$, since all other modes decay (uniformize with positive holding probabilities). Use this projection even for short positive gaps. Apply the actual slow or refresh change or the actual test at each event. Let $p_{b,B}(n,x)$ be the probability of first success at $n$ and displacement $x$, ignoring cemetery paths. The time integrals are ordinary finite Poisson averages, or sums over orderings within each unit interval with Poisson weights. Then use
$$
 p_b(n,x)=p_{b,1}(n,x)+\sum_{B\ge1}\big[p_{b,B+1}(n,x)-p_{b,B}(n,x)\big].
$$
All summands are nonnegative. Indeed for finite $\lambda$ the killed probabilities are increasing in $B$ by coupling. At fixed $n,B$ they converge to the stated finite recipe since each fast segment has transition matrix $e^{\lambda tG}$ with $t>0$ almost surely, and bounded convergence applies. There are finitely many events almost surely. Adaptive trial lengths cause no problem because every possible test time is integral and for fixed $B$ the counters needed are finite.

For fixed $n$, box exit or a query beyond $B$ has probability going to zero uniformly in $\lambda$ by the tape argument in Section 4.2 (apply it through a horizon $\lfloor\sqrt B\rfloor$). Hence these are the limiting probabilities of the actual infinite-line cycles. The same bound gives faster than polynomial decay of the weighted box tail up to that horizon, using the uniform excursion moments. Beyond the horizon use the time tail. Thus all sums in (2) are absolutely convergent, $\sum p_b=1$, and both moments in (7) converge to the sums there. This proves (2).

The numerator is positive. Start at the triple and exclude slow rings. In the first unit hold sites $-1,3$ high, keep site 0 low and refresh sites 1 and 2 to low before the halfway point, keeping them low thereafter. At the test the limiting fast walk has positive probability to be at 1: it is mixing in $[0,2]$ with high walls. The strictly outward pairs there have low sites 0 and 2. Keep the arrangement until time 2, again requiring position 1 at that time. Then carry out the two neighbor changes and the last step as above. These requirements have probability bounded away from zero as $\lambda\to\infty$ at fixed $b$, and give $Z=1$.

## Checks and status

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. [Checks](check.py) compare (5) to a separate finite-ring forward generator calculation, evaluate the first coefficient against a momentum integral, and check a finite low-interval projection and the two-neighbor trap. [Output](check_output.txt) · [Research record](log.md). The claims on the infinite line rest on the estimates above. Small periodic rings cannot independently measure the coefficient in (1), since nonconstant translation-invariant Walsh modes remain present on a fixed ring. The series in (2) prioritizes a rigorous characterization over numerical efficiency. Independent specialist review is warranted.
