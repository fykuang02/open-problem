# One wake step mixes supercritical activated random walk on the cycle

**Result and scope for [PC-12566](https://openrsi.foundation/openrsi-physics/commons/p/PC-012566/).** Let $K$ be the wake kernel on the side-$L$ torus with $k=\lfloor\zeta L^d\rfloor$ sleepers, and $\nu$ its stationary law. For fixed $\lambda>0$ the bound

$$
 \sup_{|A|=k}\|K(A,\cdot)-\nu\|_{\rm TV}
 \le C\exp(-cL^d)                                                   \tag{1}
$$

holds for every $\zeta_c(\lambda)<\zeta<1$ in **dimension one**. For every $d\ge2$ it holds for all $\zeta$ sufficiently close to one, with the threshold allowed to depend on $(d,\lambda)$. Constants can depend on all fixed parameters.

This resolves the first question in one dimension and a range of cases in higher dimensions. The remaining supercritical cases in higher dimensions and the proposed subcritical lower bound from every prescribed start remain open in this argument.

**Contribution.** The transfer inequality (2) below turns hitting a single site by the unmarked particles into total variation control of the *entire* stabilized configuration. It bypasses the need to couple the trajectories of many labeled particles before fixation. The probabilistic inputs about stabilization are existing theorems. In particular, the uniformity in arbitrary placements in Hoffman, Johnson and Junge's interval estimate lets the cycle conclusion extend all the way down to the infinite-volume critical density.

## 1. A finite graph estimate

Take any connected finite simple graph with random-walk matrix $P$, $1\le k<|V|$, and maximum mean discrete-time hitting time $D=\max_{x,y}\mathbb E_x\tau_y$. For each set $B$ of $k-1$ sites, run ARW from one active particle at each site in $B$. Write $a_B(x)$ for the probability of **no visit** to $x$ before stabilization, counting initial occupation as a visit. Equivalently, kill on entry into $x$ and ask for no losses. Put $\epsilon=\max_{B,x}a_B(x)$. Then

$$
 \max_{A,A'}\|K(A,\cdot)-K(A',\cdot)\|_{\rm TV}
 \le k\lambda D\epsilon.                                            \tag{2}
$$

Here and below total variation is the supremum over events.

**Legal ordering.** Use independent instruction stacks, with sleep probability $p=\lambda/(1+\lambda)$ and otherwise a jump according to $P$. A sleep at a multiply occupied site does nothing. A legal move consumes an instruction at a site with an active particle. Choosing sites proportionally to their active counts implements the given rates after ignoring waiting times. For clarity, arbitrary legal orders give the same final state. At each site, one may commute arrivals left past preceding legal instructions at that site, keeping the instructions in order. For a jump this preserves the remaining count, and for a lone particle a sleep followed by an arrival gives the same two actives as an arrival followed by an ineffective sleep. Thus the local state depends only on the prefix used and total arrivals, and increases with arrivals in the order $0<{\rm sleeper}<1<2<\cdots$. If a legal sequence first exceeds the instruction count of a stabilizing legal sequence at a site, that site just before the excess has used the same prefix with at most as many arrivals. It must be stable, a contradiction. This proves the assertion by comparison in both directions and also fixes the counts of visits.

A stabilizing sequence exists almost surely. In the random-site implementation, from any state one can move excess particles along paths to empty sites by jumps, then put lone actives to sleep, with positive probability. Each transfer from a multiply occupied site to an empty one increases the number of occupied sites. The state space is finite. The same reasoning applies with a sink, where one can instead route actives to the sink. Hence any continued legal order ends almost surely. Moving a particle to an adjacent empty site and sleeping all particles, or sleeping all immediately, shows irreducibility and aperiodicity of $K$. Here the graph of $k$-sets is connected since edge transpositions generate all vertex permutations and swaps of two equal occupancy bits can be skipped.

**A marked initial particle.** Fix $B$. For each $x$, let $H_x$ be the *law* of stabilization from $\mathbf1_B+\delta_x$, all active. In particular, the mark is allowed to start on top of a background particle. For $x\notin B$ also let $G_x$ be the law with that mark initially sleeping. Write $(PH)_x=\sum_yP_{xy}H_y$. Topple $x$ first. The unused instructions are fresh, so

$$
 H_x-(PH)_x=
 \begin{cases}
  0 & x\in B,\\
  \lambda(G_x-H_x)&x\notin B .
 \end{cases}                                                       \tag{3}
$$

Indeed an ineffective sleep restarts the same experiment when $x\in B$. Otherwise $H_x=pG_x+(1-p)(PH)_x$.

Couple the two experiments for $x\notin B$ on identical stacks, **deferring every toppling at $x$**. Process the background up to its first arrival at $x$ or stabilization off $x$. Until an arrival the rest of the system evolves identically. On arrival the two states agree even at $x$, which now contains two active particles with no instructions used there. Continue identically. The probability of no arrival is exactly $a_B(x)$, so

$$
 \|G_x-H_x\|_{\rm TV}\le a_B(x).
$$

For any event $F$, the function $h(x)=H_x(F)$ therefore satisfies $|(I-P)h|\le\lambda\epsilon$. Stopping the simple walk $X$ when it reaches $y$ gives

$$
 h(x)-h(y)=\mathbb E_x\sum_{j<\tau_y}(I-P)h(X_j).
$$

The summands are bounded and the mean stopping time is finite. This proves a bound $\lambda D\epsilon$ for changing any one initial particle. Telescope through at most $k$ replacements, using a fresh common background at each comparison. This proves (2). Averaging the second argument against $\nu$ bounds the distance in (1).

## 2. Puncturing a cycle

For $d=1$ take $\rho$ strictly between $\zeta_c(\lambda)$ and $\zeta$. Removing $x\notin B$ from the cycle gives an interval of $L-1$ sites with killing at either exit. No visit means that the final sleeper count on this interval is $k-1$. For large $L$ this is at least $\rho(L-2)$.

Use [Hoffman, Johnson and Junge, *The density conjecture for activated random walk*, v2, Theorem 8.4, p. 61](https://arxiv.org/pdf/2406.01731v2#page=61). In their notation the interval is $\{0,\ldots,n\}$, here $n=L-2$. For every all-active initial configuration the probability of retaining at least $\rho n$ particles is at most $Ce^{-cn}$, uniformly over the placement, whenever $\rho>\rho_*(\lambda)$. Their $\rho_*=\rho_{\rm FE}=\zeta_c$ by Theorem 1.1 and the identification recalled at the [start of Section 8.4](https://arxiv.org/pdf/2406.01731v2#page=68). Thus $\epsilon\le Ce^{-cL}$. The cycle hitting time from distance $j$ is $j(L-j)$ by the elementary second-difference equation with boundary values zero at $0,L$. Equation (2) gives (1) after absorbing the polynomial prefactor.

This argument uses only one interval stabilization estimate per background and target. In particular no lower bound on the number of jumps made by a distinguished particle is required.

## 3. A higher-dimensional consequence

Here is a precise sufficient condition for $d\ge2$. Put $V_L=L^d$. Suppose that for some $\lambda'\ge\lambda$ and $0<\mu<\zeta$, **uniformly in deterministic all-active placements** of $m=\lceil\mu V_L\rceil$ particles at sleep rate $\lambda'$, the total number of topplings $M$ on the torus obeys

$$
 \mathbb P(M\le e^{aV_L})\le C e^{-bV_L}                            \tag{4}
$$

for some $a,b>0$, counting ineffective sleeps. Then (1) follows.

First, retain any $m$ of the $k-1$ background particles, possible for large $L$, and run them at rate $\lambda'$. The no-visit probability of this smaller, sleepier system is an upper bound for our original probability. To see this, replay its legal sequence with the extra particles and independently replace a fraction $1-\lambda/\lambda'$ of sleep instructions by null instructions. After deleting the nulls the stack law is the one at rate $\lambda$. The richer system dominates at every site in the local order above, since each common legal jump or sleep preserves this order and a deleted sleep can only increase the state. Thus every visit in the smaller system occurs in a legal prefix for the richer system. Continue this prefix to stabilization.

In the smaller system, up to $J=\lfloor e^{aV_L}\rfloor$ topplings, jump indicators are fresh Bernoulli variables of mean $q=1/(1+\lambda')$ under a nonanticipating legal schedule. Extend with independent variables if stabilization occurs early. By (4) and a binomial lower tail, the chance of fewer than $qJ/2$ jumps is at most $Ce^{-bV_L}+e^{-qJ/8}$. Label the particles and generate independent walk paths in advance, consumed only on jumps, with a nonanticipating choice of the moving label. This gives the same law by independence of the next direction. If no visit occurred and at least $qJ/2$ jumps occurred, some path avoided $x$ for at least $\lfloor qJ/(2m)\rfloor$ steps. For a fixed path the chance of avoiding $x$ for $u$ steps is at most $2^{-\lfloor u/\lceil 2D\rceil\rfloor}$ by Markov's inequality and restarting. A union bound over the $m$ labels is sufficient even though their numbers of jumps are dependent.

For completeness $D\le 2d V_L\,{\rm diam}(G)$. For a target $x$, the mean hitting time function $f$ has unnormalized graph Laplacian $2d$ off $x$. For each edge with $f(z)>f(w)$ sum the Laplacian over $\{v:f(v)\ge f(z)\}$. The boundary drops are all positive, include $f(z)-f(w)$, and sum to at most $2d V_L$. Telescope along a shortest path to $x$. Hence $D$ is polynomial in $L$. The preceding bounds give $\epsilon\le C'e^{-b'V_L}$ and (2) applies.

**Why the condition has nonempty range for every fixed sleep rate.** Use [Asselah, Forien and Gaudillière, *The critical density for activated random walks is always less than 1*](https://arxiv.org/abs/2210.04779). The precise input is an intermediate estimate in their proof, since an estimate averaged over Poisson placements alone would not justify (4).

* Choose a fixed sufficiently large $\lambda'\ge\lambda$. For $d=2$ their proof of (1.2) in [Section 3](https://arxiv.org/pdf/2210.04779#page=21), and for $d\ge3$ their proof of (1.4) in [Section 4](https://arxiv.org/pdf/2210.04779#page=22), verify the sufficient criterion of Lemma 2.2 with $\kappa>\psi(\mu)$ at a density $\mu<1$. Here $\psi$ is binary entropy in natural units.
* The proof of Lemma 2.2 gives their condition (2.4) with exponent $b_0>\psi(\mu)$ and some $a>0$. This step concerns the modified process constrained to a candidate settling set.
* For the ordinary torus process take the **supremum over initial configurations** displayed in the [proof of Lemma 2.1, Appendix A.1, pp. 38–39](https://arxiv.org/pdf/2210.04779#page=38). Summation over candidate sets costs $e^{\psi(\mu)V_L}$ up to a bounded factor, yielding (4) with $b=b_0-\psi(\mu)>0$. Their Section 2.2 specifies that topplings include null sleep attempts.

Fixing these parameters gives the claimed range $\mu<\zeta<1$.

## 4. Relation to the question and checks

[Levine and Silvestri, Section 7](https://projecteuclid.org/journals/probability-surveys/volume-21/issue-none/Universality-conjectures-for-activated-random-walk/10.1214/24-PS25.pdf#page=13) propose one wake step above criticality and discuss a coupling route in a slow-fixation regime. Equation (2) supplies a finite-graph comparison in terms of a single-site avoidance probability, accommodating arbitrary placements. For the usual worst-start definition the mixing time in (1) is exactly one for large $L$ at any fixed tolerance in $(0,1)$, since at time zero some state has stationary probability at most $\binom{V_L}{k}^{-1}$, where $V_L=L^d$.

Run `python check.py` with Python 3.10+ and SymPy 1.14. The code solves all relevant small-cycle absorption systems using a fixed toppling order, computes sink avoidance in a separate system, and checks (3), the coupling inequality and the replacement bound with exact rational arithmetic. See `check_output.txt`. These are finite checks of the identities. The estimates as $L\to\infty$ follow from the proofs above.
