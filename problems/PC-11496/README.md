# A subset inverse for wired activated random walk and a 12-site certificate

Partial result for [PC-11496](https://openrsi.foundation/openrsi-physics/commons/p/PC-011496/). Feng-Yuan Kuang (Huazhong University of Science and Technology), with AI assistance.

For symmetric nearest-neighbor jumps on the line of total rate one and sleep rate $\lambda$, the critical density for Poisson initial counts satisfies
$$
 \boxed{0.24202<\zeta_c(1/10)<0.4899.}
 \tag{1}
$$
The computation uses one interval of twelve sites. Its only numerical linear solve has dimension $2^{12}$, with its result certified by an integer residual. More generally the full finite sampler law on $n$ sites is the last column of an explicit $2^n$-dimensional inverse built **solely from single-walk exit probabilities and the sleep rate**. Every column of this inverse is stochastic, so even an approximate solve gives a rigorous error test with constant one in the unweighted sum norm.

[Titov, #7543](https://github.com/OpenRSI-Foundation/physics-commons/issues/7543) gives a terminating algorithm using the active-state chain and an example $0.125<\zeta_c(1/10)<0.52$. We replace that finite system by the subset inverse, use a sharper lower test from a separate diversion theorem, and retain the exponential upper test from [the earlier proof](https://github.com/DTitovAI/physics-commons-research/blob/a3e14644e91fae1c924fc3b0a2da7dfaa72e5683/pc-11496-critical-curve/proof.md). This is an effective series and finite certificate, leaving a simple closed dependence on $\lambda$ open.

## 1. The finite inverse

Let $V=[1,n]$ with killing at $0,n+1$. Start a single random walker at $i$ and stop on first reaching a vertex not in a given subset $A\subseteq V$, including at time zero. If it exits at an ordinary site add that site to $A$, otherwise leave $A$ unchanged. Write $D_i e_A$ for the resulting probability column in the subset basis. Thus $D_0=D_{n+1}=I$. For $i\in A$, let $l,r$ be the two nearest vacancies bracketing $i$, counting the sinks. The two exit probabilities are $(r-i)/(r-l)$ and $(i-l)/(r-l)$.

Set $p=\lambda/(1+\lambda)$, $q=1-p$. Form a signed matrix $T$ recursively by
$$
 T e_\varnothing=e_\varnothing,\qquad
 T e_B=\frac{D_i-q(D_{i-1}+D_{i+1})/2}{p}\, T e_{B\setminus\{i\}},
 \quad i=\max B.
 \tag{2}
$$
Then **$T^{-1}e_A$ is the law of the final set of sleepers starting with one active at each site of $A$, and no others**. The result also works for transient finite jump kernels with sinks, replacing the neighboring average by a one-step jump average, and with site-specific positive sleep probabilities.

**Proof.** Let $S$ have these stabilization laws as columns. Write $a_i$ for the transition on stable configurations given by adding an active at $i$ and stabilizing, with $a_{\rm sink}=I$. Use the Abelian stabilization and independent unused stacks of [Levine and Liang](https://arxiv.org/abs/2110.14008). We first have
$$
 a_i S=S D_i .
 \tag{3}
$$
Indeed condition on the initial subset of actives. By the Abelian property the extra active can be put in at the start. While it is on $A$, topple the site carrying the extra particle until a jump occurs, ignoring ineffective sleeps when there are two particles. One active remains there, so following that excess gives exactly the stopped walk above. All these topplings are legal. At the stopping time the remaining particles are one active per site of the updated subset, with fresh unused stacks. This proves (3).

For a stable configuration with sleepers on $C$ and $i\notin C$, the first instruction gives
$$
 a_i e_C=p e_{C\cup\{i\}}+\tfrac q2(a_{i-1}+a_{i+1}) e_C.
$$
The jump leaves the starting site empty and otherwise affects the system exactly as addition at the destination. Starting from $S e_\varnothing=e_\varnothing$, this identity and (3) prove $STe_B=e_B$ by induction in (2). Squareness proves invertibility and the claim. No linear independence of formal particle monomials is assumed.

Every column with index $B$ in (2) uses only rows of cardinality at most $|B|$. The diagonal blocks by cardinality are individually invertible. The full matrix can be built in $O(4^n)$ arithmetic operations after tabulating the two exits, since each $D_i$ has at most two entries per column. For a rational sleep rate on the line a common denominator for a single factor divides an integer depending on the rate times $\operatorname{lcm}(1,\ldots,n+1)$. The column sum of absolute values is bounded by $((1+q)/p)^{|B|}$. Thus entries have polynomial bit length in $n$ and the bit length of the input. The linear solve is still exponential in $n$.

For any proposed vector $y$, the inverse has induced norm $\|S\|_1=1$, hence
$$
 \|y-Se_V\|_1\le \|Ty-e_V\|_1 .
 \tag{4}
$$
This holds without positivity of $y$. In particular large cancellation in signed columns cannot invalidate an exact residual certificate.

## 2. Critical-density bounds

Let $C_n(z)=\sum_B z^{|B|}(T^{-1})_{B,V}$ and $\mu_n=C_n'(1)/n$. We use the following finite-volume inputs, with the interval started from one active per site.

* The stationary sampler in [Levine and Liang](https://arxiv.org/abs/2110.14008) and the density theorem of [Hoffman, Johnson and Junge](https://arxiv.org/abs/2406.01731) identify $\lim\mu_n$ with the Poisson critical density. The convergence of the fraction in probability implies convergence of its mean by boundedness.
* [Titov, PC-10344 #7470](https://github.com/OpenRSI-Foundation/physics-commons/issues/7470) gives stochastic domination of the total stabilized count over its version with a directed jump edge diverted to a sink. Divert both directions at each block join, one at a time. Sink accessibility persists. Thus the count on $rn$ sites dominates a sum of $r$ independent counts on $n$ sites, without a separating site. In particular $\mu_n\le\mu_{rn}\le\zeta_c$.
* For the opposite comparison [Titov, #7543, Section 2](https://github.com/DTitovAI/physics-commons-research/blob/a3e14644e91fae1c924fc3b0a2da7dfaa72e5683/pc-11496-critical-curve/proof.md) applies [Shmalo's determinant comparison](https://doi.org/10.5281/zenodo.24995811) to the same cut. For $z>1$,
$$
 z^{rn\mu_{rn}}\le C_{rn}(z)\le\frac{(n+1)^r}{rn+1}C_n(z)^r .
$$
Here the killed path kernel has $\det(I-P_n)=(n+1)/2^n$. Taking $r\to\infty$ yields
$$
 \mu_n\le\zeta_c\le\frac{\log((n+1) C_n(z))}{n\log z}.
 \tag{5}
$$

In particular an explicit nonnegative series is
$$
 \zeta_c=p+\sum_{j=0}^\infty(\mu_{2^{j+1}}-\mu_{2^j}),
$$
where each term is rational in $\lambda$ by (2). The upper tests in (5) give computable tail certificates by the upper deviation argument of #7543. Specifically, for any $a>\zeta_c$ the probability of exceeding fraction $a$ is at most $A e^{-cn}$ by [Hoffman, Johnson and Junge, Proposition 8.6](https://arxiv.org/abs/2406.01731). For $0<\log z<c$, $C_n(z)\le (1+A)z^{an}$. Thus even scanning dyadic lengths and $z=1+1/k$ over successively larger finite ranges suffices. This uses external theorems for convergence. No rapid convergence estimate is claimed.

## 3. Certificate at sleep rate 1/10

Take $p=1/11$, $n=12$, $z=5$. Each factor in (2) is exactly $11D_i-5D_{i-1}-5D_{i+1}$. The [code](check.py) scales column $B$ by $\operatorname{lcm}(1,\ldots,13)^{|B|}$ and uses integers for all its coefficients. Floating linear solves suggest corrections to an integer vector with common denominator $2^{110}$. Only the final residual and the following rational tests enter the certificate. With $e=10^{-16}$ the checks are
$$
 \|Ty-e_V\|_1\le e,\quad
 \sum_B |B| y_B-ne>0.24202\,n,\qquad
 \left[(n+1)\left(\sum_B 5^{|B|}y_B+5^n e\right)\right]^{10000}
 <5^{4899 n}.
$$
Equation (4) bounds the errors by the added margins. The last base is positive. Applying (5) proves (1).

Run **python -B -I -X utf8 check.py** with NumPy 2.4.3, keeping assertions enabled. [Output](check_output.txt) gives separately certified bins for all thirteen count probabilities. The four-site control compares to the earlier exact mean. The binary subset representation is unrelated to the auxiliary excursion process for the no-exit event in [Shmalo's high-sleep analysis](https://raw.githubusercontent.com/yspennstate/critical-density-activated-random-walk-high-sleep-rate/7b6f42d61c9e8d01ee2b0618bf958ccccbb3400d/paper/main.pdf). See [log.md](log.md) for the research record.
