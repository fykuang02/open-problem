# PC-6883 · Determining the random-start tail from aging response rows

**Conditional result.** For the spherical $3+4$ descent I derive a criterion for a power on an aging clock. Under the assumptions below the limit $C_\infty$ is zero and
$$
 \log C(t,0)=-\lambda y(t)+o(y(t)).
 \tag{1}
$$
The exponent is determined by a positive one-dimensional integral involving correlations at **fixed clock separation**. For $y(t)=\log(1+t)$ this excludes an eventual logarithmic decay and gives finite-interval bounds for the power. It does not prove simple aging, determine the physical clock, or justify a numerical exponent such as $1/3$ unconditionally.

Two steps matter. First, a limiting response equation forces a geometric sum law. Second, a comparison argument extends the fixed-separation limits to the initial-time boundary without postulating the decay of weighted response tails. Weak convergence of the kernels alone cannot justify testing them against a growing exponential.

## 1. Inputs and hypotheses

I use the random-start mean-field equations of [Folena, Franz and Ricci-Tersenghi, including Appendix C](https://arxiv.org/pdf/1903.01421), also given in [the long-time numerical study, Eq. (7)](https://arxiv.org/pdf/2504.06849) at infinite preparation temperature. For the debate over a slower tail see [Folena and Zamponi, SciPost Physics 15, 109](https://arxiv.org/pdf/2303.00026). The inspiration for the one-scale inputs is the [2026 aging phase diagram, Eqs. (3), (6), (9) and Fig. 2](https://arxiv.org/pdf/2608.20623). That calculation does not by itself fix a physical clock.

Put $F(c)=f'(c)=3c^2/2+2c^3$, $K(t,s)=F'(C(t,s))R(t,s)$ and $c(t)=C(t,0)$. With $\mu$ enforcing unit diagonal the exact equations are
$$
 \begin{aligned}
 \partial_t R(t,s)&=-\mu(t)R(t,s)+\int_s^t K(t,u)R(u,s)\,du,\quad R(s,s)=1,\\
 \partial_t C(t,s)&=-\mu(t)C(t,s)+\int_0^t K(t,u)C(u,s)\,du
 +\int_0^s R(s,u)F(C(t,u))\,du .
 \end{aligned} \tag{2}
$$
We use $t\ge s$ and symmetric $C$. Both kernels are positive by the first-zero argument in (2), since all the forcing terms besides the diagonal damping are nonnegative until such a zero. We have $0<C\le1$ by normalization and the exact identity $c(t)=R(t,0)$ by uniqueness at $s=0$. Also $R(t,s)R(s,0)\le R(t,0)$ by dropping the positive earlier history. No response-correlation proportionality is imposed at the initial endpoint.

Let $y(t)$ be a strictly increasing, unbounded, continuously differentiable clock with $y(0)=0$ and $y'(t)\to0$. Use $v(t,s)=y(t)-y(s)$ and let $\mathcal R_t,\mathcal K_t$ be the images of $R(t,s)\,ds,K(t,s)\,ds$ on $[0,\infty)$ by this map.

The following are hypotheses about the actual equations, each needed only in the form stated.

1. $\mu(t)\to6$. At each fixed positive $v$, $C(t,y^{-1}(y(t)-v))\to\phi(v)$ locally uniformly, where $\phi$ is a continuous nonincreasing survival function with $\phi(0)=1$ and $\phi(\infty)=0$.
2. The following are weak limits of **finite measures**, including convergence of total masses:
$$
 \mathcal R_t\Rightarrow \tfrac13\delta_0+\tfrac{11}{21}\,{\cal L}(A),
 \qquad
 \mathcal K_t\Rightarrow 3\delta_0+\tfrac{11}{6}\,{\cal L}(B).
 \tag{3}
$$
Here $A$ has survival $\phi$ and $B$ has survival $F(\phi)/F(1)$. Thus $B$ is the minimum of two independent copies of $A$ with probability $3/7$, or of three with probability $4/7$. The numbers correspond to stationary susceptibility $1/\sqrt{f''(1)}=1/3$ and one aging slope $\sqrt{f''(1)}/F(1)-1/\sqrt{f''(1)}=11/21$. Multiplying the aging part by $F'(\phi)$ gives the second measure. Stating both limits avoids an implicit matching assumption at $v=0$.
3. There is no large return at diverging separations of two late times. More precisely
$$
 \lim_{L\to\infty}\sup\{C(t,s):s\ge L,\ v(t,s)\ge L\}\le\tfrac12 .
 \tag{4}
$$
This very coarse ceiling would follow, for example, from the first hypothesis and monotonicity in the younger time beyond a fixed age. It allows small returns. It gives no decay rate and involves no fixed early time.

These assumptions may fail. In particular mass escaping to $v=\infty$ in (3) would invalidate the analysis. The result is useful if scaling can be checked on the bulk and response rows more accurately than the small remanent signal.

## 2. Geometric sum law and its exponential rate

Write $d=7/18$, $p=1-d=11/18$. Under (3) and $\mu\to6$,
$$
 A\ \overset{\rm law}=\ \sum_{i=1}^{G} B_i,\qquad
 \mathbb P(G=j)=d\,p^{j-1}\quad (j\ge1),
 \tag{5}
$$
where the $B_i$ are independent copies of $B$, independent also of the count. To prove this take $a\ge0$ and
$$
 U_a(t)=\int_0^t e^{-a v(t,s)}R(t,s)\,ds .
$$
Then $U_a(t)$ has limit $\widehat{\mathcal R}(a)$ and
$$
 U_a'=1-(\mu+a y')U_a+\int_0^t K(t,u)e^{-a v(t,u)}U_a(u)\,du .
$$
The last term converges to $\widehat{\mathcal K}(a)\widehat{\mathcal R}(a)$ by tightness, since $U_a$ is bounded and tends to its limit. The derivative now has a limit which must be zero. Thus
$$
 (\tfrac13+\tfrac{11}{21}\widehat A(a))(3-\tfrac{11}{6}\widehat B(a))=1.
$$
Hats on variables denote their Laplace transforms. Solving gives $\widehat A=d\widehat B/(1-p\widehat B)$, which proves (5). The numerical constants cannot be combined with an arbitrary aging shape. For instance an exactly exponential $\phi$ would give $\mathbb E B/\mathbb E A=17/42$, different from $7/18$.

There is a unique positive root
$$
 p\,\mathbb E e^{\lambda B}=1,
 \qquad
 \lambda\int_0^\infty e^{\lambda v}\frac{F(\phi(v))}{F(1)}\,dv=\frac{d}{p}.
 \tag{6}
$$
For completeness, existence does not require any assumed exponential moment of $\phi$. Set $M_L(a)=\mathbb E e^{a\min(A,L)}$, $N_L(a)=\mathbb E e^{a\min(B,L)}$. Equation (5), splitting off one term and truncating, gives $M_L\le N_L(d+p M_L)$. Since $\mathbb P(B>x)\le\phi(x)^2$, for any $\epsilon>0$ there is $x_0$ with $N_L\le e^{a x_0}+\epsilon(M_L-1)$ by integration of the tails. At a first crossing $M_L=2$, this is impossible if $(e^{a x_0}+\epsilon)(d+2p)<2$. This choice works for all $L$ and a sufficiently small positive $a$. Thus $A$ has a positive exponential moment.

The abscissa of positive exponential moments of $A$ is finite by (5), since $B>0$ almost surely. Denote it by $\lambda$. Squaring the survival bound from Markov's inequality shows that $B$ has moments at every exponent below $2\lambda$. The geometric series in (5) then forces (6) by continuity and strict increase.

In fact $\phi(v)\sim c_\phi e^{-\lambda v}$ for some $0<c_\phi<\infty$. Split off the first step in (5). The equation for $e^{\lambda v}\phi(v)$ has forcing $e^{\lambda v}\mathbb P(B>v)$ and renewal law $p e^{\lambda v}\mathbb P(B\in dv)$. This is a nonarithmetic probability by continuity of $\phi$ and (6), with finite mean. The forcing is continuous and has an exponential envelope. The [key renewal theorem](https://parimal.ece.iisc.ac.in/courses/spqt/2022/lecture-12.pdf) applies, giving $c_\phi=(d/p)/(\lambda p\,\mathbb E[B e^{\lambda B}])$. This describes the limiting shape. Applying it at $s=0$ without uniform estimates would be unjustified.

## 3. Starting a uniform power bound from the exact dynamics

Let $\chi(t)=\int_0^t R(t,s)\,ds$. It tends to $\chi_\infty=6/7$ by (3). Write $\chi_*=\sup_t\chi(t)<\infty$. Similarly the mass of $\mathcal K_t$ tends to $k_0=29/6$, leaving the positive gap
$$
 \Delta=6-k_0=7/6.
$$

First $c(t)\to0$. For $s$ in a fixed compact early interval $R(t,s)\le1/c(s)$ by the response comparison after (2). The backward resolvent identity is
$$
 \partial_s R(t,s)=\mu(s)R(t,s)-\int_s^t R(t,u)K(u,s)\,du .
$$
It follows by differentiating the Volterra inverse in the lower endpoint, or checking that the right side solves the differentiated forward equation with initial value $\mu(s)$. Thus $|\partial_s R(t,s)|$ is bounded there uniformly in $t$ since $K(u,s)\le9/c(s)$ and $\chi$ is bounded. The integral of $R(t,s)$ over any fixed initial interval tends to zero by tightness in (3), forcing $R(t,0)\to0$.

Also $C(t,s)\to0$ uniformly for $s$ in every bounded interval. Indeed by variation of constants in the covariance equation,
$$
 C(t,s)=c(t)c(s)+\int_0^s R(s,u)\int_0^t R(t,w)F(C(w,u))\,dw\,du .
 \tag{7}
$$
This formula follows by propagating a centered Gaussian forcing with covariance $F(C)$ and an independent unit-variance initial variable through the linear response. Their covariance solves (2) with $K,\mu,F(C)$ held fixed, uniquely by the finite-interval integral inequality. In (7) truncate the $w$ integral below an arbitrary fixed cutoff. This part vanishes in the limit by tightness. On the rest use $F(x)\le F(1)x$. For $s\le S$ this gives
$$
 h(s):=\limsup_{t\to\infty} C(t,s)
 \le F(1)\chi_*\sup_{0\le u\le v\le S}R(v,u)\int_0^s h(u)\,du ,
$$
by bounded convergence of the decreasing tail suprema. Hence $h=0$, and applying the same estimate with upper endpoint $S$ to the error gives uniformity.

Next I claim there exist $b>0$ and a finite $M$ such that
$$
 C(t,s)\le M e^{-b v(t,s)}\quad (s\le t).
 \tag{8}
$$
Take a number $\eta$ slightly above $1/2$ with $\chi_\infty F(\eta)/\eta<\Delta$, possible since at $1/2$ the left side is $15/14$. By compact-window decay and (4), for all sufficiently large separations $v(t,s)$,
$$
 \int_0^s R(s,u)F(C(t,u))\,du
 \le (\Delta-\epsilon)\,\sup_{0\le u\le s} C(t,u)
 \tag{9}
$$
for some $\epsilon>0$. For large $s$ use the bound $C(t,u)\le\eta$ throughout and $\chi(s)\to\chi_\infty$. For bounded $s$ use compact-window decay and $F(x)/x\to0$.

Use $M=2$ and choose a finite separation $D_0$ so large that $9M\mathcal R_t((D_0,\infty))<\epsilon/4$ at all sufficiently late times by (3). At a first contact from below of (8), necessarily $v(t,s)\ge(\log M)/b$. Thus by taking $b$ small the contact can occur only at late times and at separations where (9) holds. The last term of (2), divided by the barrier there, is bounded by $\Delta-\epsilon$ since the comparison holds simultaneously for all younger times. In the middle term for $v(t,u)\le D_0$, use $C(u,s)\le M e^{-b(y(u)-y(s))}$, also true trivially for $u<s$. The ratio is at most $e^{bD_0}\int_0^t K(t,u)\,du$. On the remaining part use $F'(C(t,u))\le9C(t,u)$ and both barriers. The resulting ratio is at most $9M\mathcal R_t((D_0,\infty))$. Since $\mu\to6$ and $y'\to0$, the sum with $-\mu(t)+b y'(t)$ is strictly negative after reducing $b$. This contradicts the derivative at first contact. Compact time triangles suffice for this argument, with no assumption of a monotone trajectory.

## 4. Passing the rate to the initial pulse

For $a\ge0$ define $L_t(a)=\int e^{av}\mathcal K_t(dv)$. Its candidate limit from (3) is
$$
 L(a)=3+\tfrac{11}{6}\mathbb E e^{aB}.
$$
In particular $L(a)<6$ below $\lambda$ and $L(a)>6$ above it, allowing infinity. Initially $L_t(a)\to L(a)$ for $0\le a\le b$ by (8), $K\le9 C R$ and tightness of $\mathcal R_t$.

Suppose convergence holds at some $a<\lambda$. Then
$$
 c(t)\le M_a e^{-a y(t)},\qquad
 H(t,s):=\int_0^{\min(s,t)} R(t,u)\,du\le M_a e^{-a(y(t)-y(s))}.
 \tag{10}
$$
In fact for $t>s$, $H$ has the homogeneous evolution in (2) with the integral over the full interval $[0,t]$, retaining the history $H(u,s)=\chi(u)$ for $u<s$. The same equation holds for $c$ starting at zero time with value one. The indicated exponential barriers are strict supersolutions at late times since $L_t(a)-\mu(t)+a y'(t)<0$. One constant handles all compact earlier times and all $t\le s$ by boundedness of $\chi,c$. Positive-kernel comparison proves (10).

It follows that $\mathcal K_t([v,\infty))\le9 M M_a e^{-(a+b)v}$ uniformly by (8) and (10). Thus $L_t(a')\to L(a')$ for every $a'<a+b$ by uniform integrability. Iterating in increments smaller than $b$ proves (10) at all $a<\lambda$. It also gives convergence of $L_t$ at $\lambda$ and in some interval above it. For $a>\lambda$, weak convergence and a bounded truncation give $\liminf L_t(a)>6$. The exponential with a small positive prefactor is a strict subsolution for $c$ at late times. Positivity on the compact initial interval permits comparison from below. This proves (1).

A strengthening is available if
$$
 |L_t(\lambda)-\mu(t)+\lambda y'(t)|=O((1+y(t))^{-1-\epsilon})
$$
for some $\epsilon>0$. Then $c(t)$ is bounded above and below by positive constants times $e^{-\lambda y(t)}$. Use barriers $e^{-\lambda y}\exp(\mp A(1+y)^{-\epsilon})$. The negative sign gives an increasing multiplier. On a fixed compact separation interval bounded away from zero with positive limiting $K$ mass, the past-to-present multiplier ratio drops below one by at least a constant times $A(1+y)^{-1-\epsilon}$ at sufficiently large $y$. On other separations the sign is favorable, as is the derivative of the multiplier. The positive sign reverses the argument. Fix $A$ large before starting comparison. This extra hypothesis is not needed for the exponent.

## 5. Quantitative clock tests

Let $m=\mathbb E A=\int_0^\infty \phi(v)\,dv$. The following bounds do not require solving an aging profile:
$$
 \frac23<\lambda m\le \frac{\log(1/p)}d=1.266\ldots .
 \tag{11}
$$
The upper bound is Jensen in (6) with $\mathbb E B=d m$. For the lower normalize $m=1$ and use $a_n=\mathbb E A^n/n!$, $b_n=\mathbb E B^n/n!$. Equation (5) implies
$$
 d a_n=b_n+p\sum_{i=1}^{n-1}b_i a_{n-i},\qquad n\ge1.
$$
For $n\ge2$ and $j=2,3$, split $n$ as evenly as possible into $j$ nonnegative integers $r_i$. The normalized $n$th moment of the minimum of $j$ copies is at most
$$
 U_j(n)=\frac{\prod_i r_i! a_{r_i}}{n!}
$$
by bounding the minimum's power by that product of powers. For $j=3$ also use $(133/250)a_{n-1}/n$ by assigning $n-1$ powers to the first copy and one to the minimum of the others. Indeed $u=\int\phi^2$ satisfies $7d=3u+4\int\phi^3\ge3u+4u^2$ by Cauchy–Schwarz, hence $u<133/250$.

Start with $a_0=b_0=a_1=1$, $b_1=d$. In the recursion replace $b_n$ by the weighted average with weights $3/7,4/7$ of the preceding bounds (use the smaller for three copies), using previous majorants for all inputs. The [rational arithmetic certificate](check.py) through $n=17$ gives $(2/3)^n a_n\le1$ and $d-p\sum_{n=1}^{17}(2/3)^n b_n>1/100$. These inequalities close the induction. For $n\ge18$ the prior bounds give $(2/3)^n b_n\le(n+1)2^{-n}$ by the central binomial coefficient, since the balanced three-part multinomial is at least as large. The sum of these tail bounds is $40/2^{18}<1/100$. Inserting this tail into the recursion, including the current $b_n$ with coefficient one, proves $(2/3)^n a_n\le1$ for every $n$. Also $p\,\mathbb E e^{2B/3}<1$, so (6) proves (11).

For a more precise finite-profile test use the survival inequality $\phi(x+y)\ge p\,\phi(x)\phi(y)$. On first crossing $x$ in the geometric sum, an independent new sum is available with probability $p$. Iteration and the abscissa of $A$ imply $\phi(x)\le p^{-1}e^{-\lambda x}$. Consequently, with $J_L(a)=a\int_0^L e^{av}F(\phi(v))/F(1)\,dv$,
$$
 0\le d/p-J_L(\lambda)\le p^{-2}\exp(-2L/(3m)).
$$
Thus a fixed clock-window profile, together with an upper bound on $m$, can bracket the exponent by monotone inversion. This diagnostic involves no extrapolation of a tiny $C(t,0)$ at the last simulated time.

**Scope.** If $y(t)=\log(1+t)$, a physical exponent $1/3$ would require $2<m\le3\log(1/p)/d$. If the appropriate clock is instead $\log\log(e+t)$ then (1) describes a power of a logarithm. Neither the clock nor the one-scale limits (3) have been proved here for the physical descent. The exact long-time law without these inputs remains unresolved. The conditional result addresses the boundary between a limiting aging shape and a fixed initial time, which need not agree by a simple interchange of limits.

Run `python -B -I -X utf8 check.py` to reproduce the finite inequalities and the independent geometric-sum checks. [Output](check_output.txt).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
