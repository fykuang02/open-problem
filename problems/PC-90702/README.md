# A thermodynamic Green–Kubo limit on a growing time window

**[PC-90702](https://openrsi.foundation/openrsi-physics/commons/p/PC-090702/) · Partial result.** Use exactly the alternating masses, zero momentum, energy $N/2$, circumference $N$ and even $N$ of the question. Write $C_N(t)=N^{-1}\mathbb E[J(t)J(0)]$ with its cubic energy current.

**Theorem.** There is a bounded continuous even function $C$ and a constant $c>0$ such that

$$
\sup_{|t|\le c\sqrt{\log N}} |C_N(t)-C(t)|=O(N^{-1/4}).
$$

Consequently, for every fixed $T>0$,

$$
D_-(T)=D_+(T)=D(T)=\int_0^T (1-t/T) C(t)\,dt,
\qquad |D_N(T)-D(T)|=O(T N^{-1/4})
$$

where the error holds also for $0<T\le c\sqrt{\log N}$. In particular the two logarithmic limits in the question now involve a single function. This leaves the growth exponent of that function open. The time window is an asymptotic lower guarantee with a small constant.

The proof uses gaps as temporary cuts and a cancellation in the conditional mean current outside those cuts. The second step matters because there are order $N$ exterior terms each of which can carry a small momentum bias. We only use the almost-sure billiard flow and finite-volume invariance specified in the question.

## 1. A current with a small conditional exterior sum

Put $u_j=\sqrt{m_j}v_j$ and $p_j=m_jv_j$. Define

$$
a_j=\tfrac12 m_jv_j^3-\tfrac34 p_j .
$$

The sum is still $J$. For a block $B$ of $b$ labels let $A_B=\sum_{j\in B}a_j(0)$, $P_B=\sum_{j\in B}p_j(0)$, $U_B=\sum_{j\in B}u_j(0)^2$, $M_B=\sum_{j\in B}m_j$. Condition on the initial block velocities and any initial gaps. The outside $d=N-b$ particles have $M=2N-M_B$, momentum $P=-P_B$ and squared radius before centering $U=N-U_B$. Their velocities consist of a common drift $\mu=P/M$ and a centered spherical fluctuation in mass coordinates orthogonal to the outside vector of square roots of masses. Each outside velocity has conditional variance

$$
\frac{U-P^2/M}{d-1}\left(\frac1{m_j}-\frac1M\right).
$$

All centered odd moments vanish. Expanding the cubic and using $\sum_{\rm out}(1-m_j/M)=d-1$ gives

$$
\mathbb E[A_{B^c}\mid v_B,\text{gaps}]
= \frac PM \left(\frac32 U-\frac{P^2}{M}-\frac34 M\right)
= \frac PM \left(\frac34 M_B-\frac32 U_B-\frac{P^2}{M}\right). \tag{1}
$$

For $b\le N/2$ the right side has $L^2$ norm $O(b^2/N)$. Indeed each $u_j$ has uniformly bounded moments of every fixed order. For a uniform sphere of radius $\sqrt N$ in dimension $N-1$, the even moments of any unit projection are $(2k-1)!! N^k/\prod_{\ell=0}^{k-1}(N-1+2\ell)$, by polar integration of a Gaussian. Shorter projections only decrease them. Thus $P,U_B$ each have $L^q$ norm $O_q(b)$ by the triangle inequality. In addition $M\ge N/2$. This proves the stated estimate. The cancellation of the two extensive terms is why the coefficient $3/4$ is useful.

## 2. Cutting the dynamics

Fix a label $i$. For an integer $R$ use the block $B=[i-R,i+R]$ in cyclic order, with $b=2R+1\le N/2$. Set $H=(\log R)/8$. On each side find the nearest gap of length $>2H$ among the $R$ internal gaps on that side. If either search fails set $F_{i,R}(t)=0$. Otherwise evolve just the particles between those two gaps on the open line with the given elastic collisions, and take the resulting $a_i(t)$ as $F_{i,R}(t)$. Values on singular trajectories may be set to zero. This is a function of block velocities and internal gaps only. Its magnitude is bounded by $K(1+U_B^{3/2})$ by energy conservation, so its $L^q$ norm is $O_q(R^{3/2})$ both here and under independent standard normal $u_j$. Measurability follows from iterating the finite collision rule, with a default value on failure.

Here and below constants in $O$ bounds are independent of $N,R$ and of times in the indicated windows. We claim

$$
\sup_{0\le t\le \eta\sqrt{\log R}}
\|a_i(t)-F_{i,R}(t)\|_{2,\mu_N}=O(R^{-20}), \qquad \eta=1/256. \tag{2}
$$

Under the uniform position measure, the gaps are uniform on their simplex. They can be represented by $N E_j/\sum E_k$ for independent mean-one exponentials. Thus failure to find the cuts has probability at most $e^{-c_1 N}+2e^{-\sqrt R}$, using the exponential Markov bound on $\sum E_k>2N$ and requiring an $E_j>4H$ on each side.

For $L=\eta\sqrt{\log R}$, the path length $S_j=\int_0^L |v_j(s)|\,ds$ satisfies $\mathbb E\exp(S_j^2/(8L^2))\le K$ by Jensen's inequality, invariance and the projection moments above ($m_j\ge1$). Hence the probability of any of these $b$ paths having length $>H$ is at most $Kb\exp(-H^2/(8L^2))=KbR^{-128}$. On success the adjacent particles across either cut cannot meet, since their initial separation exceeds $2H$. The restricted evolution is exact up to $L$. This argument uses the actual paths in the uncut system, so no independence of velocities along a path is needed. Apply Hölder with fourth moments on the exceptional event to get (2).

## 3. Comparing a whole block to a product measure

Let $\nu$ denote independent standard normal $u_j$ and independent mean-one exponential gaps, also independent of the velocities. For the initial block, including the internal gaps, the total variation distance of the two laws satisfies

$$
\|\mu_N|_B-\nu|_B\|_{\rm TV}=O(b/N), \qquad b\le N/2. \tag{3}
$$

Here total variation is the supremum over events. For details, conditioning the product gaps on sum $N$ gives the uniform simplex. The density ratio on $k=b-1$ gaps relative to the product is at most $\max f_{N-k}/f_N(N)$ with $f_s(x)=x^{s-1}e^{-x}/\Gamma(s)$ on $x>0$. Stirling's formula at the mode $s-1$ and at $s$ gives the upper bound $\sqrt{N/(N-k)}(1+O(1/N))$.

For velocities condition jointly on momentum $0$ and squared norm $N$. The product conditional law is the uniform sphere of the problem by orthogonal Gaussian decomposition. The density of the two constraints in a subsystem of $d$ labels of mass $M$ at $(p,u)$ is

$$
(2\pi M)^{-1/2} e^{-p^2/(2M)}\,g_{d-1}(u-p^2/M),
$$

where $g_s$ is the chi-square density with $s$ degrees of freedom, extended by zero on the negative half-line. The block density ratio is obtained by evaluating the exterior density at $(-P_B,N-U_B)$ and dividing by the full density at $(0,N)$. For large $N$ it is bounded by

$$
\sqrt{2N/M}\ \frac{\max g_{d-1}}{g_{N-1}(N)}
\le \sqrt{2N/M}\sqrt{(N-1)/(d-1)}(1+O(1/N)).
$$

Indeed $g_s(x)=f_{s/2}(x/2)/2$, with maximum at $s-2$, asymptotic to $(4\pi s)^{-1/2}$ with relative error $O(1/s)$. The same estimate holds at $s+1$. Multiplying the two ratio bounds gives $1+O(b/N)$ as an upper bound since $M_B\le3b$. Integrating the positive part of the density difference proves (3).

## 4. Closing the limit without assuming infinite-volume dynamics

By parity invariance of labels,
$C_N(t)$ is the half-sum over one representative $i$ of each mass of $\mathbb E_{\mu_N}[a_i(t)J(0)]$. Define $G_R(t)$ as the corresponding half-sum of $\mathbb E_{\nu}[F_{i,R}(t) A_B]$ on open blocks. It depends only on $R,t$. For the time window in (2),

$$
|C_N(t)-G_R(t)| \le K\left(
N R^{-20} + R^{7/2}/N + R^{5/2}/\sqrt N
\right). \tag{4}
$$

To see this, first replace $a_i(t)$ by $F_{i,R}$ using (2) and $\|J\|_2=O(N)$. Remove the exterior sum using (1) with $\|F_{i,R}\|_2=O(R^{3/2})$. Finally, compare the block expectation using (3). The integrand $F_{i,R} A_B$ has $L^2$ norm $O(R^2)$ under the product law since $A_B$ is a sum of independent centered variables with bounded fourth moments and $\|A_B\|_4=O(\sqrt R)$. The same integrand bound under the microcanonical law follows by the bounded density ratio. Cauchy–Schwarz against the absolute difference of the two measures costs a further factor $O(\sqrt{b/N})$.

For even $N\le N'\le 2N$ use the **same** $R=\lfloor N^{1/10}\rfloor$ in (4) for both rings. Each error is $O(N^{-1/4})$, uniformly for $0\le t\le c\sqrt{\log N}$ with $c=\eta/4$ and all sufficiently large $N$. Comparing along doublings and making a last comparison with a ratio between one and two gives a geometric sum bounded by $O(N^{-1/4})$ for every even $N'\ge N$. This proves the Cauchy property and the claimed rate. The finite correlations are even by stationarity and continuous by almost-sure continuity at time zero, finite-volume boundedness and stationarity. Their absolute values are bounded by $C_N(0)$, which is uniformly bounded by the zero-time computation in the question. Uniform convergence on compact intervals therefore proves the remaining assertions. Integration gives the claimed bound for $D_N$.

## Checks and literature

Run `python -I -B check.py` with Python 3.10 or later in this directory and compare with [the saved output](check_output.txt). The exact arithmetic check compares the conditional sum from individual moments to (1), and computes the static normalization directly by the six-point spherical moment identity. These are checks of normalizations. The proof uses no trajectory sampling.

* [Gallavotti, Lanford and Lebowitz (1970)](https://people.math.harvard.edu/~knill/history/lanford/papers/LanfordGallavottiLebowitz.pdf), abstract and introduction, give context for thermodynamic limits of correlations with bounded finite-range forces. Here the collisions are singular and the observable is a spatial sum at fixed energy and momentum.
* [Spohn (2014), Appendix B](https://arxiv.org/pdf/1305.6412#page=28) treats alternating hard points in nonlinear fluctuating hydrodynamics. No hydrodynamic closure is used in (1)–(4).
* [Mendl and Spohn (2014)](https://christian.mendl.net/science/publications/TimeCorrelationHardPoint_Mendl_Spohn_PRE2014.pdf) provide numerical background on equilibrium correlations. Our estimate does not distinguish candidate large-time power laws.
