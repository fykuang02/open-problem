# What survives in the signed comparison

Consider two fixed positive cubic Ising coupling ratios $A,B$ as in [the previous probability law](../critical-comparison/law.md). Work in zero field with log weight $\sum_{xy}K_{xy}\sigma_x\sigma_y$, each bond once, $\sigma_x=\pm1$, $K_i=\beta J_i$. For a shape $J$ and a real susceptibility level $M>1$, put
$$
 f_M(s)=\frac{s^2}{M^2+s^2},\qquad
 W_J(M)=\int_0^{\beta_c(J)} f_M(\chi_J(\beta))\,d\beta,\qquad
 m_J(M)=\frac{\int_0^{\beta_c(J)} f_M(\chi_J)(1-f_M(\chi_J))\,d\beta}{W_J(M)} .
$$
The symbol $m_J$ here denotes a probability mean. We study the original signed average
$$
 D_n=\frac{1}{n\log2}\int_2^{2^{n+1}}(m_B(M)-m_A(M))\,\frac{dM}{M}.
$$
The boundedness of the integrand makes $D_n\to0$ equivalent to the same assertion with a continuous upper cutoff. When both susceptibility powers exist, $2D_n\to1/\gamma_B-1/\gamma_A$. If one exists, $D_n\to0$ is necessary and sufficient for existence and equality at the other shape, by [Law §1](../critical-comparison/law.md) and [Thermal scales §1](../critical-comparison/thermal-scales.md).

We give an approximation to $D_n$ up to $O(1/n)$ by a covariance on a **finite set of configurations** at each intervening shape and susceptibility level. The approximation does not use derivative convergence in the thermodynamic limit. It removes the random exterior, the fluctuations of the multiplicities on occupied bonds and the entire contribution of the local bridge correction in the limit. The residual covariance may still depend on the shape.

## 1. A single finite observable for the smoothed widths

Take any piecewise $C^1$ path $r\mapsto J(r)$ from $A$ to $B$ in the positive octant, $0\le r\le1$. Set $h_i=(\log J_i)'(r)$ at differentiability points. The log-linear path gives constant $h_i=\log(B_i/A_i)$. In this section take
$$
 M=2^{n+1},\qquad R=n^5 M,\qquad L=4|\Lambda_R|,\quad \Lambda_R=[-R,R]^3\cap\mathbb Z^3 .
$$
Use [the weighted sink graph](bridges.md#2-a-single-finite-graph-covering-the-thermal-width) with a separate leaf on each outgoing bond. Its response is $Q=\chi_R+L\Phi_R$ with unit sink weights in the cube and weight $L$ at each leaf. Write $b(u,r)$ for the finite inverse temperature at $Q=e^u$ and $q=\partial_u\log b$. Define
$$
 \widehat W_r(M)=\int_{\log2}^{\log L} f_M(e^u)b(u,r)q(u,r)\,du.
$$
This integral is over a fixed log level interval, with no moving transition endpoint. Uniformly on the chosen path,
$$
 \widehat W_r(M)/W_{J(r)}(M)=1+O(n^{-2}).                       \tag{1}
$$

Indeed $b(\log L,r)\in[\beta_c-C\log^2(R)/R,\beta_c]$ by [Bridges §2](bridges.md). Write $t_*=1/(Mn^2)$. For all inverse temperatures up to $\beta_c-t_*$, the [exit and thermal bounds](../fixed-ratios/thermal.md) give
$$
 \Phi_R\le C R^2 e^{-c n^2},\qquad
 |Q-\chi|\le (L+\chi)\Phi_R,\qquad \chi\le C t_*^{-2}.
$$
Here the largest axial length at $\beta_c-t_*$ is at most $CM n^3$ and the exit sum is increasing. The product is smaller than $M^{-k}$ for any fixed $k$ and large $n$. The function $f_M$ is $2/M$-Lipschitz. At the lower endpoint $Q=2$ we omit only $O(M^{-2})$ of the finite integral, since the inverse temperature stays bounded and $f_M(Q)\le4/M^2$ there and below. This endpoint lies below $\beta_c-t_*$ for large $n$ by the lower bound $\chi\ge c/t_*$. The remaining interval near the transition costs at most $2t_*$ in absolute error since both integrands lie in $[0,1]$. Change variables from $u$ to $\beta$ and use $W_J(M)\ge c/M$ as in [Thermal scales §2](../critical-comparison/thermal-scales.md) to get (1). The inverse temperatures on the integration interval are uniformly bounded above and away from zero by the same estimates and the high-temperature bound at small fixed $\beta$.

At each $r$ normalize the integrand of $\widehat W_r$ to the probability $\mu_{n,r}(du)$. Use the notation of [Bridges §1](bridges.md) for the marked law, with calligraphic letters here to avoid confusion with shape $B$. Write $\mathcal B$ for the total number of separating copies, $I$ for the type of the distinguished separating copy, and $N$ for the total number of copies of all types. The marked law first biases by $\mathcal B/\mathbb E\mathcal B$, then chooses uniformly among these copies. Denote it by a star. At fixed $u,r$,
$$
 \bar h=\mathbb E^\star h_I,\qquad
 C=\operatorname{Cov}^\star(h_I,N)
    =\frac{\operatorname{Cov}(\mathcal B,\mathbf N\cdot(h-\bar h\mathbf1))}
            {\mathbb E\mathcal B}.
$$
The last equality uses the symmetry of the mixed derivatives in [Bridges (1)](bridges.md). Consequently $\partial_r\log(bq)=-\bar h-C$. Differentiation on the fixed finite interval and integration along the path yield
$$
 \log\frac{\widehat W_0(M)}{\widehat W_1(M)}
   =\int_0^1\int(\bar h+C)\,\mu_{n,r}(du)\,dr .                  \tag{2}
$$

## 2. Integrating out the exterior and the copy counts

The following calculation applies to **any** finite graph and weighted sinks in [Bridges §1](bridges.md). Denote its vertex set by $V$. For a vertex subset $D$, let $Z_D^0$ be the total weight of one sourceless current on the induced graph on $D$, and put
$$
 e_D=\mathbb E_{0,D}N=\sum_{xy\subset D}K_{xy}G_D(x,y).
$$
This follows by differentiating the current partition sum. Empty graphs have partition sum one and energy zero.

Retain only the sink $x$, the vertex set $F$ of the source component in the sum of the two currents, and the state of every internal bond in $F$. Use three states, absent, odd, and positive even. Call this retained information $\omega$. A source at the root itself is allowed in the unmarked law. Under the marked law $x$ differs from the root. The underlying occupied graph on $F$ is connected, the odd bonds have boundary $\{o,x\}$ modulo two and all crossing bonds are absent. Let $E_*(\omega)$ be the set of **simple edges** whose deletion in this graph separates the root and the sink. All of them are odd by parity across the cut.

Here are the weights $w_e$ and conditional means $\mu_e$ for an edge of strength $K=K_e$.

| State | $w_e$ | $\mu_e$ |
|---|---|---|
| Absent | $1$ | $0$ |
| Odd | $\sinh(2K)$ | $2K\coth(2K)$ |
| Positive even | $\cosh(2K)-1$ | $2K\coth K$ |

Before marking, the probability of a retained state is proportional to
$$
 a_x\,2^{1-|F|}(Z_{V\setminus F}^0)^2\prod_{e\subset F} w_e .      \tag{3}
$$
Indeed, with $m$ individually labeled copies in a connected component, there are $2^{m-|F|+1}$ colorings with the second current sourceless, since the incidence constraints over parity have rank $|F|-1$. The first sources are then automatic. The binomial color counts come from the two factorial weights. This also covers a single isolated vertex. Summing $ (2K)^k/k!$ over the stated multiplicities gives the table and leaves conditionally independent counts. Outside $F$ the two currents are independent sourceless currents in the induced graph. There is no need to sample them.

For $e\in E_*(\omega)$, put $p_e=2K_e/\sinh(2K_e)$, the conditional probability of a single copy. Write
$$
 H=\sum_{e\in E_*}p_e,\qquad
 Y=\frac{\sum_{e\in E_*}p_e h_{i(e)}}{H},\qquad
 T=\sum_{e\subset F}\mu_e-2(e_V-e_{V\setminus F}).                \tag{4}
$$
The law $\rho_{u,r}$ on $\omega$ multiplies (3) by $H$ and renormalizes, so $H=0$ needs no convention for $Y$. It is exactly the marginal of the marked law. Given $\omega$, the distinguished edge has probabilities $p_e/H$. Given it is $e$, only its own internal count is forced to one. Thus the conditional expectation of $N-2e_V$ given $\omega,e$ is **exactly** $T+1-\mu_e$. In particular
$$
 C=\operatorname{Cov}_{\rho_{u,r}}(Y,T)
       +\mathbb E^\star[(h_I-\bar h)(1-\mu_{\rm mark})].           \tag{5}
$$
The marked term involves only an odd edge value. Its absolute value is bounded by $C_{\rm path}\|h(r)\|_\infty$ independently of the volume and the levels. The term $e_V-e_{V\setminus F}$ in (4) cannot be discarded. Deleting $F$ changes the expected occupation even of some bonds with both ends outside it.

For an additional check of the representation, for each type $i$ define $H_i$ as the part of $H$ of that type. Under the unmarked law conditional on $\omega$, the mean number of separating copies of type $i$ is $H_i$. Its covariance with $N_j$ equals
$$
 \mathbf1_{i=j}\sum_{e\in E_*:\,i(e)=i} p_e(1-\mu_e).            \tag{6}
$$
Only the same edge contributes by conditional independence. These formulas are checked using the seven-state enumeration in [the verifier](check_bridges.py).

## 3. A residual covariance without an exterior random variable

Combining (1), (2), (5) and the endpoint identity [Law (2)](../critical-comparison/law.md) gives
$$
 \boxed{\quad
 2D_n=\frac{1}{n\log2}
 \int_0^1\!\int\operatorname{Cov}_{\rho_{u,r}}(Y,T)
          \,\mu_{n,r}(du)\,dr+O_{\rm path}(1/n).
 \quad}                                                         \tag{7}
$$
The constant includes the fixed initial ratio $W_B(2)/W_A(2)$, the bounded integral of $\bar h$ and the last term of (5). In particular, no approximation that assumes cancellation between two extensive random counts is needed. Only the energy **defect** in (4) remains, and the state law is supported on a finite list for each finite graph.

There are only **three** conditional means to compare, irrespective of the size of the state space. Set $P_i=\Pr^\star(I=i)$ and $\tau_i=\mathbb E^\star[T\mid I=i]$. Omit terms with zero probability. By conditioning first on $\omega$ and then, in the second expression, on $I$,
$$
 \operatorname{Cov}_{\rho}(Y,T)=\operatorname{Cov}^\star(h_I,T)
    =\sum_{i<j}P_iP_j(h_i-h_j)(\tau_i-\tau_j).                    \tag{8}
$$
In fact $p_i=2K_i/\sinh(2K_i)$ depends only on the marked type. In (3) the logarithmic thermal derivative $\beta\partial_\beta$ of the unnormalized weight is $T+2e_V$. Dividing the mass of marks of type $i$ by $p_i$ leaves the number of simple separating edges of that type as a temperature-independent multiplier of (3). Thus at fixed graph, weights and $J$,
$$
 \tau_i-\tau_j=\beta\partial_\beta
     \log\frac{P_i/p_i}{P_j/p_j}.                                \tag{9}
$$
This derivative is evaluated at $b(u,r)$ only **after** differentiating.

Write $\operatorname{osc}(h)=\max_i h_i-\min_i h_i$. For the log-linear path define
$$
 V_n=\int_0^1\int\sum_{i<j} P_iP_j(\tau_i-\tau_j)^2
                  \,\mu_{n,r}(du)\,dr.
$$
By the variance identity for a discrete distribution, Cauchy–Schwarz and the bound $\operatorname{Var}_P h_I\le\operatorname{osc}(h)^2/4$,
$$
 2|D_n|\le \frac{\operatorname{osc}(h)}{2n\log2}\sqrt{V_n}
            +O_{\rm path}(1/n).                                 \tag{10}
$$
In particular $V_n=o(n^2)$ suffices for cancellation. Conversely, if both exponents exist and differ, then
$$
 \liminf_{n\to\infty}V_n/n^2
 \ \ge\ \frac{4(\log2)^2}{\operatorname{osc}(h)^2}
                (1/\gamma_B-1/\gamma_A)^2 .
$$
For a common rescaling all directional contrasts in (8) have zero coefficient and the original $D_n$ vanishes exactly. For genuinely different shapes we do not have the required control of the thermal derivatives in (9). A bound on the odds alone would leave their derivative on a shrinking interval uncontrolled.
