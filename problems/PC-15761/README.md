# PC-15761 · Two-sided exponential escape and the leading large-square rate

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015761/) · [Dettmann's survey](https://arxiv.org/abs/1402.7010)

## Statement

Consider a planar $\mathbb Z^2$-periodic dispersing billiard with finitely many disjoint $C^3$ obstacles per cell, strictly positive curvature and two nonparallel open corridors, in the setting of the collision invariance principle and tower results cited below. Absorb on leaving $LU$ for $U=(0,1)^2$. Use normalized Lebesgue measure on free positions times uniform direction. Define $\gamma_-(L),\gamma_+(L)$ by taking the liminf and limsup of $-t^{-1}\log P_L(t)$ as $t\to\infty$. Write $\Sigma$ for the **flow CLT covariance** at normalization $\sqrt{t\log t}$, and $\lambda$ for the first Dirichlet eigenvalue of $-\tfrac12\Sigma:\nabla^2$ on $U$.

I obtain
$$
A_L\gamma_-(L)\longrightarrow\lambda,\qquad
A_L\gamma_+(L)\longrightarrow\lambda,\qquad A_L=\frac{L^2}{2\log L}. \tag{1}
$$
Thus for each sufficiently large fixed square there are exponential upper and lower envelopes in physical time. For $\Sigma=\sigma^2 I$ the common leading rate is $2\pi^2\sigma^2\log L/L^2$. This is a statement with long time taken **first**. Existence of a single exact escape exponent for each fixed square, prefactors, degenerate corridor covariance and higher dimensions remain outside (1). Section 6 treats an important distinction if strict convexity permits isolated zero curvatures.

The method is to concatenate blocks at returns to a Young tower base. The cell sequence is determined by the return word. Bounded distortion then costs a constant per block. A separate exponential-moment bound for a capped clock prevents very long flights from invalidating the upper bound on survival.

## 1. Closed-system inputs

Use the unbounded gas up to exit. Let $\mu$ be invariant collision probability modulo the lattice, $\tau$ the flight duration, $\bar\tau=\int\tau\,d\mu$, and $\kappa$ the lattice change between successive collisions, using fixed bounded representatives. The discrepancy between true displacement and any consecutive sum of cell changes is uniformly bounded, by telescoping.

* [Dolgopyat and Chernov, Theorems 5 and 8](https://math.umd.edu/~dolgop/LorLog3.pdf) give the functional CLT with collision covariance $\bar\tau\Sigma$ and flow covariance $\Sigma$. Use linear interpolation in collision index.
* [Melbourne, Pène and Terhesiu, Sec. 2 and Proposition 2.1](https://arxiv.org/pdf/2108.13748) describe the two-sided Young tower for the collision system. Its quotient base has a full-branch Gibbs-Markov map $F$ with normalized base law $m$. The return count $R$ in collisions has an exponential tail and is constant on each branch. All $R$ cell changes in a return are constant on that branch, and $\psi=\sum_{j<R}|\kappa_j|$ belongs to $L^p(m)$ for $p<2$.
* We use the roof decomposition in [Pène and Terhesiu, Sec. 6.1, (6.10)–(6.12)](https://arxiv.org/pdf/2302.04254#page=39). The flight time is the sum of a function constant on tower atoms, a bounded Lipschitz quotient function in the forward separation metric and a coboundary with bounded transfer function $\chi$. In (6.11) the oscillation of $\chi$ after $l$ steps is $O(\theta^l)$ for some $\theta<1$ if the initial separation time exceeds $2l$. A finite word of base branches fixes the successive tower atoms up to its final return.

Two consequences will be used repeatedly. First, given **any** preceding cylinder of $j$ complete base symbols, the next return sequence has law between $B^{-1}m$ and $Bm$ for a fixed $B$. Indeed the image of the conditioned law has density proportional to the inverse Jacobian on its full inverse branch, and the oscillation of its log is bounded by a geometric sum from the symbolic distortion estimate. This comparison holds for all nonnegative functions of the future symbols, including events chosen separately for different past words.

Second, on a cylinder of $k$ full returns, let $T$ denote total flight time between the two base visits. Its oscillation among two-sided lifts is bounded by a fixed $C$. In fact, if the word has $n$ collisions, the quotient Lipschitz contribution to differences at index $j$ is $O(\theta^{n-j-1})$ since the onward atoms agree (enlarge $\theta<1$ if necessary). To compare the two transfer functions at time $j$, apply (6.11) from level $j-l$ with $l=\min(j,n-j-1)$ when positive. There are at least $n-j+l>2l$ matching onward atoms from that level. Bound endpoint terms by boundedness, and do the same at $j+1$. Summing the geometric bounds gives a uniform bound on the **sum of absolute flight-time differences**. Also $\big|\tau-|\kappa|\big|\le C_0$ by the bounded representative offsets. The same oscillation estimate holds after replacing each $\tau$ by $\min(\tau,H)$, uniformly in $H$, since truncation is 1-Lipschitz. All cylinder bounds may use essential suprema and infima. In particular no assumption that the clock is a quotient observable is needed.

## 2. Macroscopic return blocks

Write $\bar R=E_m R$ and $b=\bar R\bar\tau$. Fix $s>0$ and take
$$
k=\lfloor s A_L/b\rfloor
$$
base returns in a block. Under the normalized two-sided base law the number of collisions divided by $k$ tends to $\bar R$ and $T/k\to b$ by ergodicity and tower integration. Since $A_L\log A_L/L^2\to1$, the polygonal cell displacement during the block divided by $L$, parametrized on $[0,1]$ proportionally to collision index, converges to $(W_{su})_{0\le u\le1}$ for covariance-$\Sigma$ Brownian motion $W$.

For clarity, the base projects to a collision law with bounded density relative to $\mu$ (at most $\bar R$ by tower integration). The collision invariance principle transfers to that law. For one shift of the initial collision the rescaled paths differ by $o_{\Pr}(1)$ in sup norm on fixed time intervals since $\mu(|\kappa|>x)=O(x^{-2})$ and $A_L/L^2\to0$. For bounded Lipschitz tests one may thus average a fixed number of shifts of the initial density using invariance of $\mu$, then let that number grow by the mean ergodic theorem. The random terminal collision index can be substituted using tightness and its deterministic limiting ratio. Neither argument needs independence.

Set $H=\sqrt2 L$. Let $T^+$ be the cylinder supremum of the block time with individual flights capped at $H$, and $T^-$ the cylinder infimum of the uncapped time. Both divided by $A_L$ converge in probability to $s$. For the cap, the expected time removed divided by $A_L$ is at most $(k\bar R/A_L)\int(\tau-H)_+\,d\mu=o(1)$. The oscillation bounds justify the cylinder replacements.

Moreover for every fixed $r>0$,
$$
\sup_{L\text{ large}} E_m\exp(2rT^+/A_L)<\infty. \tag{2}
$$
A single return contributes at most the branch function $Y=\sum_{j<R}\min(H,|\kappa_j|+C_0)$. Then $Y\le HR$ and $Y\le\psi+C_0R$. With $z=2r/A_L$, Hölder's inequality for any $1<p<2$ gives
$$
E_m(e^{zY}-1)\le z E_m[(\psi+C_0R)e^{zHR}]\le C z
$$
because $zH\to0$. Conditional on preceding symbols the same upper bound holds with factor $B$ on the **increment** $e^{zY}-1$. Thus the expectation in (2) is at most $(1+BCz)^k$. In particular $e^{r T^+/A_L}\to e^{rs}$ in $L^1$ for fixed $s$.

## 3. Upper envelope on survival

Use cell labels divided by $L$ for positions. All surviving collision points must have labels in the closed square $U_L^+$ obtained by expanding $U$ on each side by $C_1/L$, using a bound on representative positions. Let $G_L(x)$ be the block event that all scaled cell labels, starting at $x$, stay in this enlarged square. It is determined by the word. With
$$
p_s=\sup_{x\in\overline U}\Pr(x+W_{[0,s]}\subset\overline U),
$$
we have
$$
\limsup_{L\to\infty}\sup_{x\in U_L^+} E_m[1_{G_L(x)}e^{r T^+/A_L}]
\le e^{rs}p_s. \tag{3}
$$
Take a convergent subsequence of starting points, apply the closed-set bound to the block limit and use (2). Convexity permits interpolation. Brownian motion started at a side exits the closed square immediately almost surely. From the interior, hitting the boundary at exactly time $s$ has probability zero. Thus $p_s$ uses the usual killed semigroup.

For $0<r<\lambda$ choose $s$ so large that $B e^{rs}p_s<1$. Indeed $p_s=O(e^{-\lambda s})$ by the Dirichlet spectral expansion, or by applying the $L^2$ bound between two unit heat-kernel steps on the bounded square. By (3), for all large $L$ the conditional expectation of the successful block weight is at most $\rho<1$ after any preceding word, with its known starting label. A final unrestricted block weight has expectation at most $C_{L,s}$ by (2) and distortion.

Here is the continuous-time stopping argument. Start at the base with a given cell label. On survival to time $t$, suppose $j$ blocks have been completed. Their labels pass all $G_L$ tests, each finished flight took at most $H$, and the part of the current flight spent before $t$ also took at most $H$. Consequently $t$ is at most the sum of the capped cylinder clocks of these $j$ blocks and one unrestricted block. Multiply by $e^{rt/A_L}$, bound by these exponential weights and sum over $j\ge0$. The resulting upper bound is $C_{L,s}\sum_{j\ge0}\rho^j$. This summation uses just necessary word tests, without conditioning future distributions on the actual stopping time.

To start at an arbitrary tower level in invariant collision probability, sum also over the initial branch and levels $0\le l<R$. Overestimate the entire initial incomplete return by $HR$ and ignore its survival tests. Its contribution, including multiplicity of levels, is bounded by $\bar R^{-1}E_m[R e^{rHR/A_L}]<\infty$ for large $L$. This also covers survival ending within that return. Otherwise the starting cell of subsequent blocks is fixed by the branch and level, and the distortion comparison applies after this first symbol.

Finally a surviving particle at time $t>H$ has its first forward collision within $H$ of the starting instant. In suspension coordinates the initial phase length with this property is at most $H$ per incoming flight, so the projected law of that next collision, restricted to these starts, is dominated by a finite $L$-dependent multiple of $\mu$ by collision invariance. In the lift only finitely many possible first collision cells are in the enlarged square. Summing the collision bound over them and allowing the delay $H$ yields $P_L(t)\le C_L e^{-rt/A_L}$. This proves the lower bound on $\gamma_-$ after sending $r\uparrow\lambda$.

## 4. Lower envelope on survival

Let $K=[1/3,2/3]^2$. Require the scaled labels to stay in a square inset by $2C_1/L$ and finish in $K$, starting anywhere in $K$. Require also $T^-\ge (1-\epsilon)s A_L$ with $0<\epsilon<1$. This event depends only on the next word. Its probability under $m$ has liminf uniformly in the starting point at least
$$
q_s=\inf_{x\in K}\Pr(x+W_{[0,s]}\subset U,\ x+W_s\in\operatorname{int} K).
$$
Use subsequence compactness and the open-set bound, first keeping a fixed positive margin and then sending it to zero. The clock condition costs $o(1)$. By positivity of the first eigenfunction on $K$ and the killed heat-kernel expansion, $q_s\ge c e^{-\lambda s}$ for all large $s$. Uniformity follows by the same heat-kernel smoothing applied to the spectral remainder.

Each such block keeps the real orbit inside by convexity, including the flights between collisions. The next conditional probability is at least $q_s/(2B)$ for large $L$. Concatenate $\lceil(t+1)/((1-\epsilon)s A_L)\rceil$ blocks. To obtain a lower bound in the prescribed initial distribution, start the tower base in one fixed central cell and integrate along an initial suspension interval of length less than both 1 and the positive minimum flight time. The resulting finite measure is dominated by a finite multiple depending on $L$ of the initial Liouville probability, by the base density bound and because the initial cell lies well inside the square. The extra unit of time covers this shift of origin. Thus
$$
\limsup_{L\to\infty} A_L\gamma_+(L)
\le\frac{\log(2B/q_s)}{(1-\epsilon)s}.
$$
Send $s\to\infty$, then $\epsilon\downarrow0$. This proves (1).

## 5. The escape window

At any fixed $s>0$ the flow invariance principle also gives
$$
P_L(s A_L)\longrightarrow \int_U \Pr(x+W_{[0,s]}\subset U)\,dx .
$$
Indeed all but an $O(1/L)$ initial mass comes from full cells. On those cells the cell index is independent of the microscopic phase, converges after scaling to uniform position, and representative offsets vanish. The boundary continuity argument is the one from (3). This fixed-window limit alone would not imply (1).

## 6. Strict convexity without positive curvature

If the term strictly convex is used in its set-theoretic sense, there is also a slower example. Place copies of $x^4+y^4\le a^4$ with $0<a<1/3$ at $\mathbb Z^2$. The scatterers are smooth and strictly convex, and horizontal and vertical corridors have positive width. The two facing tips of horizontally adjacent obstacles have zero curvature. For any square containing such a gap with room to spare,
$$
P_L(t)\ge c_L t^{-3},\qquad t\text{ sufficiently large}.
$$
Start in a fixed central subinterval of the gap with $|y|\le h/(4t)$ relative to the tip line and $|v_y|\le h/(4t^2)$. As long as $|y|\le h/t$, each reflection changes the vertical velocity by at most $C(h/t)^3$ since the vertical component of the normal is $O(|y|^3)$. There are at most $C'(1+t)$ collisions by separation and convexity. For fixed small $h$ this keeps $|v_y|\le h/(2t^2)$, closing the height bound by integration. The ray keeps bouncing between the two facing arcs since in this strip the intervening free channel is bounded by them. The initial phase volume gives the stated power, so both escape exponents vanish in this example. This observation does not address the standard positive-curvature class.

[Code](check.py) · [Output](check_output.txt) · [Record](log.md). The check tests the clock and normalization on an independent-flight benchmark, separate from the deterministic billiard proof.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
