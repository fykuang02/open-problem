# Necessary growth of the alternating product and a dispersion test for the amplitude

[Power estimate](ratio/README.md) · [String and transfer equivalence](../advance/inverse.md) · [Finite checks](check.py) · [Output](check_output.txt)

## 1. What the new power bound forces at every sufficiently large depth

Use the positive Lanczos coefficients $b_i$ of the single physical bond current, normalized to norm one, and the [natural step coordinate](../advance/inverse.md#4-a-parity-test-in-the-natural-step-coordinate). Write
$$
 w_i=\prod_{j=1}^i\frac{b_{2j-1}^2}{b_{2j}^2},\quad
 p_i=b_{2i+1}w_i,\quad
 h_i=1/b_{2i+1},\quad z_n=\sum_{i<n}h_i,\quad
 x_n=\sum_{i<n}\frac{h_i}{p_i},\quad m_n=\sum_{i<n}p_i h_i .
$$
Thus $w_0=1$, $z_n\to\infty$ by the linear upper bound on $b_j$, and $m_n=\mathcal M(x_n-)$ excludes the atom at $x_n$. Use the exact identity
$$
 \log(p_j/b_1)=\sum_{i=1}^j
 \log\left(\frac{b_{2i-1}b_{2i+1}}{b_{2i}^2}\right).
$$
For the $\epsilon>0$ proved in the [replacement estimate](ratio/README.md), let $\alpha=\epsilon/(1+\epsilon)>0$. Then at **every** sufficiently large $n$,
$$
 \frac{m_n}{z_n}\ge c z_n^\alpha,\qquad
 \max_{0\le j<n}\log(p_j/b_1)\ge\alpha\log z_n-O(1).            \tag{1}
$$
Indeed $z_n^2\le m_n x_n$ by Cauchy–Schwarz and $m_n\ge c x_n^{1+2\epsilon}$. Eliminate $x_n$ and use that $m_n/z_n$ is a weighted average of $p_i$. The maximum in (1) need not occur at the final index. In particular the positive parts of the displayed even-centered log second differences have divergent sum. An eventually log-concave sequence of coefficients is impossible. This gives a one-sided restriction, without identifying the asymptotic drift.

Conversely, for any unbounded subsequence where $m_n\le C z_n^{4/3}$ one would have $m_n\le C^3 x_n^2$ on the same subsequence. The [triangular trial](../iteration/faster.md) with $T=x_n^{3/2}$ would give $R_J(1/T)\gtrsim T^{2/3}$. Its comparison to the time average of the physical variance $V$ would force $\limsup V(v)/v^{2/3}>0$ and hence the same for $W$, by the [transfer inequality](../push/area.md). This sufficient upper bound on the mean parity product is open.

## 2. A diagnostic of microscopic variation

Define
$$
 D_n=\frac{x_n m_n}{z_n^2},\qquad
 D_n-1=\frac{1}{z_n^2}\sum_{i<j<n}
 h_i h_j\frac{(p_i-p_j)^2}{p_i p_j}.                            \tag{2}
$$
The identity follows by expanding the product. Even without any smoothness of the $p_i$, convergence of both cumulative ratios to a common $0<A<\infty$ requires
$$
 \liminf_{n\to\infty} D_n\ge\frac98 .                           \tag{3}
$$
In fact there is a more general bound. If $\mathcal M$ is regularly varying with any positive index $q$, meaning $\mathcal M(ax)/\mathcal M(x)\to a^q$ for every fixed $a>0$, then
$$
 \liminf D_n\ge\frac{(q+1)^2}{4q}.
$$

To prove this, use the piecewise linear function through $(x_i,m_i)$. Regular variation and monotonicity imply that every late relative mass jump tends to zero by squeezing between $(1\pm\eta)x_i$ and sending $\eta$ down to zero. The interpolant is therefore asymptotic to $\mathcal M$ since on the gap after $x_i$ it lies between $m_i$ and $m_{i+1}$. The slope on that gap is $p_i^2$. Rescale both axes so $(x_n,m_n)$ becomes $(1,1)$ and call the resulting function on $[0,1]$ $H_n$. Then
$$
 D_n^{-1/2}=\int_0^1\sqrt{H_n'(v)}\,dv,\qquad H_n(v)\longrightarrow v^q .
$$
On any fixed finite partition Cauchy–Schwarz bounds the integral by the sum of $\sqrt{\Delta v\,\Delta H_n}$. Pass to the limit superior and refine the partition. Away from zero these sums converge to the integral of $\sqrt q\,v^{(q-1)/2}$ by ordinary Riemann approximation. On $[0,a]$ the limiting contribution is at most $a^{(q+1)/2}$. Thus $\limsup D_n^{-1/2}\le 2\sqrt q/(q+1)$. Convergence to $A$ implies regular variation with index two by bracketing between nodes, as in the [amplitude equivalence](../advance/inverse.md).

In the special case of equality along a subsequence with $q=2$ there is a stability statement. The functions $\sqrt{H_n'}$ then converge in $L^2[0,1]$ along that subsequence to $\sqrt{2v}$. Indeed they have norm one. For any weak limit $g$, the same partition estimate on each subinterval yields $0\le g(v)\le\sqrt{2v}$ almost everywhere. Equality of the whole integrals forces equality almost everywhere. Weak convergence and equality of the norms yield strong convergence. Conversely this strong convergence implies $D_n\to9/8$ along the subsequence. Convergence of $\mathcal M(x)/x^2$ alone does not guarantee equality in (3).

## 3. A sufficient averaged criterion and the transfer constant

Suppose the following two ordinary means exist, both finite and positive,
$$
 P=\lim_{n\to\infty}\frac1{z_n}\int_0^{z_n}\frac{p(v)}{v^{1/3}}\,dv,\qquad
 Q=\lim_{n\to\infty}\frac1{z_n}\int_0^{z_n}\frac{v^{1/3}}{p(v)}\,dv,
 \quad p(v)=p_i\quad(z_i\le v<z_{i+1}).
$$
Assume also $h_i/z_i\to0$ for $i\ge1$. These are hypotheses on the tail. The mesh assumption and positivity extend the means to arbitrary real endpoints by squeezing the numerators. Integration by parts against $v^{1/3}$ and $v^{-1/3}$, respectively, gives
$$
 m_n\sim\tfrac34 P z_n^{4/3},\qquad x_n\sim\tfrac32 Q z_n^{2/3}.
$$
For instance writing the first primitive as $Pv+o(v)$ gives a boundary term $Pz_n^{4/3}$ and a subtracted integral asymptotic to $Pz_n^{4/3}/4$. For the second the added integral is asymptotic to $Qz_n^{2/3}/2$. The fixed initial segment causes no difficulty. Neighboring masses have ratio tending to one, so both sides of each node give
$$
 D_n\longrightarrow\frac98 P Q,\qquad A=\frac{P}{3Q^2},\qquad
 \lim_{t\to\infty}\frac{V(t)}{t^{2/3}}=
 \frac{1}{4\Gamma(5/3)\Lambda(2A)^{1/3}},\qquad
 \Lambda=-\operatorname{Ai}'(0)/\operatorname{Ai}(0).
$$
The last implication uses the [single-bond string theorem](../advance/inverse.md), with initial magnetizations $\pm h_{\rm bias}/4$ in linear response. This gives no limit at a fixed nonzero bias.

For an illustration with $z_i=i$, take $p_i=(i+1)^{1/3}$ times alternating factors $1,2$. The two means are $3/2,3/4$ by integrating over each unit interval, even though the local product divided by $z_i^{1/3}$ oscillates. These data correspond to positive Jacobi coefficients by taking $b_{2i+1}=1$ and $b_{2i+2}=\sqrt{p_i/p_{i+1}}$. Then $D_n\to81/64>9/8$, $A=8/9$. This example exhibits strictness of (3) for abstract data. The two limiting means, the value of $A$ and the microscopic transfer coefficient are not established here for the XXX chain.
