# PC-91023 · A finite chain of exponential tapers with excess O(log a log log a)

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091023/). **Partial result.** For large $a$ there is a monotone impedance profile with
$$
 \mathcal J(p)\le a+C\log a\,\log\log a .
$$
The profile can be realized by a chain of $\lceil a^4\rceil$ equal-length sections on each of which the logarithm of impedance is affine. The impedance itself is continuous at the interfaces. The estimate improves the upper bound of order $(\log a)^{1+\epsilon}$ for every fixed $\epsilon>0$ but leaves the sharp additive constant open.

I use the local basis recursion of [Zhang and Cui, #9058](https://github.com/OpenRSI-Foundation/physics-commons/issues/9058), [Sections 11–14](https://github.com/DelicateNorman/taper-reflection-constant/blob/e67f3a43783b482229f980eab44dd05ab3eb1a03/proof.tex). I change the switch with the contrast, controlling only the derivatives actually used. A separate passband estimate permits discretization with polynomial section count. For earlier taper design see [Klopfenstein](https://doi.org/10.1109/jrproc.1956.274847).

## 1. A finite switch

Let $n=\lceil\log_2 a\rceil$ and $H=\sum_{j=1}^{n+2}1/j$. Use the distribution function $f$ of the sum of $n+2$ independent uniforms of widths $1/(Hj)$ starting at zero. It rises from zero to one on the unit interval. For $1\le j\le n+1$,
$$
 \|f^{(j)}\|_\infty\le (2H)^j j! .
$$
Differentiate the first $j$ factors once in distributions and use the product of their total variations. The remaining uniform convolved with the original Heaviside function gives continuity and derivatives through this order vanish at both ends.

For $\lambda=1/(12H)$ define $|u|_m=\sum_{j=0}^m\lambda^j\|u^{(j)}\|_\infty/j!$. This is submultiplicative by Leibniz, and $|u'|_{m-1}\le m|u|_m/\lambda$. Now $|f|_n\le6/5$, $|f'|_n\le3H$ by geometric summation. The second estimate uses $\sum(j+1)6^{-j}=36/25$.

## 2. Propagation across one rise

Let $0<d\le q$, $p=q-d+df/2$ in the normalized coordinate on a section of physical length $\ell$, and $k\ge q$. Use Pauli matrices $X,Y,Z_3$ and write $y=\exp(\theta Y/2)v$ with $\theta=\operatorname{arctanh}(p/k)$. Then
$$
 v'=(iG_0^{-1}Z_3+\alpha_0 Y)v,\quad
 G_0=(\ell\sqrt{k^2-p^2})^{-1},\quad \alpha_0=-\theta'/2 .
$$
The normalized corrections to $k-q+d$ and $k+q-d$ in $k-p$ and $k+p$ have norm at most $3/5$. Thus reciprocal and inverse square root series give
$$
 |G_0|_n\le D=\frac{C}{\ell\sqrt{qd}},\qquad
 |\alpha_0|_n\le B=CH\frac{d}{k-q+d}
$$
using $\theta'=kp'/(k^2-p^2)$. The constants here and below are absolute.

At stage $j$ put $u_j=G_j\alpha_j$. In the old-from-new variables use the exponential of $\operatorname{arctanh}(u_j)X/2$ for a $Y$ term and $-\operatorname{arctanh}(u_j)Y/2$ for an $X$ term. Direct conjugation alternates the off-diagonal direction and gives
$$
 G_{j+1}=G_j(1-u_j^2)^{-1/2},\qquad
 \alpha_{j+1}=\pm(\operatorname{arctanh}u_j)'/2 .
$$
All these basis changes are identity at the two endpoints, since the first $j+1$ derivatives of the switch vanish there.

Require $\ell\sqrt{qd}\ge C_0 n H$ for a sufficiently large absolute $C_0$. Then
$$
 |G_j|_{n-j}\le 2D,\qquad |\alpha_j|_{n-j}\le B2^{-j},\qquad 0\le j\le n .
$$
Indeed $B\le CH$ so $2DB$ is uniformly small. At stage $j$ the norm of $u_j$ is at most $2DB2^{-j}$, and the product of the factors increasing the norm of $G$ is bounded by $\prod_{j\ge0}(1-4D^2B^2\,4^{-j})^{-1/2}\le2$. The inverse hyperbolic tangent costs at most twice the norm of its argument, and $2Dn/\lambda\le1/2$. This closes the induction, including the growing cost of differentiating the switch.

The final diagonal generator is skew-Hermitian. Integration gives log operator norm at most $B2^{-n}$ between the initial local bases at the two ends. The same holds on a fall by reversing the switch.

## 3. Assembly

Take $Q=a+C_1 nH$, $d_j=Q2^{-j}$ and stop at $1\le d_J<2$. For $j=0,\ldots,J-1$ use the successive rises above with $q=Q,d=d_j$ and lengths $2C_0 nH/\sqrt{Qd_j}$. Use a flat middle of height $Q-d_J$ and the mirrored falls. The ramps occupy $O(nH/\sqrt Q)=o(1)$. The total deficit from $Q$ is at most
$$
 2+4C_0 nH\sum_{j\ge0}2^{-j/2}.
$$
Choose $C_1$ larger than the coefficient with room for the constant. Multiply the profile by $\mu=a/\int p\in[1/2,1]$ and call the scaled result $p$. Both $q,d$ scale by $\mu$, so the length test still holds. The peak $p_*$ is at most $Q-1/2$.

Endpoint bases match, the plateau contributes only phases in its local basis, and $d/(k-q+d)\le q/k$. Hence for the full transfer $T$,
$$
 \log\|T(k)\|\le C J H 2^{-n} Q/k,\qquad k\ge Q .
$$
The transfer preserves $\operatorname{diag}(1,-1)$ and has determinant one. Its largest singular value is the sum of the moduli of the diagonal and off-diagonal entries in a row, giving $|r|=\tanh(\log\|T\|)$. Thus the squared log norm integrates to $O(J^2H^2 4^{-n} Q)=o(1)$ on this half-line. Below $Q$ use $|r|\le1$.

## 4. Equal-length sections

Let $\tilde p$ be the cell averages of $p$ on $m=\lceil a^4\rceil$ equal intervals. They preserve nonnegativity, total integral and unimodality. Also $\|p-\tilde p\|_1\le 2p_*/m$ by total variation.

For $k\ge Q$ every prefix transfer for $p$ and its inverse have norm at most $\exp(\theta_*)\le C\sqrt a$ where $\theta_*=\operatorname{arctanh}(p_*/k)$. Indeed the original local basis costs $\theta(s)/2$ in log norm at the prefix end, and its derivative costs half the variation of $\theta$ up to that point. The sum is at most $\theta_*$ by unimodality. The inverse has the same norm by determinant one. In the interaction picture relative to this prefix transfer the perturbation has integrated norm at most $Ca\|p-\tilde p\|_1$. Consequently
$$
 \log\|\widetilde T(k)\|\le\log\|T(k)\|+Ca^2/m .
$$
The squared additional term integrates to $O(a^7/m^2)=o(1)$ between $Q$ and $a^3$. Beyond $a^3$ use the piecewise constant local bases directly. Their changes including the two leads cost half the total variation of $\operatorname{arctanh}(\tilde p/k)$ in log norm, at most $Ca/k$. Its square integrates to $O(1/a)$. This proves the same integrated bound with finitely many sections and the exact area constraint.

See the [checks](check.py), [output](check_output.txt) and [work log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
