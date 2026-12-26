# PC-14347 · A return-kernel criterion and a logarithmic obstruction to a cubic remainder

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014347/) · [Open billiards survey](https://arxiv.org/abs/1007.4166) · [Linear response for Sinai leaks](https://arxiv.org/abs/2604.19671)

I give a sufficient hypothesis on the **closed** collision process for the stated continuous-time formula. Under it the remainder is $O(h^3 L_h^2)$, $h=h_A+h_B$, where $L_h$ measures the summability of ordered return kernels. Under the first-gap moment requirement (4), a bounded $L_h$ suffices for a cubic remainder. A constant-roof suspension with two shrinking interval holes and no common short periodic orbit attains the larger $h^3\log^2(1/h)$ order. This last example is a symbolic model. I do not infer that it refutes the cubic claim within smooth planar dispersing billiards.

## 1. Hypothesis and result

Use stationary collision law, an invertible collision map $F$ (or its natural extension) and roof $0<a\le\tau\le b<\infty$, $\mu=\langle\tau\rangle$. The initial flow law is the normalized invariant suspension. For increasing times $i_1<\cdots<i_k$ and variables $X_l\circ F^{i_l}$, define the ordered kernel $K$ by summing over partitions into **consecutive blocks of the list**. For each partition multiply the joint moments within its blocks, with sign $(-1)^{\#\text{blocks}-1}$. Thus $K_1$ is expectation and $K_2$ is covariance. Inversion expresses any ordered moment as the sum of products of these kernels over the same interval partitions, by ordinary inclusion-exclusion on the cuts.

Use as test letters the functions
$$
 (\tau/b)^j,\qquad (1_A/h_A)(\tau/b)^j,\qquad (1_B/h_B)(\tau/b)^j,\qquad j\ge0.
$$
For all lists from this alphabet assume
$$
 |K|\le C^k\prod_{l<k}d_h(i_{l+1}-i_l),\qquad
 1+\sum_{r\ge1}e^{\eta_h r} d_h(r)\le L_h,\qquad h L_h=o(1), \tag{1}
$$
where $d_h\ge0$, $C$ is uniform and $\eta_h>0$ can shrink arbitrarily fast. Assume also $h^2\sum_{l\ge1} l d_h(l)=o(1)$ as in (4). This is an all-orders, hole-dependent condition. It concerns finite-time correlations and does not contain the unknown escape rates or an assumption on their derivatives. Ordinary exponential mixing of two fixed smooth observables would be insufficient to impose (1).

For $H=A,B,A\cup B$ let $r=h_H$, $\chi=1-1_H$, $\tau_H=\langle\tau\chi\rangle/(1-r)$ and $u_H=\chi[1+r(\tau-\tau_H)/\mu]/(1-r)-1$. Then the three flow exponents exist for sufficiently small $h$ and
$$
 \gamma_{A\cup B}-\gamma_A-\gamma_B
 =-\frac1\mu\sum_{j\in\mathbb Z}\langle u_A(u_B\circ F^j)\rangle
 +O(h^3L_h^2). \tag{2}
$$
This is leading when the mixed term dominates the error. No lower bound on that term is presumed.

## 2. Scalar renewal argument for the exponent

Set $w=\chi e^{z\tau}-1$ and $Z_n(z)=\langle\prod_{i=0}^{n-1}(1+w\circ F^i)\rangle$. For complex $|z|\le C_0 r$ with $C_0>3/\mu$, the Taylor expansion of $w$ in the alphabet has total absolute coefficient sum $O(r)$. The same norm of $\partial_z w$ is $O(1)$. By stationarity write $K_k(w;g)$ for the ordered kernel with all letters $w$ and positive successive gaps $g=(g_1,\ldots,g_{k-1})$. An exact generating identity is
$$
 \sum_{n\ge0} Z_n(z)y^n=\frac1{1-y-B(y,z)},\qquad
 B(y,z)=\sum_{k\ge1}\sum_g K_k(w;g)y^{1+\sum g_l}. \tag{3}
$$
Indeed expand the product by occupied indices and invert their ordered moments. The first tile is either one empty step or the entire interval spanned by the first kernel block, including its internal gaps. Contiguous kernel blocks are allowed. This proves (3) first as formal series.

For $|y|\le e^{\eta_h}$ the estimate on $B/y$ is a convergent geometric majorant $\sum_{k\ge1}(C_1 r)^k L_h^{k-1}$. We can decrease $\eta_h$ to at most one. The tail $k\ge3$ is $O(r^3 L_h^2)$ at $y=1$. By differentiating the series at $y=1$, $\partial_z B(1,z)=\mu+O(r L_h)$, and $B(1,z)=-r+\mu z+O(r^2 L_h)$. There is a positive real root $z_*$ of $B(1,z_*)=0$ with $z_*=r/\mu+O(r^2 L_h)$.

For clarity, an additional argument is needed if $\eta_h$ is very small: the majorant alone need not bound the $y$ derivative uniformly. For the theorem I use the following **first-gap moment requirement** as part of (1):
$$
 h^2\sum_{l\ge1} l d_h(l)=o(1). \tag{4}
$$
It holds in the example below. Differentiating $B$ with respect to $y$ on $|y|\le1$ gives $O(r)+O(r^2\sum l d_h(l))=o(1)$, by summing the geometric majorant with one distinguished gap. Consequently at $z_*$ the only denominator zero on this disk is $y=1$, simple, by the Lipschitz bound on $B$. For each fixed sufficiently small pair of holes, analyticity gives a slightly larger disk with only that simple zero. In a neighborhood of $z_*$ the zero continues to $y(z)$, real positive on the real line. Subtracting its pole gives
$$
 Z_n(z)=c(z)e^{nP(z)}+O((1+\epsilon_h)^{-n}),\quad
 P(z)=-\log y(z),\quad P(z_*)=0,\quad
 P'(z_*)=\frac{\partial_z B}{1+\partial_y B}(1,z_*)>0
$$
with $c(z_*)=1/(1+\partial_y B(1,z_*))>0$. The disk and neighborhood here need no uniform size.

Here are the flow details. Start just before a collision in collision law and write $S_n=\sum_{i<n}\tau\circ F^i$. If survival exceeds $t$, there is a surviving prefix of $n$ safe collisions with $S_n\ge t$. For $z<z_*$ sufficiently close, the sum of $Z_n(z)$ is finite because $P(z)<0$, giving an upper survival bound $C_z e^{-zt}$. Conversely, weight safe prefixes by $e^{z_*S_n}$ and normalize by $Z_n(z_*)$. Under that probability $S_n/n$ concentrates at $v=P'(z_*)$ by the exponential Markov bound with $z_*\pm\epsilon$ and differentiability. Take $0<\delta<v$, $n=\lceil(t+1)/(v-\delta)\rceil$. On the typical event the safe prefix extends beyond $t$ and $S_n\le n(v+\delta)$. Undoing the weight yields survival at least $c e^{-z_*n(v+\delta)}$ for large $t$. Send $\delta$ to zero. For the equilibrium flow start the next collision is delayed by at most $b$, and its law has density between $a/\mu$ and $b/\mu$ relative to collision law. This gives the same exponent.

## 3. Second-order coefficient

Put $v_H=-1_H+r\tau/\mu$, which is centered and additive for disjoint holes. At $z=z_*$ the alphabet coefficient norm of $w-v_H$ is $O(r^2 L_h)$. Expanding the singleton and the pair terms in $B(1,z_*)=0$ gives
$$
 \gamma_H=\frac r\mu+\frac{r\langle\tau1_H\rangle}{\mu^2}
 -\frac{r^2\langle\tau^2\rangle}{2\mu^3}
 -\frac1\mu\sum_{l\ge1}\langle v_H(v_H\circ F^l)\rangle
 +O(r^3 L_h^2).
$$
The pair replacement costs $O(r^3 L_h^2)$ by the $k=2$ case of (1). Subtraction for the two holes combines the positive and negative lags by stationarity. Because $1_A1_B=0$, the two explicit quadratic terms supply precisely $-\langle v_A v_B\rangle/\mu$. Finally $\langle u_H\rangle=0$ and $u_H-v_H$ costs $O(r^2)$ in the same coefficient norm, from $\tau_H-\mu=O(r)$. This suffices for every nonzero lag. At lag zero, products involving two copies of the same normalized hole letter could be large, but the two different letters have zero product and all other cross moments are bounded. This proves (2).

## 4. A sharp logarithmic example

Use a unit-roof suspension of the two-sided uniform four-symbol shift. The future coordinate is the ordinary base-four expanding map. Use interval holes specified by the length-$n$ words $10^{n-1}$ and $20^{n-1}$ (digits, including $n-1$ trailing zeros), with half-open boundaries. Each has mass $p=4^{-n}$. There are no overlaps at displacements $1,\ldots,n-1$, even self overlaps. In particular no bounded-period orbit hits both for large $n$. Independence holds across gaps at least $n$. In the ordered kernel such a gap forces cancellation by toggling the cut there. All joint moments of normalized hole letters at distinct times are bounded by one, since a close pair is impossible and otherwise the defining digits are disjoint. Constants in a list do not change this bound. Thus (1),(4) hold with $C=2$, $d_h(l)=1_{l<n}$, $\eta_h=1/n$, $L_h=O(n)$.

For $m=1,2$ forbidden words, put $p_m=mp$. The probability of avoidance up through $k$ digits satisfies $a_k=a_{k-1}-p_m a_{k-n}$ for $k\ge n$, $a_0=\cdots=a_{n-1}=1$. Indeed a terminal forbidden word automatically rules out every preceding overlap. The generating denominator is $1-y+p_m y^n$ and the numerator is one. Counting collisions rather than digits just shifts the index by $n-1$. Hence the small escape exponent solves $1-e^{-\gamma}=p_m e^{(n-1)\gamma}$, giving
$$
 \gamma(p_m)=p_m+(n-\tfrac12)p_m^2+
 (\tfrac32 n^2-\tfrac32n+\tfrac13)p_m^3+O(n^3p_m^4).
$$
The small root is the first positive singularity by monotonicity near one and the preceding existence result. The remainder is uniform by applying the analytic implicit function theorem to $x=n\gamma$, $u=np_m$ in $n(1-e^{-x/n})=u e^{(1-1/n)x}$, regular also at $1/n=0$.

The proposed correlation term is exactly $(2n-1)p^2/(1-p)^2$ from the $2n-1$ excluded lags. The difference between the actual mixed exponent and that term is therefore
$$
 (9n^2-13n+4)p^3+O(n^3p^4).
$$
It is asymptotic to $9 n^2 p^3$, excluding a uniform cubic remainder in this suspension even with a long exclusion window. Compare [Dettmann on logarithmic corrections for expanding maps](https://arxiv.org/abs/1112.5390). Verifying (1),(4) or sharper replacements for moving planar billiard leaks is the main unresolved issue here.

[Work log](log.md)

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
