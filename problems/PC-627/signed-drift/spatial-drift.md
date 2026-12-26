# Spatial scales in the original signed mean

Take the zero-field model, the smoothed width $W_J$, and the sign convention for $D_n$ of [Localization](localization.md). Here $M=2^{n+1}$, $U=\log M$, $s=e^v$. At each level use its own inverse temperature $b_J(s)$ for each shape. Set
$$
 k_U(v)=\frac{e^v}{M^2+e^{2v}},\qquad
 \mathcal A_J(v)=\sum_i J_i A_J(e_i;v),\qquad
 d\pi_{J,U}(v)=\frac{k_U(v)}{2W_J(M)\mathcal A_J(v)}\,dv,\quad v>0 .
$$
Here $A_J(x;v)$ is the two-root disconnection probability at displacement $x$. The level law $\pi_{J,U}$ is the image of $f_M(\chi)d\beta/W_J(M)$ by [Thermal scales (1)](../critical-comparison/thermal-scales.md). It uses the **whole** disordered interval.

Choose any one axis for each shape. With the normalized axial disconnection $q_i$ of [Folding (1)](folding.md), write
$$
 c_J(j;v)=\log\frac{q_i(2^{j+1})}{q_i(2^j)},\qquad
 C_J(N;v)=\sum_{j=0}^{N-1}c_J(j;v),\qquad S_N=C_A(N;v)-C_B(N;v).
$$
Each individual increment is in $[0,\log4]$. The sign convention for $S_N$ is the reverse of the band comparison in Folding §4. Throughout, constants may depend on the shapes.

## 1. A common spatial cutoff without a thermal exponent

For any $v\ge1$ and integer $N\ge1$,
$$
 e^{C_J(N;v)}\le C/\mathcal A_J(v),\qquad
 e^{C_J(N;v)}\ge c/\mathcal A_J(v)\quad\text{if }2^N\ge4\xi_{J,i}(v).       \tag{1}
$$
Indeed the left hand side is $q_i(2^N)/q_i(1)$. Uniform comparison of $q_i(1)$ with $\mathcal A_J$ follows as in [Folding §4](folding.md). The numerator is at most one, and at least $1-e^{-2}$ under the length restriction.

Take $N=\lceil\log_2(MU)\rceil$. Set
$$
 Z_J(N,U)=\int_1^\infty k_U(v)e^{C_J(N;v)}\,dv .
$$
Then for all large $n$,
$$
 c W_J(M)\le Z_J(N,U)\le C W_J(M).                                 \tag{2}
$$
The upper bound is immediate. For the lower bound discard $v<1$, costing $O(M^{-2})$ in $W_J$. Also discard inverse temperatures at distance less than $c_0/M$ from the transition. This costs at most $c_0/M$. Use $W_J\ge c_J/M$ and choose $c_0$ so that together these losses take less than half the integral. On the rest, [Thermal (3)](../fixed-ratios/thermal.md) gives $\xi_{J,i}\le C M U$ by monotonicity. A fixed number of extra doublings suffices for (1), and removing them costs only a fixed factor by the increment bound. This argument discards levels separately at each shape for the lower bound. The integration domain in $Z_J$ remains common.

Let $\Pi_t$, $0\le t\le1$, have density proportional to $k_U\exp((1-t)C_A+tC_B)$ on $v\ge1$, with this choice of $N$. Then
$$
 \boxed{\quad
 2D_n=\frac1{n\log2}\sum_{j<N}\int_0^1
       \mathbb E_{\Pi_t}[c_A(j;v)-c_B(j;v)]\,dt+O(1/n).
 \quad}                                                          \tag{3}
$$
The bounded exponents at each fixed $n$ justify differentiating the log integral in $t$. The sum before division is $\log(Z_A/Z_B)$. Use (2) and [Law (2)](../critical-comparison/law.md). In particular any $o(n)$ spatial indices, even selected separately at each $t,v$, have vanishing total normalized contribution. One can use just $j=0,\ldots,n$ in (3) at cost $O(\log n/n)$, keeping $\Pi_t$ fixed or recomputing the endpoint integrals with that cutoff. In the latter case compare the two log integrals by the uniform bound on the omitted sum.

## 2. An obstruction under the true level law

For each $N$ and $z\in\mathbb R$ we have the one-sided estimate
$$
 \pi_{A,U}\{v\ge1,\ 4\xi_{A,i}(v)\le2^N,\ S_N\le z\}
      \le C e^z W_B(M)/W_A(M).                                   \tag{4}
$$
On the specified set, (1) gives $1/\mathcal A_A\le C e^z/\mathcal A_B$ with **no** length restriction on $B$. Integrate and divide. This remains true if the choice of axis is measurable and varies with the level. The constants can be taken over all axes.

For instance take $a_{A,U}=-\log W_A(M)/U$, $\delta_U=\log(W_A/W_B)/U$, $\epsilon>0$, and
$$
 N_A=\left\lceil (a_{A,U}+\epsilon)U/\log2\right\rceil .
$$
Then
$$
 \pi_{A,U}\{ S_{N_A}\le(\delta_U-\epsilon)U\}
      \le C_\epsilon e^{-\epsilon U/2}+C e^{-U}.                  \tag{5}
$$
Indeed $1/2-O(1/U)\le a_{A,U}\le1+O(1/U)$ by the two thermal bounds and [Thermal scales §1](../critical-comparison/thermal-scales.md). The level interval $v<1$ has probability $O(e^{-U})$. The region within $W_A(M)e^{-\epsilon U/2}$ of criticality has probability at most $e^{-\epsilon U/2}$. Elsewhere (3) of [Thermal](../fixed-ratios/thermal.md) bounds $4\xi_{A,i}$ by $C_\epsilon U e^{(a_{A,U}+\epsilon/2)U}$, eventually below $2^{N_A}$. Apply (4).

In particular, if $D_n$ fails to tend to zero, pass to a subsequence and swap shapes if necessary so that $\delta_U\ge d>0$. At levels sampled from the actual $A$ law, a positive fraction of spatial indices must then have a positive discrepancy bounded away from zero, with failure probability exponentially small in $U$. Indeed (5) with $\epsilon<d/2$ forces $S_{N_A}>dU/2$ and $N_A=O(U)$, while each summand is at most $\log4$. The short and long ends of this spatial range can both be removed with a small fixed fractional loss.

## 3. With unequal powers the discrepancy must occur strictly inside the smaller thermal range

Suppose both susceptibility exponents exist and write
$$
 a=1/\gamma_A,\qquad b=1/\gamma_B,\qquad \Delta=b-a>0.
$$
The convention is that $A$ has the larger width in logarithmic order. Fix $\alpha,\lambda>0$ with $2\alpha+\lambda<\Delta$ and put
$$
 \mathcal J_U=\{j\in\mathbb Z:\ \alpha U\le j\log 2 <(a-\lambda)U\}.
$$
For every fixed $0<\eta<1$ and $0<d<\Delta-2\alpha-\lambda$, the probability under $\pi_{A,U}$ that **both**
$$
 |v-U|\le\eta U,\qquad
 \sum_{j\in\mathcal J_U}(c_A(j;v)-c_B(j;v))\ \ge\ dU               \tag{6}
$$
hold is $1-O(e^{-cU})$ for some $c>0$. The second assertion compares doublings starting between $M^\alpha$ and $M^{a-\lambda}$ at common susceptibility levels $M^{1+o(1)}$ in probability. Here $a\ge 1/2$ and $b\le 1$ imply $\Delta\le a$, so the stated window has positive logarithmic length.

Indeed $a_{A,U}=a+o(1)$ and $\delta_U=\Delta+o(1)$. Outside the exceptional sets used to prove (5), $\xi_{A,i}\le e^{(a+\epsilon)U}$ and $S_{N_A}\ge(\Delta-\epsilon-o(1))U$. Discarding the short indices costs at most $2\alpha U+O(1)$ by (7) of [Folding](folding.md). For the long indices put $K=\lceil(a-\lambda)U/\log2\rceil$. The cost is bounded by the entire positive $A$ tail
$$
 -\log q_{A,i}(2^K)\le O(1)+\log^+(\xi_{A,i}/2^K)
       \le(\lambda+\epsilon)U+O(1)
$$
by the linear lower bound after Folding (6). For arbitrary $0<K\le N_A$ the simultaneous upper bound is $O(1)+[(a+\epsilon)U-K\log 2]_+$. The last inequality above uses $K\log2\ge(a-\lambda)U$. Choose $2\epsilon<\Delta-2\alpha-\lambda-d$. This proves the second assertion. For the first, the upper tail has mass at most $d_A(M^{1+\eta})/W_A(M)=\exp(-a\eta U+o(U))$ with $d_A(s)=\beta_c(A)-b_A(s)$. The lower tail has mass at most
$$
 2M^{-2\eta}\frac{W_A(M^{1-\eta})}{W_A(M)}
     =\exp(-(2-a)\eta U+o(U)),
$$
by comparing the two weights on $\chi\le M^{1-\eta}$. These estimates use only logarithmic powers.

For clarity, let $d_*=d\log2/(a-\alpha-\lambda)$. For every $0<\theta<d_*$, (6) forces at least a fraction
$$
 \frac{d_*-\theta-o(1)}{\log4-\theta}
$$
of indices in $\mathcal J_U$ to have $c_A-c_B\ge\theta$. This follows by bounding the other summands by $\theta$. This necessary condition concerns typical levels of one actual law and many spatial scales at the **same** level. No regular variation or matching of correlation lengths was used. We have no bound yet excluding this pattern for two inequivalent ratios.

## 4. A test on sets of small probability

Here is a simultaneous version with no exponent input. Abbreviate $W_A=W_A(M)$ and similarly for $B$. For each $x\ge0$, outside a set of $\pi_{A,U}$ probability at most $C(e^{-U}+e^{-x/2})$, **all** pairs of axes and integers $0\le l<h$ satisfy
$$
 \boxed{\quad
 S_h-S_l\ \ge\ \log(W_A/W_B)
   -\log\left(1+\frac{U}{2^h W_A}\right)-2l\log2-x-C .
 \quad}                                                         \tag{7}
$$
Here $S_0=0$. The indices and axes may even be selected after the level is observed.

To prove this, write $Z=\max_i\xi_{A,i}$. On $v\ge1$, (1) and the linear lower bound in Folding give
$$
 S_h\ge\log(\mathcal A_B/\mathcal A_A)-\log(1+Z/2^h)-C,\qquad
 S_l\le2l\log2 .
$$
The full change of density and the thermal differential inequality imply
$$
 \mathbb E_{\pi_{A,U}}\frac{W_A\,\mathcal A_A}{W_B\,\mathcal A_B}=1,
 \qquad
 \mathbb E_{\pi_{A,U}}
       [\mathbf1_{\{1\le v\le4U\}} W_A Z/U]\le C.
$$
Indeed $Z\le C e^v\mathcal A_A$ by [Thermal §2](../fixed-ratios/thermal.md) and the susceptibility derivative identity. Enlarge the constant on compact levels. Now $\int_1^{4U}k_U(v)e^v\,dv\le4U$. The excluded upper levels cost at most $d_A(e^{4U})/W_A\le C e^{-U}$ and the lower levels cost the same order. Apply Markov's inequality to both variables at $e^{x/2}$ and combine. No union bound over the chosen indices is needed.

**Sufficient comparison.** Fix any reference shape $A$ and put $h=\lceil\log_2(1/W_A)\rceil$, $l=o(U)$ nonnegative and integral. Suppose there are $y_U=o(U)$, $y_U\ge0$, for which
$$
 \pi_{A,U}(S_h-S_l\le y_U)\ge e^{-o(U)},\qquad
 \pi_{B,U}(S_h-S_l\ge-y_U)\ge e^{-o(U)} .                       \tag{8}
$$
Then $D_n\to0$. Indeed, use (7) with the wider shape first. Its width is at least $W_A$, so the logarithmic loss is at most $\log(1+U)$. A subsequence with $|\log(W_A/W_B)|\ge cU$ would violate one of (8) on taking $x=cU/2$. This proves the assertion by Law (2). One can also take $h=n+1$ since both widths are at least $c/M$. If only $\gamma_A$ is known, $h=\lceil U/(\gamma_A\log2)\rceil$ works as well, with a loss $o(U)$.

For example polynomially small probabilities in $U$ suffice. The two level sets can be different. The criterion does not ask for small absolute errors on typical levels or a comparison at every single level. It remains to establish the two lower probabilities for genuine changes of coupling ratio.
