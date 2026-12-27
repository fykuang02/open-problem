# An equal-packet four-point bound at short and intermediate times

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014065/) · [Condition (E)](../../next/endpoint.md) · [Earlier spatial estimate](../../cut/README.md) · [Checks](check.py) · [Output](check_output.txt)

Consider the spin-half XXX chain with product trace $\omega$, Heisenberg evolution $U_t$, $S_i^a=\sigma_i^a/2$ and bond currents $J_i=S_i\times S_{i+1}$. Put $B_i(t)=\int_0^t U_s J_i\,ds$, $b_i(t)=\omega(B_0^z(t) B_i^z(t))$, and

$$
 M(t)=1+\sup_{0\le v\le t}\left(\sum_i |b_i(v)|\right)^{1/2}.
$$

The tracial Schatten norms are normalized. Fixed-time finiteness follows from finite-range Lieb–Robinson propagation. The proof below uses a stronger notion of bounded spatial response than the signed total-current norm, but assumes no growth power for it.

**Claim.** At every fixed $A<\infty$, $0<t\le A l$ and every integer $l\ge2$, take the triangular probability $w$ of width $2l-1$ from the [cut proof](../../cut/README.md), and set

$$
 Y=\sum_i w_i B_i^y(t),\qquad Z=\sum_i w_i (S_i^x+S_{i+1}^x),
 \qquad F=(YZ+ZY)/2.
$$

Then
$$
 \omega(Y^2 Z^2)\le C_A M(t)^2/l^2,\qquad
 \sum_x \omega(F\tau_x F)\le C_A M(t)^2/l .                 \tag{1}
$$

This controls precisely the overlapping spin and current packets, without a spatial separation or a logarithm. It is a substitute for (E) in that range for the purpose of the dyadic overlap estimate. It does not give the bare ratio to $\omega(Y^2)$, which can be smaller than $M(t)^2/l$. The constant will be polynomial in $1+A$. The regime $t/l\to\infty$ needed to close the $2/3$ lower bound remains problematic.

## 1. Uniform packet estimates

For integer length $L\ge1$ write
$$
 y_f(t)=L^{-1/2}\sum_i f_i B_i^a(t),\qquad
 G_g=L^{-1/2}\sum_i g_i S_i^b.
$$
Here $f,g$ are real, supported on arbitrary intervals of at most $L$ sites. The intervals and spin axes need not coincide. Assume $|f_i|\le 1/L$, $|g_i|\le1$, and $|g_{i+1}-g_i|\le1/L$ including endpoints. Write $m=M(t)/L$. We will prove for a small absolute $a_0>0$, $t\le a_0 L$,

$$
 \|y_f(t)\|_2\le m,\qquad
 \|y_f(t)\|_8^8\le C m^{8/3},\qquad
 \|y_f(t)G_g^4\|_2\le C m .                                   \tag{2}
$$

The first estimate follows by expanding the square, using translation invariance and rotation symmetry and $\sum_i f_i^2\le 1/L$. Every fixed moment of $G_g$ is uniformly bounded by the independent-spin exponential moment estimate. Also $U_v G_g-G_g$ for $|v|\le t$ is a packet $y_{f'}(v)$ with $f'_i=g_{i+1}-g_i$ by spin continuity. Here and below a support of $L+1$ sites is handled either by splitting into two pieces or by using length $2L$ and a fixed scalar factor. Backward-time packet norms equal forward-time norms by the integrated-current cocycle.

We use the standard [operator norm localization estimate](https://arxiv.org/abs/1004.2086). A packet at time $s\le a_0 L$ differs from its trace conditional expectation on its support enlarged by $\lfloor L/8\rfloor+2$ sites at each end by at most $C e^{-c L}$ in operator norm. Indeed the bound for each bond is at most $C(1+s)e^{v s-c' L/8}$ after time integration. Choose $a_0$ so that $v a_0<c'/16$. These estimates also hold with larger buffers. The projected packets are centered. All fixed tracial moments of $y_f(t)$ are bounded uniformly when $t\le a_0 L$. To verify this last assertion use instead an open interval enlarged by $C L$ at each end. Each $B_i^a(t)$ there is a difference of two magnetizations to the right, before and after time evolution, by continuity. The normalized weighted sum giving $y_f$ is thus the change of a spin sum on $O(L)$ sites with coefficients bounded by $1/\sqrt L$, since $\sum_i|f_i|\le1$. Its fixed tracial moments are bounded, and the operator norm error of the comparison is exponentially small. Thus it suffices throughout to treat $m<1$.

## 2. Eighth moments by space and time subdivision

First prove the weaker uniform bound
$$
 \|y_f(t)\|_8^8\le K m^2 .                                     \tag{3}
$$

Let $n$ be a sufficiently large integer with $n\le L^{2/3}$, put $r=\lceil L/n\rceil$, $s=t/n$, and split the support into at most $n$ consecutive blocks of length $r$, allowing zeros on the last block. Denote by $y_b$ the corresponding length-$r$ packets at time $s$ with weights $(L/r)f_i$ on block $b$, zero elsewhere. Then
$$
 y_f(t)=\sum_{q=0}^{n-1} U_{qs}\left[(r/L)^{3/2}\sum_b y_b\right],
 \qquad M(s)/r\le n m .
$$
Approximate the packets by their centered conditional expectations at the indicated buffers of order $r$. For all large $L$ the projected packets on the even blocks are independent commuting variables in product trace, and likewise on the odd blocks. For independent centered variables $X_b$ the bound
$$
 \mathbb E|\sum_b X_b|^8
 \le C\left(\sum_b\mathbb E|X_b|^8+
                 (\sum_b\mathbb E X_b^2)^4\right)
$$
follows by expanding, omitting terms with singleton indices, and interpolating the remaining moments between two and eight. In detail, with $S_p=\sum_b\mathbb E|X_b|^p$, a partition into $k$ blocks of sizes $a_i\ge2$ contributes at most $C\prod_i S_{a_i}\le C S_2^{(8k-8)/6} S_8^{(8-2k)/6}$ by Hölder, bounded by $C(S_2^4+S_8)$. Conditional expectation contracts both norms.

Use the triangle inequality between the two colors and over successive time intervals. Since $r\ge L^{1/3}$, the exponentially small localization errors times all polynomial factors are bounded by $C_P L^{-P}$ for any fixed $P$. Inserting the inductive bound (3) for each smaller packet gives

$$
 \|y_f(t)\|_8^8
 \le C n^8 n^{-12}\left[n K(nm)^2+
              \big(n(nm)^2\big)^4\right]+C_P L^{-P}
 \le C K n^{-1} m^2+C n^8 m^8+C_P L^{-P}.                    \tag{4}
$$

The constants here are independent of $n$. First **fix** $n$ large enough that $C/n<1/2$. The second and last terms are bounded by a fixed multiple of $m^2$ since $1/L\le m<1$. Increase $K$ to cover this multiple and the bounded base sizes. Induction gives (3), including $m\ge1$ by the earlier fixed-moment estimate.

Now apply (4) once more with $n=\lfloor m^{-2/3}\rfloor$. For $m$ bounded below the result is immediate by the fixed-moment estimate. Otherwise $n$ is large and at most $L^{2/3}$. Both principal terms are $O(m^{8/3})$, proving the middle bound in (2). Interpolating the second and eighth norms at exponent $9/2$ yields
$$
 \|y_f(t)\|_{9/2}\le C m^{41/81}.
 \tag{5}
$$
The gain above $1/2$ is useful for the noncommuting error.

## 3. The mixed moment

We prove the last bound in (2) by induction on $L$. Subdivide time and space as before, now with a fixed large integer $n$. By unitary invariance a time block in the product has the norm of $y_f(s)U_{-qs}(G_g^4)$. Replacing the last factor by $G_g^4$ costs at most $C m^{82/81}$ per time block. Indeed expand $A^4-B^4=\sum_{i=0}^3 A^i(A-B)B^{3-i}$ with $A=U_{-qs}G_g$, $B=G_g$. The two factors $y_f(s)$ and $A-B$ satisfy (5). Each of the other three factors has uniformly bounded tracial norm of order 54. Tracial Hölder applies in the given order since $2/(9/2)+3/54=1/2$. This proves the error bound, at most $Cm$.

It remains to control $y_b G_g^4$ in each spatial block. Let $G_{\rm near}$ be the sum defining $G_g$ with an extra scalar cutoff, equal to one on the packet's localization buffer, supported on an interval of at most $4r$ sites and changing at most $2/r$ in one step. Such a cutoff exists for all large $r$ by using linear ramps. Let $G_{\rm far}=G_g-G_{\rm near}$. Both spin sums commute with one another. The far sum is supported off the localized packet and has bounded eighth moment. Thus
$$
 \|y_b G_g^4\|_2
 \le C\|y_b G_{\rm near}^4\|_2+C n m+C_P L^{-P}.
 \tag{6}
$$
In fact $|G_g|^8\le 2^7(|G_{\rm near}|^8+|G_{\rm far}|^8)$ by scalar calculus, and taking the trace against $y_b^2$ preserves this order. For the far term replace $y_b$ by its localized projection and factor the trace. The remaining term uses $\|y_b\|_2\le nm$. No independence between $G_{\rm near}$ and $G_{\rm far}$ is required.

Both $y_b$ and $G_{\rm near}$ can now be written using length $4r$ and the original normalization. The former costs the fixed factor $4^{3/2}$, and the latter at most $C\sqrt{r/L}$ since the cutoff product has magnitude at most one and gradient at most $3/r$. Their supports may be different. Also $s\le a_0(4r)$ and $M(s)/(4r)\le nm$. If the induction constant for $\|y_f(t)G_g^4\|_2$ at smaller lengths is $K'$, this bounds the near term in (6) by $C K' n^{-2} n m$. Summing over at most $n$ time and $n$ space pieces, including the coefficient $(r/L)^{3/2}$ in the spatial split, gives
$$
 \|y_f(t) G_g^4\|_2
 \le C n^{-1/2}K' m+C_n m .
$$
Take $n$ sufficiently large to absorb the first term and ensure $4r<L$ for large $L$. The remaining constants, including those for bounded sizes and $m\ge1$, are covered by a fixed $K'$. This proves (2). The same proof applies to any fixed integer power greater than three. For the first power simply use $z^2\le1+z^8$ in the trace against $y_f^2$.

## 4. Return to the overlapping current and spin

For $t\le A l$ choose $L=\lceil C(1+A)l\rceil$ so $t\le a_0 L$. Use $f_i$ proportional to $w_i$ and $g_i$ proportional to $l(w_i+w_{i-1})$, with fixed rescalings depending on $A$. Then $Y$ is a constant times $\sqrt L y_f$, while $Z$ is a constant times $G_g/\sqrt L$. Thus $\|YZ\|_2\le C_A M(t)/l$. Indeed $w_i\le1/l$ and $|w_i-w_{i-1}|\le1/l^2$. The reversed product is its adjoint. Localize $F$ with a buffer of order $L$ at exponential cost, using the single-bond and single-spin estimates above. For a centered operator on an interval of length $r$ the fiber norm is at most $\sqrt{2r}$ times the ordinary tracial norm by disjoint independence and Cauchy–Schwarz. The product is centered by the spin rotations. Telescope successive enlargements, bounding each successive difference by the same square-root factor times an exponentially small operator error. This gives the second part of (1).

The new step is the gain in (5) and the high-power mixed estimate, which bypass a logarithmic cutoff for overlapping packets at comparable spatial and temporal scales. The use of $M(t)$ rather than an instantaneous norm is essential in the time subdivision argument. No estimate of (E) for unbounded $t/l$ is inferred.
