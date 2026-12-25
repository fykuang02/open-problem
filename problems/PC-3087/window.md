# A lower bound at a single cut

This argument concerns an actual transfer variance, without inferring the size of a first moment from the size of a signed second moment. We use the product trace, densities and unit hopping of [the upper bound](upper.md). Write
$$
       A_U(t)=\omega(I_0(t)^2),\qquad
       I_x(t)=\int_0^t\alpha_s j_x^3\,ds,\qquad
       B(t)=\sup_{s\in[0,t]}\sqrt{A_U(s)} .
$$
Thus $A_U$ is the variance of either half-chain transfer by [the measurement identity](transfer.md). At every fixed finite $U$, for all $t\ge2$ and some $c_U>0$,
$$
 \begin{aligned}
 \frac1t\int_0^t A_U(s)\,ds&\asymp B(t)^2
          \ \ge\ c_U\,t^{2/5}/\log^{6/5}(2+t),\\
 \limsup_{t\to\infty}\frac{\log B(t)^2}{\log t}
        &\ge \frac{5-\sqrt{17}}2 .
 \end{aligned}                                                     \tag{W1}
$$
These improve the direct lower estimates from (T3). The power on the second line is about $0.438$. The bounds are still compatible with diffusive transfer variance of order $\sqrt t$. They do not prove superdiffusion at the cut. The comparison on the first line follows as in (L8) applied to the spectral measure of the **local** current in the full tracial Hilbert space. Its mass is $1/4$ and $B(1)>0$.

## 1. An interval charge

Write $\mathbf I$ for all three current integrals. For integers $l<r$ put
$$
 Q_{lr}=\sum_{x=l}^{r-1} j_x^3
       +U\sum_{l\le i<j\le r}(\mathbf S_i\times\mathbf S_j)^3 .
$$
Equations (U4) and spin continuity give
$$
 D Q_{lr}= K_{r-1}^3-K_{l-1}^3
   + U\left[\mathbf j_{l-1}\times\sum_{n=l+1}^r\mathbf S_n
      -\left(\sum_{n=l}^{r-1}\mathbf S_n\right)\times\mathbf j_r\right]^3 .
                                                                    \tag{W2}
$$
Every internal bond cancels its interaction term, with the excluded sites in the boundary sums coming from the strict order. For large integer $R$ average this operator $Q_{lr}$ over independent uniform choices $-3R\le l\le-2R$ and $2R\le r\le3R$. Call the result $Q$. Choose $T=\delta R$ with a sufficiently small absolute $\delta>0$, and set
$$
                 P=T^{-1}\int_0^T\alpha_s Q\,ds .
$$
Then for sufficiently large $R$ at fixed $U$,
$$
        \|P\|_2\le C_U R,\qquad
        |\omega(j_0^3 P)|\ge1/8.                                  \tag{W3}
$$
Here $\|\cdot\|_p$ is the tracial Schatten norm. The norm bound follows by orthogonality of the distinct supports in each interval charge. Initially the pairing is $1/4$. For $0\le s\le T$ the pairing with $\alpha_s DQ$ is exponentially small by (W2) and (L5). Indeed truncate each evolved factor about its original center at radius $R/8$. Every single boundary term misses the initial current. In each product the boundary factor misses it, and the other factor cannot simultaneously meet that boundary factor and the current. One centered factor is isolated. Summing the exponentially small errors and integrating proves (W3).

## 2. Tracial estimates and averaging over boundaries

We claim
$$
             \|D P\|_2\le
       C_U R^{-1/2}\big[1+B(R)\log^{3/2}(2+R)\big].                \tag{W4}
$$
The average of the $K$ terms in (W2) already has norm $O(R^{-1/2})$ by finite range and centering, also after unitary evolution. We need cancellation on integrating each boundary product. We prove the assertion for the left boundary. The right one changes only the order of factors and the endpoints.

For every $u\ge1$ and any component,
$$
         \|I_x(u)\|_4^2
             \le C_U\sqrt{u\log(2+u)}\, B(u).
                                                                    \tag{W5}
$$
To see this, evolve in an open interval of radius $\lceil C_0 u\rceil$ about the bond, so the error is exponentially small in operator norm by (L5). The integral there is the change of spin in half of that interval up to sign. Each of the two terms has $p$-norm at most $C\sqrt{pu}$ for $p\ge2$ by tracial invariance and the independent bounded centered spins in a static sum. The latter estimate follows by bounding their moment generating function by $\exp(Cu z^2)$ for real $z$, then integrating the Gaussian tail. Thus the infinite-volume integral has the same norm bound. Interpolate between its $2$-norm and its $p$-norm at $p=8+4\log(2+u)$. After squaring the interpolated fourth norm one obtains $B(u)^{1-2/(p-2)} (C\sqrt{pu})^{1+2/(p-2)}$. Since $B(u)\ge B(1)>0$, this proves (W5). The analogous estimate
$$
     \|I_x(T) S\|_2\le C_U B(R)\sqrt{R\log(2+R)}                   \tag{W6}
$$
holds for a static sum $S$ of a spin component over at most $6R+1$ sites, in either order. Use Hölder with $p=8+4\log(2+R)$ for $S$ and interpolate the norm of $I$ at $2p/(p-2)$ between its $2$-norm and its operator norm $O(R)$. The interpolation raises $O(R)/B(R)$ to the power $2/p$, which is bounded at fixed $U$.

For $1\le u\le T$ consider
$$
       Z_{lr}(u)=\left[\alpha_u\mathbf I_{l-1}(u)
                  \times(\mathbf I_l(u)-\mathbf I_r(u))\right]^3.
$$
The average over the two boundaries satisfies
$$
       \|\mathbb E_{lr} Z_{lr}(u)\|_2
           \le C_U\sqrt{u/R}\sqrt{u\log(2+u)}\, B(u).
                                                                    \tag{W7}
$$
For $0<u<1$ the bound is $C u^2/\sqrt R$. Here the gain comes from averaging positions, not from time decorrelation. For details first truncate each factor to radius $m_0=\lceil C_1(1+u)\rceil$ about its bond, preserving spin rotations. For the late integral use the same open evolution from time $u$ to $2u$ of its initial bond density. Errors in operator norm are at most $Cu e^{-c m_0}$ for sufficiently large $C_1$. Each product is centered by spin symmetry. The norm of a single product is bounded by (W5) and Hölder, or by $C u^2$ at short times. These bounds persist after truncation. Two products for independent choices of the boundaries have zero pairing if their support unions miss one another. The probability of an intersection is at most $C(1+m_0)/R$ by a union bound on pairs of boundary positions. This gives (W7) for the initial truncation. Telescope consecutive cutoff radii $m\ge m_0$ to restore the full observable. For each difference use the same intersection estimate at radius $m+1$ and the individual norm bound $C u^2 e^{-cm}$. Summing these contributions proves (W7), including the short-time assertion.

## 3. Dyadic integration in time

To integrate the left product in (W2) use left-endpoint sums on dyadic partitions of $[0,T]$, integrating the current factor exactly over each interval and freezing the spin sum at the left endpoint. The sums converge in norm by continuity. The one-interval sum costs at most the bound (W6). When an interval of length $2u$ is bisected, the difference equals $Z_{lr}(u)$ evolved to the start of the interval, by spin continuity. Thus the averaged change at that refinement level after division by $T$ costs at most $\|\mathbb E_{lr} Z_{lr}(u)\|_2/(2u)$. For the right boundary, the bisected spin increment is $\mathbf I_{l-1}(u)-\mathbf I_{r-1}(u)$ and the late current is at $r$. The identical intersection bound applies. There are $O(\log(2+R))$ levels with $u\ge1$ and a summable geometric tail from the smaller levels. Equations (W6)–(W7) now give (W4).

Finally integrate $\omega(\alpha_s j_0^3\,\alpha_s P)$ from zero to $t$ and integrate by parts on the current as in (L9), this time without a sum over translations. Equations (W3)–(W4) imply
$$
  1\le C_U\left[
           B(t)R/t+
       B(t) B(R) R^{-1/2}\log^{3/2}(2+R)\right].                   \tag{W8}
$$
Here we used $B(R)\ge B(1)>0$. For large $t$ take $R$ the nearest integer to $t^{4/5}\log^{3/5}(2+t)$, use monotonicity and solve the quadratic inequality, proving the first line of (W1). If $B(t)^2\le C t^\alpha$ for large times, $0<\alpha<1$, choose $R$ of order $t^{2/(3-\alpha)}$ in (W8). Necessarily $\alpha/2\ge (1-\alpha)/(3-\alpha)$ since the powers otherwise beat all logarithms. This proves the second line.

## 4. Uniform bound through the weak-interaction scale

For $t\ge1$ and $|U|\le1$ there is an absolute $c>0$ such that
$$
   \frac1t\int_0^t A_U(s)\,ds\ \asymp\ B(t)^2
        \ \ge\ \frac{c\,t}{(1+U^2t)^{3/5}
                                \log^{6/5}(2+U^2t)} .             \tag{W9}
$$
The comparison constants are absolute by the local spectral argument of Section 1. In particular the variance stays of linear order on this time average throughout each bounded $U^2t$ window. The upper linear bound follows from the subgaussian estimate in the proof of (W5) at $p=2$.

Write $b=B(t)$ and use only $R\le t$. We have $b\ge c_0>0$ uniformly here. Indeed $\|j_0^3\|_2=1/2$ and $\|D j_0^3\|_2\le C$ for $|U|\le1$ by (U4), giving $\|I_0(u)\|_2\ge u/2-Cu^2$ at small $u$. The locality and static moment estimates of Sections 1–2 have absolute constants in this range. In (W3) one can retain $\|P\|_2\le C(\sqrt R+|U|R)$ by estimating the two summands of $Q_{lr}$ separately. The overlap lower bound holds for every $R$ larger than an absolute constant.

For $1\le u\le R$ refine (W5) to
$$
        \|I_x(u)\|_4^2
             \le C\min\{u,\ b\sqrt{u\log(2+u/b^2)}\}.
$$
The first estimate uses the fourth norm of a static sum as before. For the second use $p=8+4\log(2+u/b^2)$ in the interpolation in (W5) and bound the second norm by $b$. The extra factor $(C\sqrt{pu}/b)^{2/(p-2)}$ is uniformly bounded. For (W6) the corresponding bound is $C b\sqrt{R\log(2+R/b^2)}$. Indeed take $p=8+4\log(2+R/b^2)$, use Hölder with exponents $p,2p/(p-2)$ and interpolate the latter norm of $I$ between $b$ and the $p$-norm bound $C\sqrt{pR}$, with exponent $2/(p-2)$ on this last bound. This avoids an operator-norm loss in the ratio inside the logarithm.

The intersection and shell argument in (W7) therefore bounds the contribution of each level $u\ge1$, after division by $2u$, by
$$
       C R^{-1/2}\min\{\sqrt u,\ b\sqrt{\log(2+u/b^2)}\}.
$$
The exponentially small shell errors are absorbed because $b\ge c_0$. Summing the first bound for $u\le b^2$ gives $Cb/\sqrt R$ by a geometric sum. For $u>b^2$ at most $C\log(2+R/b^2)$ levels occur. The short levels $u<1$ cost $C/\sqrt R$ in total. Keeping the factor $|U|$ on the boundary products in (W2) gives
$$
       \|DP\|_2\le \frac C{\sqrt R}
                       \left[1+|U| b\log^{3/2}(2+R/b^2)\right].
$$
The integration by parts leading to (W8) now yields
$$
     1\le C b\left[
           \frac{\sqrt R+|U|R}{t}
             +\frac{1+|U|b\log^{3/2}(2+t/b^2)}{\sqrt R}\right].
$$

Put $X=1+U^2t$, $L=\log(1+X)$ and take $R$ comparable to $tX^{-1/5}L^{3/5}$, rounding to an integer. A fixed sufficiently small prefactor makes $R\le t$ since $X^{-1/5}L^{3/5}$ is bounded on $X\ge1$. For large $t$ the lower threshold on $R$ holds uniformly since $X\le1+t$. Write $b=y\sqrt t X^{-3/10}L^{-3/5}$. If $0<y\le1$, then
$$
       \log(2+t/b^2)=\log(2+y^{-2}X^{3/5}L^{6/5})
                       \le C L(1+|\log y|).
$$
Substitution and $|U|\sqrt t\le\sqrt X$ give
$$
           1\le C'\big[y+y^2(1+|\log y|)^{3/2}\big].
$$
Thus $y$ is bounded below by an absolute positive constant. For bounded $t\ge1$ use $b\ge c_0$. This proves (W9).

## 5. Single times at weak coupling

For $|U|\le1$ and $t\ge1$ we have
$$
                 A_U(t)\ge c t/(1+U^2t).                           \tag{W10}
$$
Indeed choose $R=\lceil C_0(1+t)\rceil$ in (W3) with $C_0$ large. Its locality argument gives $\Re\omega((\alpha_s j_0^3)Q)\ge1/8$ for every $0\le s\le t$ by evolving $Q$ backwards in time. Integrate, apply Cauchy–Schwarz, and use $\|Q\|_2\le C(\sqrt R+|U|R)$. Thus in the joint limit of small coupling and large time, $A_U(t)/t\to0$ holds exactly when $U^2t\to\infty$, by [the uniform momentum estimate (D4)](crossover.md).
