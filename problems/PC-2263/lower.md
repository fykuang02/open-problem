# A lower exponent for the spin response without a tail hypothesis

Work on the line at infinite temperature, with the volume limit first, and take $J=1$ in time units. Use the normalized trace $\omega$, $D=i[H,\cdot]$, $\alpha_t=e^{tD}$, $\chi=1/4$ and any fixed spin axis $a$. Set
$$
 C(x,t)=\omega(S_x^a\alpha_t S_0^a),\qquad
 f_t(x)=C(x,t)/\chi,\qquad
 \widehat f_t(k)=\sum_x e^{ikx} f_t(x).
$$
The following length uses the spin structure factor at all momenta,
$$
 B(t)=\sup_{0<|k|\le\pi}\frac{\sqrt{2\chi(1-\widehat f_t(k))}}{|1-e^{ik}|}.
$$
We prove
$$
 \boxed{\quad
 \limsup_{t\to\infty}\frac{\log(1+B(t))}{\log t}
                  \ \ge\ \frac{19-\sqrt{73}}{16}=0.653499\ldots .
 \quad}                                                          \tag{L1}
$$
This is unconditional for the stated infinite-temperature chain. In particular the same lower exponent holds for $(\sum_x x^2 |C(x,t)|)^{1/2}$. No positivity of the real-space kernel is used. The result excludes any smaller exponent in a single-scale ansatz controlling the second absolute moment. Without additional information it does not give a bound of this strength for the signed second moment alone, or for a width extracted just from the central peak.

The method uses a spatially smoothed Yangian operator, and estimates a telescoping time average by combining two bounds on its change. The short-time bound uses locality, and the other bound uses only spin fluctuations. A criterion on the collective change of ordered spin pairs that would suffice for the full exponent $2/3$ is stated at the end.

## 1. Current increments

Let $C_{ij}^a=(\mathbf S_i\times\mathbf S_j)^a$ for $i<j$, $j_i^a=C_{i,i+1}^a$, and $I_i^a(t)=\int_0^t\alpha_u j_i^a\,du$. Then $D S_i^a=j_{i-1}^a-j_i^a$. We use the normalized tracial norms $\|X\|_p=\omega(|X|^p)^{1/p}$. Spin superscripts are suppressed when a bound holds for each component. At fixed times the spin and integrated current correlation kernels are absolutely summable by finite-range locality and trace factorization. We use the usual Lieb–Robinson estimate, with error $C |E|\|X\|_\infty e^{v|t|-l}$ on truncating the dynamics of a local $X$ to the $l$-neighborhood of its support $E$. The same estimate with a further time factor applies to the integrated current. All comparisons can first be made in an open interval with its boundaries tending to infinity.

By spin continuity the Fourier transform of $\omega(I_0(t)I_x(t))$, times $|1-e^{ik}|^2$, is $2\chi(1-\widehat f_t(k))$. Indeed the left hand side is the transform of the covariance of the changes of the individual spins, which on expansion gives the right hand side by stationarity and reflection. It follows by spatial Parseval that for any finite scalar weights,
$$
       \left\|\sum_i b_i I_i(t)\right\|_2
               \le B(t)\|b\|_{\ell^2}.                            \tag{L2}
$$
The optimal constant is $B(t)$ by continuity of the Fourier transform and approximation by long plane waves. In particular $B(t)$ is finite. Conservation gives $\sum f_t=1$, so $1-\cos(kx)\le x^2(1-\cos k)$ gives $B(t)^2\le\sum_x x^2|C(x,t)|$. Conversely, for any weights $h$ the increment of $\sum_i h_i S_i$ has norm two at most $B(t)\|\nabla h\|_{\ell^2}$, where $\nabla h_i=h_{i+1}-h_i$. A time shift of any increment leaves its tracial norms unchanged.

For finite $p\ge2$,
$$
 \left\|\sum_i h_i S_i\right\|_p\le C_p\|h\|_{\ell^2},\qquad
 \|I_x(u)\|_p\le C_p\sqrt u\quad (u\ge1).                        \tag{L3}
$$
The first assertion follows from independent bounded centered variables for one spin component, using real and imaginary parts. For the second, evolve on an open interval extending $C_0 u$ sites to either side of the cut, with $C_0$ sufficiently large. The integrated current there is the change up to sign of the spin on half the interval, and hence has the claimed bound by tracial invariance and the first assertion. Locality controls the error in operator norm.

Argue by contradiction assuming $B(t)\le C t^\beta$ for all $t\ge1$, with
$$
             \tfrac12<\beta<\frac{19-\sqrt{73}}{16}.
$$
This suffices because bounded time intervals give bounded $B$ by (L2) and integration of spatially orthogonal currents at every fixed time. In what follows factors $R^\epsilon$ are allowed for any $\epsilon>0$, with constants depending on $\epsilon,\beta$ and the fixed smooth cutoffs.

## 2. An ordered spin area and its two bounds

Fix a real smooth cutoff $g$ supported in $[-2,2]$ and equal to one on $[-1,1]$. For a large dyadic integer $R$ put $g_i=g(i/R)$ and
$$
                       Q_R=\sum_{i<j} g_i g_j C_{ij}^a .
$$
Orthogonality gives $\|Q_R\|_2\le C R$. We prove for dyadic $u\ge1$ the two bounds
$$
 \|(\alpha_u-1)Q_R\|_2
 \ \le\ C_\epsilon R^\epsilon
 \begin{cases}
      u^\beta,&1\le u\le R,\\
      \min\{u R^{\beta-1},\ R^{2/3}u^{\beta/3}\},&u\ge R .
 \end{cases}                                                       \tag{L4}
$$
The important part of the first estimate is the gain over linear growth in time even though the ordered coefficient has a jump across the diagonal.

### 2.1. Integrating the derivative

The local spin-half identities on one Heisenberg bond give
$$
\begin{aligned}
 DQ_R={}&\tfrac12\sum_i g_i g_{i+1}(S_i^a-S_{i+1}^a)\\
 &+\sum_{i,y:\ y>i+1}(\nabla g_i)g_y(\mathbf j_i\times\mathbf S_y)^a
   -\sum_{i,y:\ y<i}(\nabla g_i)g_y(\mathbf j_i\times\mathbf S_y)^a .
\end{aligned}                                                       \tag{L5}
$$
Here $\nabla g_i=g_{i+1}-g_i$. For the internal bond use $i[\mathbf S_i\cdot\mathbf S_{i+1},C_{i,i+1}^a]=(S_i^a-S_{i+1}^a)/2$, and for a spectator outside the bond use the opposite changes of the two spins on that bond. In particular no unsuppressed term with three distinct spins remains. This cancellation is the Yangian input. The linear term has norm two at most $C/\sqrt R$ by summation by parts. Also $\|DQ_R\|_2\le C$ by orthogonality of three-site words with bounded multiplicity.

Decompose either ordered sum into dyadic rectangles $X\times Y$ of common side length $r$ in the two index variables. One may halve an enclosing dyadic square of side $O(R)$ repeatedly, keeping each fully admitted square at the first such level, discarding disjoint ones and subdividing partial squares down to unit sites. Each kept square is within $C r$ of the diagonal, since its parent was partial, with an adjustment of one site. Thus there are at most $C R/r$ at level $r$. For each fixed first interval $X$ there are boundedly many choices of $Y$. All terms have $y\notin\{i,i+1\}$. Work one pair of components at a time and absorb the sign. On such a rectangle write
$$
       J_X=\sum_{i\in X}\nabla g_i\,j_i,\qquad
       Z_Y=\sum_{y\in Y}g_y S_y,\qquad
       L_X(v)=\int_0^v\alpha_b J_X\,db.
$$
For $1\le v\le R$ we have
$$
\begin{aligned}
 \|L_X(v)\|_{2+\eta}
      &\le C_\epsilon R^\epsilon \frac{\sqrt r}{R}v^\beta,\\
 \|Z_Y\|_p&\le C_p\sqrt r,\qquad
 \|(\alpha_v-1)Z_Y\|_p\le C_p\sqrt{\min(r,v)} .
\end{aligned}                                                       \tag{L6}
$$
Choose $\eta>0$ sufficiently small in terms of $\epsilon$ and $p$ by $1/(2+\eta)+1/p=1/2$. The first bound follows by interpolating (L2) with $\|L_X(v)\|_\infty\le C v r/R$ since $r\le C R$. For the last estimate use (L3) and the fact that the weights $g_y{\bf1}_{y\in Y}$ have bounded total variation, as well as twice the static norm.

Consider $u\le R$ and integrate $\alpha_b(J_X Z_Y)$ from $0$ to $u$. First freeze $Z_Y$ at time zero and retain the exact integral of $J_X$. The resulting $L_X(u)Z_Y$ has norm two at most $C_\epsilon R^\epsilon u^\beta r/R$. Thus the frozen contributions sum to $C_\epsilon R^\epsilon u^\beta$ at a single spatial scale. To estimate the error, refine the freezing time on dyadic subintervals, always using the left endpoint. Replacing one interval of length $2v$ by its halves adds a common time translate of
$$
                (\alpha_v L_X(v))\big[(\alpha_v-1) Z_Y\big].
$$
We need only refine to unit intervals. For the error within a unit interval, sum all rectangles first in the integrand as follows. For $0\le b\le1$ the difference is a sum of terms $\alpha_b J_X [\alpha_b Z_Y-Z_Y]$. At each level the following same estimate applies with $v=1$ and integration in $b$ over $[0,1]$, using $\|\alpha_b J_X\|_{2+\eta}\le C_\epsilon R^\epsilon\sqrt r/R$ by interpolation of orthogonality with the elementary sup bound. The increment of $Z_Y$ then costs at most $C_p$ by continuity and the bounded cut current.

Every refinement product is centered. The paired components of $J_X,Z_Y$ have distinct spin axes, and the tracial state and evolution are rotation invariant. Its norm two by (L6) is at most
$$
        C_\epsilon R^\epsilon v^\beta \sqrt{r\min(r,v)}/R .
$$
At one time interval, summing over the spatial rectangles improves the triangle bound by locality. Truncate each rectangle's dynamics to its enclosing interval enlarged by $C_1(v+\log R)$ on both sides, before making any common outer time translation. The total error is $O(R^{-10})$ with large enough $C_1$ by the locality bound, since the number, times and sup norms of all terms are polynomial in $R$. The truncations preserve rotations. Disjoint truncated supports therefore give zero inner product by the product trace. Each rectangle overlaps at most $C(1+(v+\log R)/r)$ others at that level. Cauchy–Schwarz or summing the overlaps gives a norm bound for the level of
$$
 C_\epsilon R^\epsilon v^\beta
     \frac{\sqrt{r\min(r,v)}}R
        \sqrt{\frac Rr\left(1+\frac{v+\log R}{r}\right)}
       \ \le\ C_\epsilon R^{2\epsilon} v^\beta\sqrt{v/R}
$$
up to the negligible error. Now sum over $O(u/v)$ time intervals, including $O(u)$ at unit length. The dyadic sum of $u v^{\beta-1/2}/\sqrt R$ for $1\le v\le u$ is bounded by $C_\beta u^{\beta+1/2}/\sqrt R\le C_\beta u^\beta$. There are $O(1+\log R)$ spatial levels. The linear term in (L5) costs $O(u/\sqrt R)$, also sufficient. Renaming the arbitrary loss proves the first line of (L4). Subdividing longer times into intervals of length $R$ gives the $uR^{\beta-1}$ estimate.

### 2.2. A smooth separation cutoff

For $u\ge R$ set $w=u^\beta$. If $w\ge R$ the static bound suffices. Otherwise take $r_0=(R w^2)^{1/3}$ and a smooth cutoff $\psi$ that vanishes for $z\le1$ and equals one for $z\ge2$. In $Q_R$ multiply by $\psi((j-i)/r_0)$. The discarded part has norm two at most $C\sqrt{Rr_0}$ by orthogonality, and the same holds for its change. Split the retained weight into a telescoping sum of $\psi((j-i)/r)-\psi((j-i)/(2r))$ at $r=2^m r_0$ up to $O(R)$. These terms have $r\le j-i\le4r$.

At one such scale split the first index with a smooth partition of unity of mesh $r$. There are $O(R/r)$ relevant translates. Each resulting two-variable coefficient is a summable combination of products $h_i k_j$ with both factors supported on intervals of length $O(r)$ and with the bounds
$$
 \|h\|_{\ell^\infty}\le C,\qquad \|\nabla h\|_{\ell^2}\le C/\sqrt r
$$
and the same for $k$. Here these bounds and summability are uniform. To see this use coordinates $(i/r-m,j/r-m)$ in the translate centered at $mr$. After multiplication by the partition function, the sampled weight comes from a uniformly smooth function on a fixed bounded square, vanishing near its boundary. Fourier-expand there, multiplying each separated factor by a fixed smooth cutoff equal to one on the support. For each mode divide the factors by one plus the absolute value of the corresponding mode index and absorb these factors into the rapidly decreasing coefficients. The difference estimate follows by the mean value theorem. The product sum may be taken over all ordered index values without a further restriction $i<j$ because the weight vanishes on the forbidden set. Fourier cancellation restores that zero, including coincident sites.

For the two linear spin sums $X,Y$ with these weights, (L2) gives $\|(\alpha_u-1)X\|_2\le C w/\sqrt r$, and similarly for $Y$. Interpolation with the elementary bound $Cr$ gives the corresponding $2+\eta$ estimate with loss $C_\epsilon R^\epsilon$ since $w\ge1$. By (L3), tracial Hölder and the product difference formula,
$$
                     \|(\alpha_u-1)(XY)\|_2\le C_\epsilon R^\epsilon w .
$$
Summing translates and dyadic scales costs at most $C_\epsilon R^\epsilon Rw/r_0$. Balancing with the discarded norm proves the remaining part of (L4).

## 3. Telescoping in time

Fix a smooth nonnegative $h$ supported in $(-1/2,1/2)$ with integral one and let
$$
   j_h=R^{-1}\sum_i h(i/R) j_i^a,\qquad
   I_h(u)=\int_0^u\alpha_s j_h\,ds,\qquad
   G_R(u)=u^{-1}\langle I_h(u),Q_R\rangle .
$$
Here $\langle X,Y\rangle=\omega(X^\dagger Y)$. Orthogonality gives $\langle j_h,Q_R\rangle\to1/8$ as $R\to\infty$. Since $\|j_h\|_2\le C/\sqrt R$ and $\|DQ_R\|_2\le C$, also $G_R(1)\to1/8$. For each fixed $R$, $G_R(u)\to0$ as $u\to\infty$ by (L2) and the assumed exponent. But $I_h(2u)=I_h(u)+\alpha_u I_h(u)$ gives
$$
 |G_R(2u)-G_R(u)|
 \le C\,\frac{u^{\beta-1}}{\sqrt R}\|(\alpha_u-1)Q_R\|_2 .
                                                                    \tag{L7}
$$
The dyadic sum from $1$ through $R$ is $O_\epsilon(R^{2\beta-3/2+\epsilon})$ by (L4). Above $R$, the two estimates give
$$
 C_\epsilon R^\epsilon
           \min\{u^\beta R^{\beta-3/2},\
                            u^{4\beta/3-1}R^{1/6}\}.
$$
The first entry increases and the second decreases as powers of $u$. Their intersection occurs at $u=R^q$ with $q=(5-3\beta)/(3-\beta)>1$. The dyadic sum above $R$ is therefore
$$
 O_\epsilon\big(R^{1/6+q(4\beta/3-1)+\epsilon}\big).
$$
The exponent without $\epsilon$ is $( -8\beta^2+19\beta-9 )/[2(3-\beta)]$, negative in the assumed range. Choosing $\epsilon$ sufficiently small forces both sums to zero, contradicting $G_R(1)\to1/8$. This proves (L1).

## 4. A collective pair test for the missing exponent

An improvement would follow if the separated products from Section 2.2 had no coherent enhancement upon summing many translates. Here is a precise sufficient four-spin test. At scale $1\le r\le 4R$ let
$$
 T_{R,r}=\sum_{i<j} g_i g_j
    [\psi((j-i)/r)-\psi((j-i)/(2r))] C_{ij}^a .
$$
For any hypothesized exponent $1/2<\beta<2/3$ with $B(u)=O(u^\beta)$ consider the estimate
$$
 \|(\alpha_u-1) T_{R,r}\|_2
        \le C_\epsilon R^\epsilon \sqrt{R/r}\, u^\beta,
 \qquad R\le u,\quad u^\beta\le r\le4R .                         \tag{L8}
$$
It suffices to test dyadic $R,u$ and $r=2^m u^\beta$ for integers $m\ge0$, and to allow every fixed positive loss $\epsilon$. The norm squared is determined by the static variance and a sum of two-time correlations of two ordered pairs. It is an off-diagonal test in the sense that both pairs have separation at least $r$. Neither a three-point tail nor a pointwise contact estimate is assumed.

Under (L8) one may use $r_0=u^\beta$ in Section 2.2. The sum and the discarded norm then give $C_\epsilon R^\epsilon\sqrt{R u^\beta}$ for the change of $Q_R$ when $u\ge R$. The static bound suffices if $u^\beta>R$. Thus the large-time dyadic series in (L7) is bounded by $C_\epsilon R^{3\beta/2-1+\epsilon}$, impossible for $\beta<2/3$. In particular, if the response has a single-scale power law controlling $B$, then any exponent strictly below $2/3$ requires a polynomial enhancement of at least some of these four-spin sums over (L8). This last improvement is conditional. Equation (L1) uses no assumption about these sums.

## 5. A direct lower bound on the cut variance

The same scheme also gives an unconditional bound on a different observable,
$$
 \boxed{\quad V(t)=\|I_0^a(t)\|_2^2,\qquad
 \limsup_{t\to\infty}\frac{\log(1+V(t))}{\log t}
           \ge\frac{5-\sqrt{13}}3=0.464816\ldots .\quad}          \tag{L9}
$$
This exponent is for the **variance** of spin transfer itself. It exceeds $(5-\sqrt{17})/2=0.438447\ldots$. The key improvement over using only an estimate of the response in a momentum window of width $1/t$ is a second estimate on the ordered-pair operator for times longer than the spatial window.

To prove (L9), assume instead that $V(u)\le C u^\gamma$ for $u\ge1$ with $0<\gamma<(5-\sqrt{13})/3$. First
$$
            B(u)\le C u^{(1+\gamma)/2}.                          \tag{L10}
$$
Indeed $\left|\omega(I_0(u) I_x(u))\right|\le V(u)$ by Cauchy–Schwarz, and the sum of absolute covariances outside $|x|\le C_0 u$ is exponentially small by truncating each operator to radius $|x|/3$, using the bounded initial current and choosing $C_0$ sufficiently large. The Fourier identity of Section 1 then gives (L10). Combining (L1) with (L10) alone would give only the exponent $(11-\sqrt{73})/8=0.30699\ldots$ for $V$.

In Section 2.1 the proof of the derivative bound needs only $\beta>1/2$. Using $\beta=(1+\gamma)/2$ thus gives
$$
 \|(\alpha_u-1)Q_R\|_2\le C_\epsilon R^\epsilon
 \begin{cases}
 u^{(1+\gamma)/2}, &1\le u\le R,\\
 u R^{(\gamma-1)/2}, &u\ge R.
 \end{cases}
$$
For the separation estimate at $u\ge R$ there is a better use of the variance assumption. The linear sums $X$ of Section 2.2 have weights of bounded total variation, since their supports have size $O(r)$ and their gradients have $\ell^2$ norm $O(r^{-1/2})$. Hence
$$
         \|(\alpha_u-1)X\|_2\le C\sqrt{V(u)}\le C u^{\gamma/2}
$$
by summation by parts and the triangle inequality. The same interpolation and Hölder step bounds the change of one product by $C_\epsilon R^\epsilon u^{\gamma/2}\sqrt r$. When $u^\gamma\le R$, choose $r_0=\sqrt{R u^\gamma}$. The sum over translates and dyadic scales is then bounded by $C_\epsilon R^\epsilon R u^{\gamma/2}/\sqrt{r_0}$ and the discarded part by $C\sqrt{R r_0}$. Both give
$$
            \|(\alpha_u-1)Q_R\|_2
                      \le C_\epsilon R^\epsilon R^{3/4}u^{\gamma/4}.
$$
This still holds if $u^\gamma>R$ by the static estimate.

Finally $\|I_h(u)\|_2\le C u^{\gamma/2}$ directly by the triangle inequality, while (L10) and (L2) give $C u^{(1+\gamma)/2}/\sqrt R$. Thus $G_R(u)\to0$ at fixed $R$ and the dyadic sum of its absolute changes through $R$ is $O_\epsilon(R^{\gamma-1/2+\epsilon})$ using the latter estimate. For $u\ge R$ the former estimate bounds each dyadic change by
$$
 C_\epsilon R^\epsilon \min\{u^{\gamma/2}R^{(\gamma-1)/2},
                                 R^{3/4}u^{3\gamma/4-1}\}.
$$
The intersection is at $u=R^{(5-2\gamma)/(4-\gamma)}$. Summing as in Section 3 gives the power of $R$
$$
 \frac34+\frac{5-2\gamma}{4-\gamma}
                  \left(\frac{3\gamma}4-1\right)+\epsilon
        =\frac{-3\gamma^2+10\gamma-4}{2(4-\gamma)}+\epsilon .
$$
For small enough $\epsilon$ both sums vanish in the limit, again contradicting $G_R(1)\to1/8$. This proves (L9).

## 6. Localization of the large values in time

The estimates give a bound in **every sufficiently large power window**, even without a growth hypothesis at other times. Write $b=(19-\sqrt{73})/16$, $d=(5-\sqrt{13})/3$. For every large dyadic $R$ the following two statements hold, possibly at different dyadic times:
$$
 \begin{aligned}
 &B(t)\ge c\,t^b/(\log t)^2
    &&\text{for some } R^{2b-1}\le t\le R^{1/(2-2b)},\\
 &V(t)\ge c\,t^d/(\log t)^4
    &&\text{for some } R^{d}\le t\le R^{2/(2-d)} .
 \end{aligned}                                                   \tag{L11}
$$
All constants here are independent of $R$.

To check this fix one line. Use $\beta=b$ in the first and $\beta=(1+d)/2$ in the second, and put $a=2\beta-1<1/2$. Suppose the asserted lower bound fails throughout the indicated dyadic window, writing the prefactor as $\rho$ or $\rho^2$ respectively for a small constant $0<\rho\le1$. In the window we have $B(v)\le C v^\beta$ by assumption or (L10). At earlier dyadic times use $B(v)\le Cv$. Stop (L7) at the largest dyadic $U$ in the window. The endpoint $|G_R(U)|$ tends to zero, by the bound $C\sqrt R B(U)/U$ in the first case and $CR\sqrt{V(U)}/U$ in the second, retaining the inverse logarithms.

In Section 2.1 take $p=\max(8,\log R)$ and $2+\eta=2p/(p-2)$. In (L3) one has $C_p\le C\sqrt p$ by the bounded independent spin exponential moment and the same box approximation. The interpolation factors in (L6) now cost a bounded constant relative to the stated polynomial majorants, since the ratio of the elementary infinity bound to those majorants grows at most polynomially in $R$. Use $v$ instead of $v^\beta$ below $R^a$. Thus the product estimate costs $O(\sqrt{\log R})$, the spatial overlap costs at most one more $O(\sqrt{\log R})$ beyond the displayed power, and summing spatial scales costs $O(\log R)$. The time sum in the refinement estimate through any $R^a\le u\le R$ is bounded, apart from these losses, by
$$
 C\frac{u}{\sqrt R}\big(R^{a/2}+u^{\beta-1/2}\big)
       \le C u^\beta .
$$
Here the first term uses $a=2\beta-1$ and $u\le R$. The frozen piece uses the bound at $u$ itself. This proves (L4) on that interval with loss $C(\log R)^2$, and subdivision gives the corresponding linear estimate for $R\le u\le U$. Section 2.2 and its cut version require only the bounds at $u$ and have at most this loss too, using the same interpolation. All majorants used here omit the small factor $\rho$.

In (L7) the contribution below $R^a$ is $O(R^{a-1/2})$ by $\|DQ_R\|_2\le C$ and $B(u)\le Cu$. From there through $R$ the exponent $2\beta-3/2$ remains strictly negative, absorbing the logarithms. Above $R$ retain the factor $C\rho/(\log R)^2$ on the current increment alone, using the appropriate window hypothesis in (L2) or the direct triangle estimate for the cut. It cancels the losses on the ordered charge. In either intersection calculation in Sections 3 and 5 the maximum power of $R$ is now exactly zero. Both geometric ratios are bounded away from one. Thus the sum is at most $C\rho+o(1)$, contradicting the initial pairing for sufficiently small fixed $\rho$. This proves (L11).
