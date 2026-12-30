# A four-site disagreement bound on the thermal derivative

**Working theorem.** Keep the notation and input (2) of [proof.md](proof.md), including $a=\log(P/U)/2$, $b=18514547$, and write $H=2865200$ to distinguish the intercept from a field. We prove
$$
 \beta_c>a+\frac{1}{6c}+\frac{\alpha}{2(6c)^2},\qquad c=4383300,\quad\alpha=57/20,
$$
which gives the conditional floor $0.218910094901229630680$. This argument replaces the last step of that note. It uses no critical measurements. The verifier [endpoint.py](endpoint.py) has exact integer operations and a separate check of all auxiliary geometric constants.

## 1. Finite-volume argument

Work on the periodic simple cubic lattice of even side $n\ge14$, bond coupling $K\ge a$, and uniform field $h$. Choose a face $i,j,l,k$ in cyclic order. Write $g_h,d_h,q_h$ for the pair means on an edge, on a diagonal, and the four-spin mean on the face. Write $m_h,T_h$ for the one-spin and three-spin means on that face. Drop the subscripts at zero field. Write $\chi=\partial_h m_h|_0$ and
$$
 (m_h,T_h)=(1,t)\chi h+O(h^3),\qquad
 (g_h,d_h,q_h)=(g,d,q)+(A,B,C)\chi^2 h^2+O(h^4).
$$
GKS gives nonnegative pair and four-spin means. Reflection positivity across the middle of two opposite edges gives $d\le g$. Indeed split along the bond plane and the opposite parallel plane. Each crossing edge has factor $\cosh K(1+\sigma_x\sigma_{\theta x}\tanh K)$. Expanding their product gives an inner product, with Cauchy–Schwarz for the two spins on the same half. This works unchanged after reducing all four face bonds to $K-a$, since the reflection is preserved and all coupling strengths remain nonnegative. Also $q\le d$, since conditioning on $i=+,l=-$ leaves $j,k$ with zero means by symmetry, nonnegative covariance by FKG and conditional pair mean $(d-q)/(1-d)$.

Draw two independent copies. For their disagreement set $D$ the weights are proportional to
$$
 Z_D(2K,0)\,Z_{D^c}(2K,2h),
$$
with partition functions on induced vertex sets. They are log-supermodular. To check this, pad unused sites by independent uniform spins and pass to partition functions normalized by the independent spin count. Adding a site turns on its field and the bonds to the currently present vertices. In a larger set the same increment of log partition function is larger by GKS applied along the interpolation, with additional bonds bringing nonnegative increments. Complementation preserves log-supermodularity. Fix any membership conditions on the face. The resulting conditional law of $D$ still has the FKG property.

Require $i,j\in D$. The conditional mean of $\sigma_i\sigma_j$ in the first copy given $D$ is the increasing function $X(D)=\langle\sigma_i\sigma_j\rangle_{D,2K,0}$. The derivative of the log weight in $h$ is twice the sum of the complement magnetizations, decreasing in $D$ for $h\ge0$ by GKS. Thus the conditional average of $X$ is nonincreasing in $h\ge0$, with or without additional fixed memberships of $k,l$. Its quadratic coefficient is nonpositive by evenness. With just $i,j$ fixed the average is $2(g_h-m_h^2)/(1+g_h^2-2m_h^2)$, giving $A\le(1-g)/(1+g)$.

## 2. Elimination on the full square

Fix the memberships of $k,l$. Give them signs $u,v$ equal to $-1$ for disagreement and $+1$ for agreement. In the following two formulas only, all moments are at field $h$. Put $s=u+v$, $z=uv$. The conditional average of $X$ is twice the ratio of
$$
 g(1-sd+zq)-m^2+s\,mT-zT^2
$$
to
$$
 1+g^2(1+z-s)-sd^2+zq^2+(s-2)m^2+(s-2z)T^2 .
$$
These expressions follow by expanding the four relative-sign indicators. For a subset $I$ selected in the expansion, the denominator summand is the signed square of the moment of $I$, and the numerator before extraction of the factor two uses the moments of $I$ and $I\triangle\{i,j\}$.

Return to zero-field notation. Put
$$
 p=1+2d+q,\quad m_*=1-2d+q,\quad
 L=1+4g^2+2d^2+q^2,\quad J=1-2d^2+q^2 .
$$
The three nonpositive quadratic coefficients for $(-,-)$, $(+,+)$ and mixed assignments give
$$
\begin{aligned}
 p(L-8g^2) A+2g(L-2dp)B+g(L-2qp)C
 &\le L(1+t)^2-4gp(1+t^2),\\
 m_*J A-2g(J-2dm_*)B+g(J-2qm_*)C
 &\le J(1-t)^2,\\
 (1-q^2) A-g(1-q)C &\le (1+q-2g)(1-t^2).
\end{aligned}
$$

There is a fourth inequality. Given disagreement at all four sites, consider the conditional expectation of the four-spin product itself. Its value on fixed $D$ is increasing in $D$ by GKS just as for the edge. Its conditional mean is
$$
 \frac{2(q_h+2g_h^2+d_h^2-4m_h T_h)}
 {1+4g_h^2+2d_h^2+q_h^2-4m_h^2-4T_h^2}.
$$
In this case a subset of the face in the indicator expansion is paired with its complement. Writing $W=q+2g^2+d^2$ gives the additional inequality
$$
 4g(1-q)^2 A+2d(1-q)^2 B+(1-q)(1+q+4g^2+2d^2)C
 \le 4L t-4W(1+t^2),
$$
since $L-2W=(1-q)^2$ and $L-2qW=(1-q)(1+q+4g^2+2d^2)$.

For $g\ge9/20$ the earlier two-site bound suffices for $(H+bg)A\le c$. The upper function $(H+bg)(1-g)/(1+g)$ decreases on that range and is below $c$ at its left endpoint. Else $0\le q\le d\le g<9/20$. Then $m_*>0$ and both $2gp/L$ and $2gm_*/J$ are strictly less than one as conditional correlations in finite positive spin laws. Hence $f=L-2dp$, $j=J-2dm_*$, $L-2qp$, $J-2qm_*$ are positive. Multiply the four rows, in order, by
$$
\begin{aligned}
 a_1&=5j(1-q),\\
 a_2&=5f(1-q)+2d(1-q)^2,\\
 a_3&=5[j(L-2qp)+f(J-2qm_*)]+2[d(1-q)(J-2qm_*)+j(1+q+4g^2+2d^2)],\\
 a_4&=2gj .
\end{aligned}
$$
The $B,C$ coefficients cancel. Write the resulting inequality as $D_* A\le R_*(t)$. Each contribution to $D_*$ is nonnegative and the first is positive since $L-8g^2>0$. We will certify $cD_*-(H+bg)R_*(t)\ge0$ for **all real $t$**. No separate estimate on the three-spin response is needed.

## 3. Inputs for this polynomial test

**Finite free bounds.** The free shell mass table in [proof.md](proof.md) gives $g>0.297$ at $a$ after restoring the core. GKS extends it to the torus at $K\ge a$. Repeat with the four face bonds completely deleted in the free ball, and denote by $\widetilde d$ the diagonal moment on the torus with the four strengths reduced to $K-a$. GKS gives $\widetilde d>0.0282$. To see the computation, choose the face with core vertex 0, adjacent vertices 1 and 2 and opposite vertex 8 in full-ball indices. Multiply by
$$
 \prod_{xy\ {\rm face\ edges}}\big((P+U)-(P-U)\sigma_x\sigma_y\big).
$$
This cancels the four interactions at $a$ up to a positive scalar. The insertion is the product of spins 1 and 2. The shell verifier evaluates the 48 images together as in [proof.md](proof.md), using arbitrary-size integer dot products for large coefficients. Take the lower endpoint for positive contributions and upper for negative contributions in the numerator, with the upper endpoint for the positive denominator. The two lower ratios round down to $0.297080030186$ and $0.028214180317$ at twelve places.

**Remaining face restrictions.** The reduced square distribution is given by removing $a$ on the four edges. Up to a common factor the weights of an aligned, a three-against-one, an adjacent two-against-two, and an alternating configuration are respectively
$$
 x=(1+4g+2d+q)U^4,\quad y=(1-q)(PU)^2,\quad
 z=(1-2d+q)(PU)^2,\quad e=(1-4g+2d+q)P^4 .
$$
With $S=x+4y+2z+e$, let $G=x-e,\ D=x-2z+e,\ Q=x+2z+e-4y$. The corresponding reduced moments are $G/S,D/S,Q/S$. Use reflection positivity as above, GKS for the two diagonals, and the zero-field four-point upper bound of Lebowitz. The resulting conditions are
$$
 G\ge D,\qquad Q S\ge D^2,\qquad Q S\le 2G^2+D^2,\qquad 10000D\ge282S .
$$
For the upper bound one can expand two integer currents in the exponential series. In the product of the four-spin numerator and the empty numerator, superpose their bond multisets, labeling the copies of each bond. The boundary of the union consists of the four face vertices. Every component contains an even number of them. At least one pairing puts both pairs within components. For any such pairing choose a path joining one pair using the union and switch the colors on that path. This bijection on colorings replaces the original two source sets by the two pairs, leaving the common multiset weight unchanged. Summing all three pairing counts therefore bounds the original count above. Dividing by the squared partition function gives the stated inequality.

## 4. Exact subdivision and limit

The verifier works on $[0,1/2]^3$ in $(g,d,q)$. Besides the four constraints just given, impose $1000g\ge297$ and $20g\le9$. Convert each multivariate polynomial to tensor Bernstein coefficients. For the three coefficients of the target in $t$ use common degrees and a common positive scaling. For one coordinate of degree $N$ the monomial $x^i$ has control $k$ equal to $\binom{k}{i}/(2^i\binom Ni)$, using zero when $k<i$. Multiply by $2^N N!$ to clear denominators. Bisect cyclically. In the left half, control $k$ becomes $2^{-k}\sum_{i\le k}\binom{k}{i}a_i$, and on the right reverse both arrays. The verifier scales by $2^N$ at each split.

Reject only boxes where some constraint has every control strictly negative. Accept if the two-site bound suffices throughout, or if at every control location the target quadratic $x+yt+zt^2$ has $z>0$ and $4xz\ge y^2$. The Bernstein basis is nonnegative on the entire box and sums to one. The check takes 256 empty leaves, 94 square leaves and 3 two-site leaves. This proves $(H+bg)A\le c$.

## 5. Integrating the bound

Let $g_n(K)$ denote the torus edge expectation again. Conditioning on $i=l=+$, FKG on $j,k$ gives
$$
 \frac{d+q}{1+d}\ge\left(\frac{2g}{1+d}\right)^2.
$$
With $q\le d$, we have $d(1+d)\ge2g^2$. The derivative $g_n'(K)$ is a sum of edge covariances. Retain its own variance and the eight perpendicular edges incident to either endpoint. All other terms are nonnegative by GKS. This gives
$$
 g_n'(K)\ge1-g^2+8(d-g^2)\ge4\sqrt{1+8g^2}-3-9g^2 .
$$
For $297/1000\le g\le 41/100$ this implies
$$
 \frac{d}{dK}\log[H+b\,g_n(K)]\ge \alpha .
$$
Indeed $F(x)=16(1+8x^2)-(v+\alpha x+9x^2)^2$ with $v=3+\alpha H/b$ is strictly positive at both ends. Its second derivative $256-2\alpha^2-36v-108\alpha x-972x^2$ is negative at the left end and decreasing. For $g\ge41/100$ the two-site upper function $\phi(g)=(H+bg)(1-g)/(1+g)$ is decreasing, and $\phi(41/100)< c(1-\alpha/10^6)$. All these scalar inequalities are checked rationally.

If $\beta_c-a>10^{-6}$ the result follows immediately. Otherwise on the entire interval $a\le K\le\beta_c$,
$$
 [H+b g_n(a)]\,A(K)\le c\exp[-\alpha(K-a)] .
$$
In the low range, integrate the logarithmic derivative up to $K$, using GKS monotonicity, then use the square bound. In the high range, use the two-site bound at $K$, with $g_n(a)\le g_n(K)$ and $1-\alpha/10^6\le\exp[-\alpha(K-a)]$.

There are three undirected edges per site. Two field derivatives of the pressure followed by a coupling derivative therefore give $\partial_K\chi_n=6\chi_n^2 A$. Integration now gives
$$
 [H+b g_n(a)]\,[\chi_n(a)^{-1}-\chi_n(\beta_c)^{-1}]
 \le(6c/\alpha)\,[1-\exp(-\alpha(\beta_c-a))] .
$$
The torus limits are the susceptibility limits used by Hübner, Appendix E. For clarity, finiteness of the infinite-volume free susceptibility at $a$ gives a fixed finite cube with Simon–Lieb exit sum below one, since the sum on distant boundary shells tends to zero. The same exit inequality holds at slightly larger coupling by continuity on that fixed cube. Iteration towards a remote plus boundary shows $a<\beta_c$. The identical argument excludes finite free susceptibility at $\beta_c$. Fixed free cubes embed into the tori, so at $\beta_c$ GKS gives divergence of their susceptibilities as $n$ increases. At $a$ the fixed-cube exit bound gives uniform geometric tails on the tori by iteration. Thus the local limit at $a$, unique by the odd certificate, gives convergence of both $g_n(a)$ and $\chi_n(a)$. No differentiation at infinite volume is needed.

Use the infinite-volume bound (2) of [proof.md](proof.md) only after this passage, so the left side is at least one in the limit. It follows that
$$
 \beta_c\ge a-\frac{\log(1-\alpha/(6c))}{\alpha}
 >a+\frac1{6c}+\frac{\alpha}{2(6c)^2}.
$$
Use the positive odd series for $a$ through degree 39, with omitted terms below $10^{-27}$, and round the final floor down. The further omitted terms of the second logarithm are positive and bounded by $\alpha^2/[3(6c)^3(1-\alpha/(6c))]$. The increment displayed is smaller than $10^{-6}$.

Run python -I -B endpoint.py in the same directory as the source verifier. This program certifies the derivative step and the endpoint from (2). It requires the same pinned numerical inputs and does not rely on optimization software.
