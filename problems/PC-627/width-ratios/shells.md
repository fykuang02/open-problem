# Thermal response from separated pairs of susceptibility shells

We work in zero field on $\mathbb Z^3$ with log weight
$\sum_{x,i}\beta J_i\sigma_x\sigma_{x+e_i}$, all $J_i>0$, spins $\pm1$.
Evaluate every expectation at $\beta=b_J(s)$ where $\chi=s>1$.
Set $G(x)=\langle\sigma_0\sigma_x\rangle$, $p(x)=G(x)/s$,
$$
 e_0=\tfrac12\sum_i J_i\sigma_0(\sigma_{e_i}+\sigma_{-e_i}),\qquad
 R(x,y)=\operatorname{Cov}(e_0,\sigma_x\sigma_y),\qquad
 v(s)=\frac{\partial_\beta\chi}{s}=2s\mathcal A_J(s).
$$
The last identity uses [the current normalization](../signed-drift/kernel.md).
The construction below uses only subcritical spin expectations at the specified level.
It does not require an axial decay power or control of a critical superlevel set.

## 1. A fixed list of measurements

Extend $G,p,R$ to Euclidean space by taking their values at the nearest lattice sites, independently in the two variables of $R$. Cell boundaries are immaterial. Each cell has volume one. This simply specifies fractional weights for sites on shell boundaries. Write $Q_r=[-r,r]^3$, let $r_0=\infty$, and let $p(Q_{r_j})=2^{-j}$ for $j\ge1$. Put
$$
 A_j=Q_{r_j}\setminus Q_{r_{j+1}},\quad
 m_j=p(A_j)=2^{-j-1},\quad
 \mathcal E=\{(j,j+2):j\ge0\}\cup\{(0,3)\}.
$$
All radii are well defined since $G>0$ and integrable. Define
$$
 T_{jk}=\frac{\int_{A_j\times A_k}R(x,y)\,dx\,dy}
                  {\int_{A_j} G+\int_{A_k} G},\qquad
 \mathcal S_J(s)=\sum_{(j,k)\in\mathcal E}T_{jk}.
$$
These tests place the two spins in disjoint radial ranges. The additional pair $(0,3)$ connects even and odd indices. Then
$$
 \boxed{\qquad v(s)/96\ \le \mathcal S_J(s)\ \le 2v(s).\qquad}             \tag{1}
$$
In particular, the constants in (1) are independent of shape, level and length ratios. Section 3 gives a finite list with all mutual distances growing as a power of $s$.

## 2. Proof by a weighted variance estimate

By GKS, $R\ge0$. Translation invariance and differentiation of the susceptibility give $\int R=\partial_\beta\chi=sv$. Indeed, translate each differentiated bond to the origin and sum over the translated ordered spin pair. The two orientations in $e_0$ have weights $1/2$. At fixed subcritical temperature the sums converge absolutely by the product bound in [Domination §1](../thermal-weight/domination.md).

For $D=R/(sv)$ there are real Hilbert space vectors $Y_x$, constant on lattice cells, such that
$$
 \int pY=0,\qquad \int p\|Y\|^2=1,\qquad
 D(x,y)=\tfrac12p(x)p(y)\|Y_x-Y_y\|^2.                          \tag{2}
$$
To recall the argument, each bond with first root zero has the same $p$. For the normalized mixture $D$ and its marginal $q$, the kernel
$F=q\otimes p+p\otimes q-p\otimes p-D$ is positive semidefinite by
[Domination (2)](../thermal-weight/domination.md), which uses
[Ding, Song and Sun, Corollary 1.3](https://arxiv.org/pdf/2107.09243#page=2).
Take lattice Gram vectors of $F$ and divide the vector at $x$ by $p(x)$.
The diagonal $D(x,x)=0$ gives norm square $(2q(x)-p(x))/p(x)$, integrable against $p$ with integral one. The row sums of $F$ vanish, giving centering. Polarization proves (2).

Let $y_j$ and $a_j$ be the mean and mean square deviation of $Y$ under $p$ conditioned on $A_j$. With $d_{jk}^2=a_j+a_k+\|y_j-y_k\|^2$,
$$
 T_{jk}=\frac v2\,\frac{m_j m_k}{m_j+m_k}d_{jk}^2.
$$
The upper bound in (1) follows from $\|u-w\|^2\le2(\|u\|^2+\|w\|^2)$ and the weighted degree bound $\sum_{k\sim j}m_k/(m_j+m_k)\le17/9<2$. Indeed the two ordinary neighbors contribute at most $4/5+1/5$, and the extra edge adds at most $8/9$. For the lower bound put $U=\sum_{\mathcal E}m_k d_{jk}^2$. Then $\mathcal S_J\ge v U/4$ and $\sum m_j a_j\le4U$ by the edges $(j,j+2)$.

Root this tree at 0. For $i\ge2$, the parent is $i-2$ except that the parent of 3 is 0. The parent of 1 is 3. For a path from $i$ to 0, Cauchy–Schwarz gives
$$
 \|y_i-y_0\|^2\le2\sum_{e\ \mathrm{on\ path}}
         2^{h(i,e)}\|\Delta_e y\|^2,
$$
where $h(i,e)$ counts the edges before $e$ starting from $i$. For an edge $(j,k)$ the sum of $m_i2^{h(i,e)}$ over paths using it is at most $10m_k$. For an ordinary branch it is $m_k\sum_{h\ge0}(2/4)^h=2m_k$. The edge $(0,3)$ also carries $2m_1=8m_3$, and $(1,3)$ carries only $m_1=4m_3$. Thus $\sum m_i\|y_i-y_0\|^2\le20U$. Centering yields
$1\le\int p\|Y-y_0\|^2\le24U$, proving (1). All path sums in this estimate are nonnegative.

## 3. Removing both short distances and the infinite tail

For $s\ge16$ choose $1\le K\le s/16$ and $L\ge1$. Retain only pairs with $s m_k\ge K$. In their numerators also restrict **both** points to cells with centers $z$ satisfying $|z_i|\le L\max(1,\xi_i)$ for all $i$. Keep the original denominators. Call the result $\mathcal S_J^{K,L}$. Then
$$
 0\le \mathcal S_J-\mathcal S_J^{K,L}\le C_J(K+s e^{-L}).                          \tag{3}
$$
In fact Lebowitz's product bound gives $R(x,y)\le C_J G(x)G(y)$ since
$G(z\pm e_i)\le G(z)/G(e_i)$ by GKS and $G(e_i)$ stays bounded away from zero.
Thus $T_{jk}\le C_J s m_k$, giving the first cost by geometric summation (including the extra edge). Cutting either variable costs at most a constant times the omitted $G$ mass in its shell. Use the degree bound of three and the exponential plane tails of [Planes (1)–(2)](../fixed-ratios/planes.md), or sum the geometric series directly when $\xi_i<1$.

Coordinate monotonicity gives $p(Q_{ar})\le a^3p(Q_r)$ for $a\ge1$ by dilation of the piecewise constant density. For $(j,k)\in\mathcal E$ we have $r_{j+1}\ge 2^{1/3}r_k$. Thus $\|x-y\|_\infty\ge(2^{1/3}-1)r_k$ for points in the indicated shells. The inner point has radius at least $r_{k+1}$. The bound $\int_{Q_r}G\le C_J(1+r)^2$ follows by summing the largest $O((1+r)^3)$ values using the [weak cubic infrared estimate](../thermal-weight/energy.md). Since $\int_{Q_{r_{k+1}}}G=s m_k\ge K$, **all** distances between the two sites and the origin, and the distance between the sites, are at least $c_J\sqrt K-O(1)$ after rounding. This also separates both sites from every endpoint of the central bonds.

Using $v\ge c_J\sqrt s$ from [Energy §2](../thermal-weight/energy.md), take $K=\sqrt s/\log s$ and $L=2\log s$ for sufficiently large $s$. Then the relative cost in (3) is $O_J(1/\log s)$. The number of tests is $O(\log s)$, and every tested separation is at least $c_J s^{1/4}/\sqrt{\log s}$ for large $s$. One can instead take $K=c_0(J)\sqrt s$ with $c_0$ sufficiently small to retain comparability and distances $\gtrsim_J s^{1/4}$. For the retained shells all finite boundary radii are determined by a finite cube since their target mass is at most $s/2$ and the plane tails are uniform. This is a statement about observables of the infinite-volume state. No approximation of that state by a finite graph is asserted.

## 4. One product of two separated spin sums suffices

Choose **any one** axis $i$ with $\xi_i\ge1$, for example a longest axis. Use the same cell convention. Define
$$
 U=\{x_i<0\},\qquad V=\{x_i\ge \xi_i/4\},\qquad
 P_J(s)=\frac1s\int_{U\times V}R(x,y)\,dx\,dy .
$$
The axis can be fixed separately at the two shapes. By the plane estimate $p(U)=1/2$ and $b=p(V)\ge1/4$, since the marginal density is bounded by $B_i/s\le1/\xi_i$ with $B_i=\sum_{x_i=0}G(x)$. Then
$$
                 \boxed{\quad v/24\le P_J(s)\le v/2 .\quad}       \tag{4}
$$

To see this let $y$ be the conditional mean of $Y$ on $U$. Its mean on $U^c$ is $-y$. Both halves have the same conditional variance $a$ by reflection of $R$ and $p$ in (2), since the central energy uses both orientations. Hence $1=a+\|y\|^2$. Write $z$ for the mean on $V$. The conditional mass of $V$ in $U^c$ is $w=2b\ge1/2$. The between-group variance inside $U^c$ gives $a\ge w\|z+y\|^2/(1-w)$ for $w<1$, and $z=-y$ when $w=1$. Thus
$$
 1=a+\|y\|^2\le \tfrac32 a+\tfrac12\|y-z\|^2,\qquad
 \frac{P_J}v\ge\frac b4(a+\|y-z\|^2)\ge\frac1{24}.
$$
For the upper bound use symmetry of $R$ and the disjointness of the two orders. This argument also works for any nonnegative threshold leaving at least a quarter of the probability in $V$. In particular the threshold can be read directly from a marginal quantile without a length input.

The two sites have separation at least $\xi_i/4-1$ along the chosen axis, and the outer site is at least $\xi_i/4-1$ from the origin. Every axis has $\xi_i\gtrsim_J\sqrt s$ by [Planes (4)](../fixed-ratios/planes.md). For a finite product, restrict both variables to cells with lattice centers satisfying
$$
 \|x\|_\infty\ge r,\qquad |x_j|\le L\xi_j\quad(1\le j\le3).
$$
Call the resulting covariance divided by $s$ the quantity $P_J(s;r,L)$. By the same product bound as in §3,
$$
 0\le P_J(s)-P_J(s;r,L)\le C_J((1+r)^2+s e^{-L}).                \tag{5}
$$
This bound applies to every $r\ge0$, $L\ge1$ and all sufficiently large $s$. With $r=s^{1/4}/\sqrt{\log s}$ and $L=2\log s$ the relative change is $O_J(1/\log s)$. Only the inner site might be at a submacroscopic distance from the root.

## 5. A necessary spatial consequence of unequal widths

Write $\mathcal H_J(s)=1/\mathcal A_J(s)=2s/v_J(s)$, using the notation of [Windows](windows.md). If along any sequence
$W_A^{\rm rev}(M)/W_B^{\rm rev}(M)\ge M^\lambda$ with $\lambda>0$, choose $\rho,\delta>0$ with $\rho+\delta<\lambda$. Except on a set of original thermal probability $O_{A,B}(M^{\rho+\delta-\lambda})$ for $A$, write $\tau=\sqrt s$. For **all** $a,b\in[0,M^\delta]$, put $s_A=(\tau+a)^2$, $s_B=(\tau+b)^2$. By [Windows (6)](windows.md),
$$
 v_B(s_B)/s_B>M^\rho v_A(s_A)/s_A .
$$
At $a=b=0$ this implies $\tau\ge c M^\rho$. To keep the two levels comparable take $\delta<\rho$. Then $s_J/s\to1$ uniformly and
$v_B(s_B)\gtrsim M^\rho\sqrt{s_B}$.
For any $0<\eta<\rho$ define
$$
 r_B=M^{\eta/2}s_B^{1/4},\qquad r_A=s_A^{1/4}/\sqrt{\log s_A},
 \qquad L_J=2\log s_J .
$$
Combining (4)–(5) gives
$$
 \boxed{\qquad
 \frac{P_B(s_B;r_B,L_B)}{s_B}\ \ge\
 c_{A,B} M^\rho\,\frac{P_A(s_A;r_A,L_A)}{s_A}.
 \qquad}                                                        \tag{6}
$$
Indeed even the enlarged deletion at $B$ costs $O(M^{\eta-\rho})$ relatively. The right side can also use **uncut** $P_A$.

Thus a power discrepancy requires persistent separation detectable *outside* a growing neighborhood of every central bond. Neither contacts nor a bounded number of exceptional levels can by themselves account for it. This does not exclude the separation of the distant responses.

For a discrete sufficient test take the cut version in §4 with its usual $r,L$ and write $p_J^*(s)=P_J(s;r,L)/s$. For each fixed $\epsilon>0$, suppose only $o(M^\epsilon)$ integers $1\le j\le M$ above a fixed large cutoff fail to admit **some** $u,t\in[j^2,(j+1)^2]$ with $p_B^*(t)\le M^\epsilon p_A^*(u)$. Impose this for both orderings, for arbitrarily small $\epsilon>0$. This suffices for $\log(W_A^{\rm rev}/W_B^{\rm rev})=o(\log M)$ by [Windows (7)](windows.md), taking $0<\epsilon<\rho<\lambda$ in any putative countersequence. This is a condition on one product per shape at a pair of freely chosen levels in each interval. It has not been proved for general fixed shapes.
