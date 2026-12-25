# A quantitative upper bound from the cubic spin operator

Set $J=1$. All constants here may depend on the fixed $\kappa>0$. We use the anchored Hilbert spaces of [the Drude argument](drude.md), the current conventions of [the lower bound](lower.md) and the identity proved in [the cubic calculation](triple.md). Write $L=L(0)$, $\alpha_s=e^{isL}$ on the zero fiber, and take any component of the current $\mathcal J$. Define
$$
  w(t)=\left\|\int_0^t\alpha_s\mathcal J\,ds\right\|,\quad
  W(t)=\sup_{0\le u\le t}w(u),\quad
  b(t)=\tfrac18\sqrt{\log t\,\log\log t}\quad(t>e).
$$
We prove
$$
                       W(t)\le C t e^{-b(t)}\quad(t\ge e^2).       \tag{U1}
$$
In particular this gives a second proof of zero Drude weight. No statement about a fixed power strictly below one is needed as an input.

## 1. Structure of the error

Use component one and let $T_R$ be the translation sum of the cubic density of [the cubic calculation](triple.md), in per-site norm. That calculation gives $\|T_R\|\le C R$ and
$$
                 iL T_R=2\chi\mathcal J+B_R+E_R,\qquad
                       \|E_R\|\le C R^{-1/2}.                     \tag{U2}
$$
Here $\chi=1/4$ and $B_R$ is the term called $U_R$ in (T2). Each of a fixed number of terms of $B_R$ has the form
$$
 \sum_{x,l,m}\frac1R F(l/R,m/R)
       \left(\sum_{1\le r<\delta(l,m)/4} r h_r C_{x,x+r}^a\right)
                S_{x+l}^b S_{x+m}^c ,
 \qquad \delta(l,m)=\min(|l|,|m|,|l-m|).
$$
The vector $C_{x,x+r}$ is the spin cross product. The function $F$ is supported where $1\le\max(|u|,|v|,|u-v|)\le2$. In each of the six orderings of $0,u,v$ it has a smooth extension with bounded derivatives to the chamber boundary. Sums over $x$ in this proof always mean per-site vectors, centered first where appropriate.

We will simultaneously use spatial scales $R_j=16^j R$, $0\le j<K$, and a common separation parameter $D$. Assume $1\ll D\le R/20$ and $R_{K-1}\le D^2$. On all scales use a common time average
$$
                 M_s=\frac1s\int_0^s\alpha_u\,du,\qquad
                  s=\epsilon D
$$
for small fixed $\epsilon>0$. The central estimate is
$$
      \left\|\frac1K\sum_{j=0}^{K-1} M_s B_{R_j}\right\|
       \le \frac C{\sqrt K}\frac{W(s)}s+C\sqrt{D/R}.              \tag{U3}
$$
The constants do not depend on the number of scales. We prove this next.

## 2. Removing nearby points

In this and the next section $R'$ denotes any one of the scales. Multiply each weight of $B_{R'}$ by
$$
          \eta(l/D)\eta(m/D)\eta((l-m)/D),
$$
where $\eta$ is smooth, zero for absolute argument at most one and one for absolute argument at least two. This changes the vector by at most $C\sqrt{D/R'}$. In fact the removed terms have at most $C D R'$ pairs of offsets, and $\sum_r r^2 h_r^2<\infty$. Each summand uses **four distinct sites**. In the anchored Pauli basis any given word can occur with only bounded multiplicity, by the possible assignments of its four sites to the four ordered roles. Orthogonality thus gives the claimed bound by summing squared coefficients. The time average is contractive.

For the retained terms the inner sum can be extended to the full left-anchored current $J_x^a=\sum_{r\ge1} r h_r C_{x,x+r}^a$, at exponentially small cost in $D$. The added lengths are at least $D/4$. Even an absolute sum of the product norms suffices, since the fiber norm of a centered local operator is bounded by a constant times the square root of its support interval length times its trace norm in $L^2$, and $R'\le D^2$. The same conclusion holds if the added terms have coincident sites.

Split the resulting expression into its six chambers. Each piece has the form
$$
  \mathcal P_p(X,Y,Z)=
        \sum_{x,l,m} p_{lm}\,\theta_x X\,\theta_{x+l}Y\,\theta_{x+m}Z,
$$
initially with $X=J_0^a,Y=S_0^b,Z=S_0^c$. Here $\theta_x$ denotes translation, and $p_{lm}$ includes the factor $1/R'$. For either one-coordinate forward difference $\Delta_i$ and for any mixed differences of total order $j\le2$,
$$
        \|\Delta_{i_1}\cdots\Delta_{i_j}p\|_{\ell^2}\le C D^{-j}.
 \tag{U4}
$$
This follows from the derivative bounds on the cutoffs and at most $C(R')^2$ lattice points. The weight vanishes near the chamber walls. Differences of order one have the same ordering and separations at least $D-1$.

## 3. Time averaging three separated factors

Write $A^a(u)=\int_0^u\alpha_v J_0^a\,dv$ on the observable space. We only use the left-anchored current here to integrate the first factor. Use the **cut current** $j_0^b$ of [the lower bound](lower.md) to differentiate spins in the other two factors. For $0\le u\le s$, in the momentum fibers,
$$
       \|A^a(u)(k)\|\le C W(s)(1+s|k|).
 \tag{U5}
$$
This is (Y3) with the same proof. The left-anchored current has constant initial fiber vector equal to the physical current at zero. The initial spin and cut current have uniformly bounded fiber norms, preserved at all times.

For any three of these time-dependent entries, truncate to radius $\lfloor D/20\rfloor$ by normalized partial trace. The error in the product sum and in the individual fiber norms is exponentially small in $D$, uniformly up to $s$, if $\epsilon$ is small enough. This follows from (D4) by exactly the shell estimate of (Y2) and (Y8). In a telescoping product increment, bound the changing entry in trace $L^2$ and the others in operator norm, at most polynomial in $D$. The support and weight sum cost only polynomial factors since $R'\le D^2$. Every entry remains centered.

For truncated entries one has, within a fixed chamber,
$$
 \|\mathcal P_p(X,Y,Z)\|^2
   =\int |\widehat p(k,l)|^2
        \|X(-k-l)\|^2\|Y(k)\|^2\|Z(l)\|^2
                  \frac{dk\,dl}{(2\pi)^2},                       \tag{U6}
$$
with both integrals on the momentum circle, $\widehat p(k,l)=\sum p_{ab}e^{-i(ak+bl)}$ and real weights. Indeed, in the norm square a center without a partner from the other triple gives zero by centering. Each center can have at most one such partner and the order fixes the pairing. The three disjoint pairs then give the product of autocorrelations. Summing over their common translation enforces zero total momentum, giving (U6), with simultaneous momentum reversal equivalent for the squared Fourier weight. The same pairing argument gives zero inner product for products on **different scales**, even in different chambers or at different times up to $s$. Their diameters lie between $R'-2$ and $2R'+2$ before truncation, and pairing all centers would require the two diameters to differ by at most $D/5$.

Using (U4), (U5), Parseval and $|k|\le(\pi/2)|1-e^{ik}|$ on the principal interval gives, for $X=A^a(u)$ and either spins or cut currents evolved to $u$ in the two other entries,
$$
   \|\mathcal P_p(X,Y,Z)\|\le C W(s),\qquad
   \|\mathcal P_{\Delta_i p}(X,Y,Z)\|\le C W(s)/D .              \tag{U7}
$$
The multiplier $1+s|k+l|$ with distance measured on the circle is controlled by one difference in each coordinate in the sense of the bound $1+s(|k|+|l|)$. This uses up to second differences for the second estimate. The exponentially small errors may be absorbed since $W(s)\ge W(1)>0$.

Integrate the current in the first entry by parts in time. The endpoint at $s$ gives the first bound in (U7) divided by $s$. On either spectator, the continuity equation replaces its time derivative by a difference of cut currents. Summation by parts puts one difference on $p$. Thus the time integral divided by $s$ costs at most $C W(s)/D$. These identities are applied to the full operators before truncation, preserving factor order. They follow first at finite times on local approximations and then by the exponentially convergent shell bounds. The terms after integration by parts can each be approximated by the corresponding truncated products in (U6). In particular the whole average at one scale, after the separation cutoff, is within exponential accuracy of a vector of norm at most $C W(s)/s$, orthogonal to the approximants at the other scales. Summing in quadrature and restoring the errors of Section 2 proves (U3).

## 4. Closing the estimate

Put $\mathcal T=K^{-1}\sum_j T_{R_j}$, with norm at most $C R_{K-1}$. Apply $M_s$ to (U2) averaged over scales. Integrating this equality further over a time interval of length $t$ gives
$$
         w(t)\le C\left(s+R_{K-1}+t\sqrt{D/R}\right)
                      +\frac{C t}{\sqrt K}\frac{W(s)}s.             \tag{U8}
$$
Indeed, replacing the current by its $s$-average changes the integrated current by at most $2s\|\mathcal J\|$, and integrating the derivative of $M_s\mathcal T$ gives two endpoint vectors. The error in (U2) is absorbed in the displayed square root.

Take $R=t e^{-2b(t)}$, $D=t e^{-4b(t)}$ and $K=\lfloor b(t)/\log16\rfloor+1$. Then $R_{K-1}\le t e^{-b(t)}$. All scale requirements hold eventually. For sufficiently large $t$,
$$
           \frac{C}{\sqrt K}\exp\{b(t)-b(s)\}\le\frac12 .          \tag{U9}
$$
To verify this put $u=\log t$ and $f(u)=\sqrt{u\log u}/8$. Then $\log s=u-4f(u)+\log\epsilon$, so
$$
     b(t)-b(s)=(1/32+o(1))\log u,\qquad
          \tfrac12\log K=(1/4+o(1))\log u.
$$
The first relation follows by the mean value theorem since $4f(u)f'(u)=(\log u+1)/32$.

Finally $t e^{-b(t)}$ increases for large $t$. Choose a constant $A$ covering all bounded initial times and at least twice the constant multiplying $t e^{-b(t)}$ from the first terms of (U8). If $W(s)\le A s e^{-b(s)}$, then (U8) and (U9) give $w(t)\le A t e^{-b(t)}$. Since $s\le t/2$ eventually, induction on doubling intervals proves (U1). This estimate controls the sharp-time upper envelope without a regular-variation assumption.
