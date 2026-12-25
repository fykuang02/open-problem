# A power saving by iterating the cubic identity

We prove that for each fixed $\kappa>0$ there is a $\gamma>0$ such that
$$
 \left\|\int_0^t e^{iuL}\mathcal J^a\,du\right\|
                   \le C(1+t)^{1-\gamma}.                         \tag{P1}
$$
Here $L=[H,\cdot]$ on the zero-momentum trace Hilbert space per site, $S^a=\sigma^a/2$, $C_{ij}=S_i\times S_j$ and
$$
 h_r=J\sinh^2\kappa/\sinh^2(\kappa r),\qquad
 \mathcal J^a=\sum_x\sum_{r\ge1} r h_r C_{x,x+r}^a,\qquad
 W(r)=\coth(\kappa r)\quad(r\ne0),\quad W(0)=0 .
$$
The sum over translates always denotes a per-site vector. We use the trace state and anchored word convention of [the Drude proof](drude.md). Constants below may depend on $J,\kappa$ and fixed smooth functions. The power obtained here can be very small. Section 4 makes the exponent independent of the exchange parameters. The [uniform estimate](uniform.md) also controls the prefactor and the onset scale in exchange-one units. Here $W$ denotes the odd kernel, not the time-dependent width of the overview. The labels (P1)–(P22) refer only to this file.

The main point is that the derivative error of a cubic primitive consists, to leading order, of products with a single current and two extra spins. We apply a local version of the primitive to the new current. A broad but fixed set of spatial scales reduces the norm of the leading error. When differentiating earlier spins we again get exactly one current. To control the growing number of spins we use normalized Pauli matrices, a prescribed spatial order of the factors and a norm that pays for derivatives summed over all coordinates.

## 1. Weights and ordered products

For a smooth complex function $f$ of $m$ real coordinates invariant under common translation and compactly supported in relative coordinates, write
$$
 \begin{aligned}
 |f|_*&=\sup_{\xi\in[0,1]^m}
     \left(\sum_{n\in\mathbb Z^m/\mathbb Z{\bf1}}|f(n+\xi)|^2\right)^{1/2},\\
 N_\sigma(f)&=\sum_{p\ge0}\frac{\sigma^p}{(p!)^2}
       \sum_{i_1,\ldots,i_p=1}^m
          |\partial_{i_1}\cdots\partial_{i_p}f|_* .
 \end{aligned}                                                    \tag{P2}
$$
One coordinate of $n$ may be fixed to zero. The supremum would be the same over arbitrary real shifts, by reindexing each integer coordinate. In particular a specified coordinate may be held at any fixed real value when summing in the others. The norm is invariant under permutations of the coordinates. Direct comparison of the series gives
$$
      \sum_{i=1}^m N_{\sigma/2}(\partial_i f)
                        \le C\sigma^{-1} N_\sigma(f).               \tag{P3}
$$
Indeed the coefficient ratio at order $p+1$ is $(p+1)^2 2^{-p}/\sigma$. Also the sum of the $|\cdot|_*$ norms of derivatives of order two is at most $4\sigma^{-2}N_\sigma(f)$.

We use the following product rule for inserting three positions in place of one. Write the original arguments as $(u,\mathbf y)$ in any order, let $p=(x_1+x_2+x_3)/3$, and let $g$ be a translation-invariant function of those three coordinates. Then
$$
 N_\sigma\big(g(x_1,x_2,x_3)f(p,\mathbf y)\big)
                       \le N_\sigma(g)N_\sigma(f).                 \tag{P4}
$$
For the zeroth derivative anchor $x_1$, fix the other two new coordinates in the shifted lattice sum, and use the bound for $f$ with its first coordinate held at the resulting real $p$. Now sum the squares for $g$. For derivatives, each differentiation of $f$ with respect to a new coordinate contributes $1/3$ of the old $u$ derivative, and the three choices sum to one. Other coordinates differentiate $f$ alone. Leibniz's rule for $n$ derivatives with $j$ falling on $g$ gives a binomial factor $\binom nj$, absorbed by the factorial weights because $\binom nj(j!)^2((n-j)!)^2\le(n!)^2$. This proves (P4) with no dimension factor.

Use throughout a large parameter $R$, a common bond cutoff $A=\lfloor R^{1/8}\rfloor$, and two distances
$$
                       H=R^{1/2},\qquad H_0=R^{1/4}.
$$
Write $L_A$ for the commutator with bonds of lengths $\le A$ and $J_x^a=\sum_{1\le r\le A}r h_r C_{x,x+r}^a$. At fixed $R$ all expressions below are finite sums in relative coordinates. In the per-site space the Pauli words up to translation are orthonormal. On vectors supported on at most $m$ occupied sites,
$$
                    \|(L-L_A)X\|\le C(m+1)e^{-cA}\|X\|.           \tag{P5}
$$
For one anchored word of size $b$ the absolute sum of matrix entries from discarded bonds is bounded by $C b\sum_{r>A}h_r$. This follows by listing bonds touching the word and folding translates onto their anchored shapes. The opposite row bound follows by symmetry of the matrix, and the output sizes are at most $m+1$. The row and column sum bound proves (P5).

A node consists of a scale $d$, a weight $f$ as above supported in the order $x_1<\cdots<x_m$, a specified current slot $q$ and components $a_1,\ldots,a_m\in\{1,2,3\}$. The corresponding vector is
$$
      B(f)=\sum_{\mathbf x} f(\mathbf x)\,
            J_{x_q}^{a_q} \prod_{i\ne q}\sigma_{x_i}^{a_i}.
$$
All retained nodes have actual gaps at least $H_0$, including terminal nodes, and gaps at least their declared scale $d$. For $m=1$ gap conditions are empty. For large $R$, $A<H_0/10$. Thus the two current sites are consecutive in the ordered list of occupied sites. Their positions in the list are known, so a word determines its positions and bond length up to translation. The other factors have norm one. Consequently
$$
                    \|B(f)\|\le C |f|_*                           \tag{P6}
$$
with no dependence on $m$, by $\sum r^2 h_r^2<\infty$. We use the same elementary counting whenever one slot is replaced by a cluster of at most four distinct sites inside its gap. The order of the old slots outside this cluster is fixed. Even if the order within the cluster is unspecified the multiplicity is bounded by $4!$ times fixed spin-component factors. If an old spectator becomes a current as well as the original slot becoming a three-spin cluster, the position of that spectator slot is fixed in each such estimate. We sum over its possible indices using (P3).

## 2. The local replacement

Fix an active node $d\ge H$, take $H_0\ll s\le d/100$, and write $\mathbf y$ for all old slots except the current slot, whose argument in $f$ is written first. Abbreviate
$$
                         M=N_{\rho d}(f)
$$
for a small fixed $\rho>0$ to be chosen below. For the local calculation rotate spin axes cyclically so the current component is one, taking $\chi=1/4$. Choose a smooth even $\theta$ equal to one on $[-1,1]$ and zero beyond $[-2,2]$, with $|\theta^{(n)}|\le C^{n+1}(n!)^2$. Such a function is obtained from the integral of $g(x-1)g(2-x)$ on $[1,2]$ for $g(x)={\bf1}_{x>0} e^{-1/x}$, normalizing to decrease from one to zero and extending evenly. The derivative bound for $g$ follows by Cauchy's estimate on the circle of radius $x/2$ about $x>0$, giving $n!(2/x)^n e^{-c/x}$, and the bound is preserved by products and the integral.

Put
$$
 \begin{aligned}
 \Phi(u,v)&=\theta(u)\theta(v)\theta(v-u),&
 \Psi(u,v)&=-(\partial_u+\partial_v)\Phi(u,v),\\
 \Phi_s(i,j,k)&=\Phi((j-i)/s,(k-i)/s),&
 G(i,j,k)&=\Phi_s(i,j,k) f((i+j+k)/3,\mathbf y).
 \end{aligned}
$$
The coordinate dependence on $\mathbf y$ in $G$ is understood. The symmetry of $G$ in its three displayed coordinates is important. Define
$$
 P_s(f)=\frac1{2\chi}
 \sum_{\mathbf y}\sum_{i,j,k}' G(i,j,k) W(j-i)
       S_i^1 S_j^2 S_k^2 \prod_{b\ne q}\sigma_{y_b}^{a_b},           \tag{P7}
$$
where the three new sites are distinct. They lie within $2s$ of the old current coordinate and stay separated from every old spectator by at least $d-2s$. Expansion over the $O(s^2)$ relative triples, with (P2) for the old coordinates, gives
$$
                           \|P_s(f)\|\le C s M .                   \tag{P8}
$$

We detail the derivative of (P7), including errors from the spatially varying weight. All constants from derivative bounds in this section can depend on fixed $\rho$. We use the product rule and first let $iL_A$ act just on the new three spins. In all formulas below the remaining factors are the old spectator Pauli matrices, summed with the weight's $\mathbf y$ dependence. No bond of length $\le A$ can touch both a new site and an old spectator.

### 2.1. Terms on two new sites

Before the prefactor $1/(2\chi)$, the coefficient of $S_i^3 S_{i+x}^2$ for $x\ne0$ is
$$
 \chi\sum_{\substack{0<|r|\le A\\r\ne x}}h_{|r|}G(i,i+r,i+x)
                    [2W(r)+W(x)-W(x-r)].                         \tag{P9}
$$
Indeed $i[S_i\cdot S_j,S_i^1 S_j^2]=\chi(S_i^3-S_j^3)$, and the bond between the two spins of component two commutes with their product. Combining both partners of site $i$ and collecting the negative terms by exchanging the endpoints gives (P9).

We give the norm estimates with $\mathbf y$ still arbitrary. At each fixed choice of relative offsets the square sum over the other slots with $i$ anchored is bounded by the $|\cdot|_*$ norm of the relevant old function. Replacing $G(i,i+r,i+x)$ by $G(i,i,i+x)$ costs at most $C |r| M/s$ in that norm by the cutoff derivative, (P3) and the mean value formula. Only $|x|\le2s$ can contribute. Thus the norm error after summing over $r$ in each coefficient and then over the pairs is at most $C M/\sqrt s$. Restoring the terms with $|r|>A$ and $r\ne x$ in the scalar sum costs at most $C\sqrt s e^{-cA}M$. The uncut scalar sum without $\chi$ is exactly $-2x h_{|x|}$. In fact
$$
     h_{|r|}[W(x)-W(x-r)]=-h_{|x|}[W(r)+W(x-r)] .
$$
The sum of the two $W$ terms on the right over $r\ne0,x$ is $2x-2W(x)$ by writing $W$ as the sign plus an absolutely summable odd remainder. The $2h_{|r|}W(r)$ terms in (P9) sum to $-2h_{|x|}W(x)$.

Drop $|x|>A$ at exponentially small cost, so $\Phi_s(i,i,i+x)=1$. Replace the remaining $f(i+x/3,\mathbf y)$ by $f(\min(i,i+x),\mathbf y)$, at total norm cost $CM/d$ using (P3) and the exponential moments of $h$. Combining $x>0$ and $x<0$ now gives **exactly** $B(f)$ after the prefactor in (P7). This accounts for the term with no derivative of the weight.

### 2.2. Terms on four new sites

For this calculation we continue to suppress the prefactor in (P7). Write $\Delta G=G(x+r,y,z)-G(x,y,z)$. The bond acting on the third spin contributes
$$
          h_r W(z-y)\,\Delta G\, C_{x,x+r}^2 S_y^1 S_z^2 ,           \tag{P10}
$$
summed over all $x$, $1\le r\le A$, and $y,z$ with $x,x+r,y,z$ distinct.

For the other two spins combine their orders as $C_{ij}^3$ with $i<j$. Keep $k$ fixed and let $u<v<w$ be the three other output sites. Put $a=v-u$, $b=w-v$, and abbreviate $G(i,j,k)=G_{ij}$ and $h_l^{[A]}={\bf1}_{l\le A}h_l$ for $l>0$. As follows by applying $i[S_i\cdot S_j,S_i]=-C_{ij}$ and the opposite sign at $j$, the coefficients of
$$
  (C_{uv}\times S_w)^3 S_k^2,\quad
  (C_{vw}\times S_u)^3 S_k^2,\quad
  (C_{wu}\times S_v)^3 S_k^2
$$
are respectively
$$
 \begin{aligned}
  &h_a^{[A]}\big(W(b)G_{vw}-W(a+b)G_{uw}\big),\\
  &h_b^{[A]}\big(W(a)G_{uv}-W(a+b)G_{uw}\big),\\
  &h_{a+b}^{[A]}\big(W(a)G_{uv}+W(b)G_{vw}\big).
 \end{aligned}
$$
Subtract the terms obtained by setting every $G$ equal to $G_{uw}$. With all three bonds present this gives zero change, since
$$
 h_a[W(b)-W(a+b)]=h_b[W(a)-W(a+b)]
                      =h_{a+b}[W(a)+W(b)]
$$
and the three spin products sum to zero. With missing bonds the cost in norm is $C\sqrt s e^{-cA} M$. Indeed the subtracted coefficients can only fail to cancel for $a+b>A$, where each is bounded in the norm over the old slots by $C h_{a+b}M$. For each $a,b$ there are $O(s)$ possible positions of $k-u$. The remaining three coefficients are
$$
    h_a^{[A]}W(b)\Delta_1,\quad h_b^{[A]}W(a)\Delta_2,\quad
    h_{a+b}^{[A]}[W(a)\Delta_2+W(b)\Delta_1],
 \qquad \Delta_1=G_{vw}-G_{uw},\quad \Delta_2=G_{uv}-G_{uw}.
$$
Their differences $\Delta_1,\Delta_2$ are bounded by $C a M/s,C b M/s$ respectively in the norm over the old slots. The third coefficient can therefore be dropped at squared norm cost
$C M^2 s^{-1}\sum_{a,b\ge1}(a+b)^2 h_{a+b}^2$. Likewise replace $W(b),W(a)$ by one in the first two terms, using $\sum_{a,b\ge1}a^2 h_a^2 |W(b)-1|^2<\infty$ and its counterpart. In (P10) replace $W(z-y)$ by $\operatorname{sgn}(z-y)$ at the same order of cost, using $O(s)$ possible $y-x$ for each $r,z-y$.

In the first product set $(x,r,y,z)=(u,a,w,k)$ and in the second $(x,r,y,z)=(v,b,u,k)$. Thus their sum is
$$
  h_r \operatorname{sgn}(y-x)\,\Delta G\,(C_{x,x+r}\times S_y)^3 S_z^2 ,
                                                                   \tag{P11}
$$
summed over the same positions as (P10) with $y\notin[x,x+r]$. For the leading terms we will impose separations greater than $A$ before removing this restriction.

Put $l=y-x$, $m'=z-x$, $p=(x+y+z)/3$, and $(u',v')=(l/s,m'/s)$. Taylor's formula gives
$$
 \Delta G=
       \frac r s \Psi(u',v') f(p,\mathbf y)
           +\frac r3 \Phi(u',v')(\partial_q f)(p,\mathbf y)
           +O_*\big(r^2 M/s^2\big).                            \tag{P12}
$$
The symbol $O_*$ denotes the norm bound over the old slots with offsets fixed. For the second derivative bound use (P2) and $s\le d$, and for the shift use the real-coordinate supremum in (P2). For each $r$ the difference is supported on $O(s^2)$ pairs of offsets. The squared norm cost after multiplication by $h_r$ and summing over distinct four-site supports is at most $C M^2 s^{-2}\sum_r r^4 h_r^2$.

Inserting the leading terms in (P10), (P11) and expanding the cross product gives the following weights for the new ordered-current expressions before sorting the three centers. For any function $Z$ put
$$
     F_{122}[Z]\,(u,v)=\operatorname{sgn}(u)\,Z(u,v),\qquad
     F_{212}[Z]\,(u,v)=\big(\operatorname{sgn}(v-u)-\operatorname{sgn}(u)\big)Z(u,v).
$$
For $(a,b,c)=(1,2,2),(2,1,2)$ the corresponding product is
$J_x^a\sigma_y^b\sigma_z^c$ times the old spectators, with weight
$$
 \frac1{8\chi}\left[
     \frac1s F_{abc}[\Psi]\,(u',v')\, f(p,\mathbf y)
       +\frac13 F_{abc}[\Phi]\,(u',v')\,(\partial_q f)(p,\mathbf y)
              \right].                                           \tag{P13}
$$
Here both the prefactor in (P7) and the conversion of the two fresh spins to Pauli matrices are included. Formula (P13) is used only where the three centers have mutual distances greater than $A$. Elsewhere we discard the original distinct-site terms with the estimate in Section 3 below, avoiding any replacement by products at coincident sites.

### 2.3. Derivatives on the old spectators

For each slot $b\ne q$, fix its position $x$ in $\mathbf y$ and write $f(x)$ temporarily for the dependence on that slot with every other argument held fixed. Applying $iL_A$ to $\sigma_x^{a_b}$ and collecting the two ends of each bond yields a sum of
$$
                       2h_r[f(x+r)-f(x)] C_{x,x+r}^{a_b} .
$$
This follows directly by shifting the summation index at one end. Nonzero terms retain the order of the old slots, since the shift is at most $A$. Replace the difference by $r\partial_b f(x)$. The sum of the norm errors over these choices of $b$ is bounded by
$$
          C s\left(\sum_{r\ge1} r^2 h_r\right)
                       \sum_{b\ne q}|\partial_b^2 f|_*
                 \le C s M/d^2\le C M/s .
$$
Here $s$ is the square root of the bound on the number of relative triples, and fractional shifts are covered by (P2).

For each $b\ne q$ the resulting product has $J_{y_b}^{a_b}$ in place of the old Pauli matrix at $y_b$. The three new sites $i,j,k$ carry $\sigma_i^1\sigma_j^2\sigma_k^2$ and the remaining old factors are unchanged. Its weight, including all normalization factors, is
$$
     \frac1{8\chi}\Phi_s(i,j,k) W(j-i)
               (\partial_b f)((i+j+k)/3,\mathbf y).               \tag{P14}
$$
On separated triples we replace $W(j-i)$ by $\operatorname{sgn}(j-i)$. Even on all distinct triples the norm error summed in $b$ is at most $C\sqrt s M/d$, by summability of $|W(n)-\operatorname{sgn}(n)|^2$ and (P3).

## 3. Dividing according to the new gaps

We now give the separation cutoff used in (P13) and (P14). For a triple $(x,y,z)$ write
$$
 \begin{aligned}
   \delta&=\min(|x-y|,|x-z|,|y-z|),&
   \mathcal D&=\max(|x-y|,|x-z|,|y-z|),\\
   \zeta_u&=\prod_{\{i,j\}\subset\{x,y,z\}}
          \left[1-\theta((i-j)/u)\right].
 \end{aligned}
$$
The product is over the three coordinate pairs. For $n\ge0$ let $u_n=2^{-n}s$, and use the smooth factors
$$
             \lambda_{s,n}=\zeta_{u_n}-\zeta_{2u_n},
                     \qquad u_n\ge H_0.                           \tag{P15}
$$
The support lies in $u_n\le\delta\le4u_n$. On the support $\mathcal D\le2s$ of the leading kernels the sum of these factors equals $\zeta_{u_*}$ with $H_0\le u_*<2H_0$, by telescoping. Thus any remainder has $\delta\le4H_0$. The restriction $y\notin[x,x+r]$ in (P11) and all distinct-site restrictions are automatic for the retained factors since $A<H_0$.

For precision, multiply the original distinct-site expressions in (P10), (P11) after sign replacement by $\zeta_{u_*}$ before Taylor expansion. Apply (P12) to that part with its full remainder bound. The leading terms are supported in $\mathcal D\le2s$ so the telescoping statement applies to them, even though the original difference can extend to $2s+A$. For the discarded part with factor $1-\zeta_{u_*}$ use distinct-site terms with $|\Delta G|_*\le C r M/s$. For each $r$ the set $\delta\le4H_0$ on their support has at most $C H_0 s$ pairs of offsets, by intersecting three strips with a square of side $O(s)$ since $r\le A<s$. Thus the norm cost is at most $C\sqrt{H_0/s}\,M$ after summing squares with $\sum r^2 h_r^2<\infty$. For (P14) the discarded part costs at most $C\sqrt{H_0s}\,M/d$ after summing in $b$ by (P3). This proves that each active node admits a representation
$$
          iL_A P_s(f)=B(f)+\sum_{\nu} B(f_{\nu,s})+E_s(f),
 \qquad \|E_s(f)\|\le C\big(\sqrt{H_0/s}+\sqrt s\,e^{-cA}\big)M.      \tag{P16}
$$
The children in this formula are exactly (P13) and the sign version of (P14), multiplied by (P15) and split into the six orders of the three new centers. Each order is a smooth piece since the weights vanish near coincidences. Relabel the coordinates in their spatial order. Inserting the three new centers at the old current slot respects every old ordering constraint, since the shift of each from their mean is $\le2s\le d/50$. Thus the resulting number of slots is $m+2$. Each child has exactly one current. All bounds above are independent of $m$, using (P3) for sums over old slots.

## 4. A contraction uniform in the number of spins

Choose $K\ge1$ and $0<\epsilon\le1/100$, both fixed independently of $R$. We specify their sizes below. Set
$$
      \lambda=\epsilon\,16^{1-K},\qquad
      s_j=16^j\lambda d\quad(0\le j<K).
$$
For every active node and large enough $R$, $s_j\ge\lambda H\gg H_0$. Replace $P_s$ and (P16) by their averages over these $K$ choices, denoting the averaged primitive by $P(f)$. For a given order of the three new centers, term in (P13) or (P14), and integer $n$ in (P15), combine the weights over $j$ **before taking norms**. A missing $n$ for a scale is interpreted as a zero weight. The child scale, common to the combined expression, is
$$
                           d_n=2^{-n}\lambda d .                  \tag{P17}
$$
The actual new gaps are at least $2^{-n}s_j\ge d_n$ and at least $H_0$ on every nonzero piece. The gaps to the other slots are at least $d-2s_j$. For the child use the norm $N_{\rho d_n}$. The averaged formula gives
$$
 \begin{aligned}
 iL_A P(f)&=B(f)+\sum_{\nu}B(f_\nu)+E(f),\\
 \|P(f)\|&\le C d M,\qquad
 \|E(f)\|\le C_{K,\epsilon} R^{-1/8} M .                          \tag{P18}
 \end{aligned}
$$
For the error we used $H\le d\le R$, $H_0=R^{1/4}$ and (P16).

Here are uniform bounds for the weights of the combined children. In any one order, each function on the three new positions multiplying the old $f$ in the first term of (P13), including (P15), has all derivatives of order $p$ bounded by
$$
             s_j^{-1} C^{p+1}(p!)^2(2^{-n}s_j)^{-p}.
$$
This follows by the cutoff derivative bounds, Leibniz's rule and the fact that the signs are constant on the order region. For $\Psi$ the extra derivative of $\Phi$ is harmless since $(p+1)^2$ is bounded by a fixed exponential in $p+1$. The corresponding bounds for the other term of (P13) and for (P14) with signs have the same form **without** $s_j^{-1}$. These statements concern only the three-coordinate factors, before multiplying by the old function or its derivative.

For each fixed shifted lattice and with one new center anchored, the support of these derivatives contains at most $C s_j(2^{-n}s_j)$ pairs of offsets, since $\mathcal D\le2s_j$ and the minimum distance is at most $4\cdot2^{-n}s_j$. Both lengths are at least one. Therefore the preceding derivative bounds, in $|\cdot|_*$, gain a factor at most $C2^{-n/2}s_j$. For the first term of (P13), there is also the restriction $s_j\le\mathcal D\le2s_j$ coming from $\Psi$. These supports are disjoint as $j$ varies, including on any one shifted lattice. Thus the $|\cdot|_*$ bound for each derivative of the averaged three-coordinate factor is at most
$$
        C^{p+1}(p!)^2 d_n^{-p}\,2^{-n/2}K^{-1/2}
$$
by summing squares. For the other terms use the triangle inequality and $s_j\le\epsilon d$ to get the bound
$$
        C^{p+1}(p!)^2 d_n^{-p}\,2^{-n/2}\epsilon d .
$$
The constants in these bounds are independent of $K,\epsilon,n,m$. There are only $3^p$ choices of ordered derivatives of the three-coordinate factors. Fix $\rho>0$ sufficiently small that the series (P2) with $\sigma=\rho d_n$ converges geometrically after these bounds, uniformly in all parameters.

The old function is evaluated at the same arithmetic mean on every scale, so it factors out of the average. Apply (P4) at $\rho d_n\le\rho d/2$. The first term of (P13) uses $N_{\rho d_n}(f)\le M$. For the other terms use (P3), including the derivative in the old current slot and the sum over all spectator derivatives. We conclude that for a fixed $n$, summing over all new orders and all component and slot choices,
$$
              \sum_{\nu\,:\,d_\nu=d_n}N_{\rho d_n}(f_\nu)
                   \le C_0 (K^{-1/2}+\epsilon)\,2^{-n/2} M .       \tag{P19}
$$
The constant $C_0$ may depend on the chosen $\rho$ and is independent of $K,\epsilon,n,m,J,\kappa$. Indeed the new weights contain only the cutoff and signs, with the exchange coefficients absorbed into the current slot. In particular the number of spectator slots does not enter this estimate.

Choose $K$ large and $\epsilon$ small so that
$$
           C_0(K^{-1/2}+\epsilon)
                    \sum_{n\ge0} 2^{-n/2}<1/4 .
$$
Now $\lambda>0$ is fixed. By continuity there exists $0<\beta<1/4$ such that
$$
      C_0(K^{-1/2}+\epsilon)\lambda^{-\beta}
                    \sum_{n\ge0}2^{-n(1/2-\beta)}\le1/2 .
$$
Equations (P17) and (P19) give the contraction
$$
          \sum_\nu (d/d_\nu)^\beta N_{\rho d_\nu}(f_\nu)
                                     \le M/2 .                    \tag{P20}
$$

## 5. Iterating the replacement

Start at $d=R$ with $m=1$, $f=1$ and current component $a$, so $M=1$ and $B(f)=\sum_x J_x^a$. Iterate (P18) on every node with $d\ge H$. There are finitely many children per node by (P15), and every child has $d_\nu\le\lambda d$, so the depth is $O(\log R)$. Actual spacings remain at least $H_0$ and each node has $O(1+\log R)$ slots. All weights are compactly supported in relative coordinates by induction since the new triple has bounded diameter and its mean is an old coordinate.

By (P20) the sum of $(R/d)^\beta N_{\rho d}(f)$ over **all** nodes of generation $h$ is at most $2^{-h}$. In particular the sum of the unweighted norms $M$ over the tree is at most two, and the sum over terminal nodes is at most $2(H/R)^\beta$. This estimates the full branching sum without a bound on the number of paths.

Solve (P18) for $B(f)$ at each node and substitute recursively. Sum the primitives with the resulting alternating signs into $P_R^{\rm tot}$. By (P6), (P18) and the preceding tree sums,
$$
 \|P_R^{\rm tot}\|\le C R,\qquad
 \left\|\sum_x J_x^a-iL_A P_R^{\rm tot}\right\|
                       \le C(R^{-1/8}+R^{-\beta/2}).               \tag{P21}
$$
Every term of the primitive has $O(1+\log R)$ occupied sites. Hence (P5) allows $L_A$ to be replaced by $L$ at an extra cost $C (1+\log R)R e^{-cA}$. The full $\mathcal J^a$ differs from the truncated vector by $O(e^{-cA})$ by orthogonality of the distance components. With $\eta=\beta/2<1/8$ this proves for all sufficiently large $R$
$$
              \|P_R^{\rm tot}\|\le C R,\qquad
              \|\mathcal J^a-iL P_R^{\rm tot}\|\le C R^{-\eta}.   \tag{P22}
$$
The primitive for each $R$ is in the finite-word core. Integrating its derivative and using unitarity therefore gives
$$
        \left\|\int_0^t e^{iuL}\mathcal J^a\,du\right\|
                             \le C(R+t R^{-\eta}).
$$
Taking $R=t^{1/(1+\eta)}$ proves (P1) with $\gamma=\eta/(1+\eta)>0$. A constant covers bounded times. This gives a subballistic power upper bound for each sharp time and, in particular, excludes a zero-frequency atom. It does not identify a sharp exponent.
