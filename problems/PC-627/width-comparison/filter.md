# A power saving on intersections of narrow strips

Use the fixed positive couplings, subcritical susceptibility parameter $s$, axial lengths $\xi_i(s)$, correlation row $p_s=G_s/s$, two-current probabilities $A_s(x),P_{x,s}$ and forward law $L_s=\partial_s G_s$ of [Profile](profile.md). Put $d_s(w)=\max_i |w_i|/\xi_i(s)$.

**Claim.** There exist $\delta>0$ and $C<\infty$ depending at most on $J$ such that at all sufficiently large $s$ the following hold. For any two distinct axes $i,j$ and any $0<r\le(\log s)^{-12}$ for which $r\xi_i(s),r\xi_j(s)\ge1$,
$$
 \boxed{\quad
 \Pr\{|w_i|\le r\xi_i(s),\ |w_j|\le r\xi_j(s)\}
             \le C r^{1+\delta} .
 \quad}                                                       \tag{1}
$$
This holds under $p_s$, $L_s$ and every $P_{x,s}$, uniformly in $x\ne0$. Under each of the same laws, for $0<r\le(\log s)^{-12}$ without any restriction on the number of resolved coordinates,
$$
 \boxed{\quad
 \mathbb E\left[\frac{\mathbf1_{\{0<d_s(w)\le r\}}}{d_s(w)}\right]
              \le C r^\delta
 \quad}                                                       \tag{2}
$$
where the integrand is set to zero at zero.

In particular the mass on $0<d_s(w)\le r$ under the **normalized reverse law** $R_s(w)/T(s)$ is $O(r^\delta)$ for this range of $r$. Indeed [Profile (1)](profile.md) gives $R_s/T\le L_s/A_s$, and $1/A_s(w)\le1+2/d_s(w)$ by [Domination §3](../thermal-weight/domination.md). The same estimate remains true uniformly if $P_{x,s}$ is reweighted by $1/A_s(w)$ and then normalized. A bounded first inverse moment alone would not give these conclusions.

## 1. A squared distance and its change with the susceptibility

In this proof $s$ is the final level and $t$ denotes a running level. Temporarily suppress $t$. Use the forward mixture of roots $0,e_k$ with weights $J_k A(e_k)/\mathcal A$, and write $D$ for the conditional ordered sink law in uniform random order. Its displacement law is $L$. By [Domination (2)–(3)](../thermal-weight/domination.md),
$$
 D=\tfrac12(p\otimes q+q\otimes p)-F,\qquad F\succeq0,\quad
 F\mathbf1=0,\quad F_{uu}=p(u)q(u).
$$
Here $q$ denotes the mixture of the probability vectors called $r$ in Domination. The row $p$ at the first root is the same for each term. Realize $F_{uv}=p(u)p(v)\langle y_u,y_v\rangle$ by taking Gram vectors and dividing by $p(u)>0$. Then
$$
 \sum_u p(u)y_u=0,\qquad q(u)=p(u)\|y_u\|^2,\qquad
 D_{uv}=\tfrac12 p(u)p(v)\|y_u-y_v\|^2.                         \tag{3}
$$
The vector series converges absolutely by Cauchy–Schwarz and its squared norm is zero by the row sums.

For a nonnegative bounded even positive-definite filter $f$ with $f(0)=1$ define
$$
 m_f=\sum_w p(w)f(w),\qquad g_f=\sum_w L(w) f(w)/m_f.
$$
For fixed $f$,
$$
 -\partial_{\log t}\log m_f=1-g_f,\qquad
 0\le g_f\le\sum_u q(u)\frac{(p*f)(u)}{m_f}\le1 .            \tag{4}
$$
Indeed $\partial_t G_t=L_t$, the positive matrix $F$ has nonnegative pairing with $f(v-u)$, and $p*f$ is maximized at zero by positive definiteness of both factors. All derivatives of summable correlation sums used below are justified on compact subcritical intervals by the same positive derivative sum as for $\chi$, or by integrating $L_t$ first. Both the exponential axial filters and the triangular interval filters below are positive definite, by the geometric Fourier sum and by autocorrelation of an interval, respectively.

For the first moments below, on any compact interval $I\subset(1,\infty)$ let $G_+$ be the row at its upper endpoint. Dropping the disconnection indicator and using continuity and strict positivity of the three $A_t(e_k)$ gives
$$
 D_t(u,v)\le C_I\sum_k[G_+(u)G_+(v-e_k)+G_+(v)G_+(u-e_k)].
$$
This exponentially summable majorant also controls the moments of the sink marginals, of $q_t$ and of the displacement. Thus the derivative sums for the following first moments converge uniformly on $I$.

For an axis $k$, write $H(t)=\mathbb E_{p_t}|w_k|\le2\xi_k(t)$ by the plane tail [Growth (G2)](../layer-comparison/growth.md) at $\xi_k\ge1$. Apply the bound in (4) before dividing by $m_f$ with $f(w)=e^{-h|w_k|}$. Subtract from one, divide by $h$ and take $h\downarrow0$. We obtain
$$
 \mathbb E_L |w_k|\ge\mathbb E_{p\otimes q}|u_k-v_k|
      \ge \mathbb E_q\max(H(t),|v_k|).
$$
Indeed for fixed $v$ the inner mean is at least $|v_k|$ by Jensen and at least its value at $v=0$ by convexity and symmetry. Since $\partial_{\log t} H(t)=\mathbb E_L |w_k|-H(t)$, on any interval $[t_0,s]$ with all lengths at least one,
$$
 \int_{t_0}^s\mathbb E_{q_t}\left(\frac{|u_k|}{\xi_k(t)}-2\right)_+\,d\log t
 \le \int_{t_0}^s \frac{dH(t)}{\xi_k(t)}
 \le 2+2\log\frac{\xi_k(s)}{\xi_k(t_0)}.                        \tag{5}
$$
The last inequality is integration by parts, using continuity and monotonicity of $\xi_k$ by [Planes](../fixed-ratios/planes.md). These statements require no derivatives of the lengths.

## 2. Two overlapping sets of layers

In this section all lengths are at $t$. Fix $i\ne j$ and put
$$
 d_*(u)=\max(|u_i|/\xi_i,|u_j|/\xi_j),\quad
 U=\{d_*\le\rho\},\quad A=\{\rho<d_*\le B\},\quad E=\{d_*>B\}.
$$
Take $B\ge4$, a fixed lower filter scale $0<h_0<1$, and $0<\rho<h_0/16$. For $h_0\le h\le1$ put $f_{k,h}(w)=e^{-|w_k|/(h\xi_k)}$, $m_{k,h}=m_{f_{k,h}}$, $g_{k,h}=g_{f_{k,h}}$. At large enough $t$,
$$
 c h\le m_{k,h}\le3h,\qquad k=i,j.                              \tag{6}
$$
The lower bound follows by summing the plane lower bound $\frac12 B_k e^{-|n|/\xi_k}/t$ for $|n|\le h\xi_k$, using $B_k/t\ge1/(3\xi_k)$. The upper bound uses the plane maximum $1/\xi_k$ and the geometric sum.

For each $k=i,j$ we have
$$
 g_{k,h}\ \ge\ q(U)-\epsilon+
 \frac{\sum_{u,v\in A}D_{uv} f_{k,h}(u-v)}{m_{k,h}}            \tag{7}
$$
where $\epsilon=C_{h_0}(\rho+\sqrt{p(U)})$. Indeed retain also the two cross terms $u\in U,v\notin U$ and their reversals. Expanding (3), their combined numerator is at least
$$
 q(U)\big[e^{-\rho/h_0}m_{k,h}-p(U)\big]-2\sqrt{p(U)}.
$$
Here $f_{k,h}(u-v)\ge e^{-\rho/h_0}f_{k,h}(v)$, and the mixed inner products are bounded by Cauchy–Schwarz. Use (6) and $p(U)\le 2\rho+1/\xi_i$.

There is a constant $0<\theta\le1$ depending on $B,J$ alone such that if $p(A)\ge1/2$ then
$$
 \frac{g_{i,h}+g_{j,h}}2\ \ge\ q(U)-\epsilon+
             \theta\big[q(A)-4p(U)-4q(E)\big].                 \tag{8}
$$
In particular the coefficient $\theta$ is independent of $h_0,\rho$. We detail the estimate that ensures this independence.

For each $u,v\in A$ choose the set of all intermediate points $z$ in the full three-dimensional box $|z_l|\le B\xi_l$ satisfying
$$
 |z_i-u_i|\le h\xi_i,\qquad |z_j-v_j|\le h\xi_j,\qquad
 |z_i|>\rho\xi_i .
$$
All lie in $A$. Each of the first two coordinate intervals after clipping at the box has length at least $h\xi_k$. Removing the central strip in the first one costs at most $2\rho\xi_i+1$ sites. Thus at large $t$ the set has at least $c_B h^2\prod_l\xi_l$ sites. By [Profile (5)](profile.md) its $p$-mass is at least $c_{B,J} h^2$. Average
$$
 \|y_u-y_v\|^2\le2\|y_u-y_z\|^2+2\|y_z-y_v\|^2
$$
over this set with weights proportional to $p(z)$, then sum with weights $p(u)p(v)$ on $A^2$. For the first term sum out $v$ using $p(|v_j-z_j|\le h\xi_j)\le3h$ and use $\mathbf1_{\{|z_i-u_i|\le h\xi_i\}}\le e f_{i,h}(u-z)$. The second term uses the reverse order. By (3) and (6) the result gives
$$
 \sum_{u,v\in A}p(u)p(v)\|y_u-y_v\|^2
 \le C_{B,J}\sum_{k=i,j}
 \frac{\sum_{u,v\in A}D_{uv} f_{k,h}(u-v)}{m_{k,h}} .
$$
The left side is $2p(A)q(A)-2\|\sum_{u\in A}p(u)y_u\|^2$. By centering in (3), the squared norm is bounded by $2p(U)q(U)+2p(E)q(E)\le2p(U)+2q(E)$. This proves (8).

## 3. Averaging the filter scales

Here the filters $f_{k,h}$ adapt to the lengths at each running level. Denote averages over $h\in[h_0,1]$ with normalized measure $d\log h/\log(1/h_0)$ by a bar. For any given $\eta>0$, choose $h_0$ sufficiently small. Then for $t_0$ sufficiently large and $s\ge t_0$,
$$
 \int_{t_0}^s(1-\bar g_k(t))\,d\log t
 \ \ge\ (1-\eta)\log\frac{\xi_k(s)}{\xi_k(t_0)}-C .
 \tag{9}
$$
Indeed the logarithmic differential of $m_{k,h}$ is
$$
 d\log m_{k,h}=(g_{k,h}-1)d\log t+
  (\partial_{\log h}\log m_{k,h})\,d\log\xi_k(t).
$$
This chain rule for continuous monotone lengths follows by applying the ordinary first-order expansion in the two variables $\log t,\log(h\xi_k)$ along partitions. On compact intervals the partial derivatives are continuous by exponential summability and continuity of the correlation derivatives as in [Currents §4](../fixed-ratios/current.md). By (6) the average coefficient of $d\log\xi_k$ is at least $1-\log(3/c)/\log(1/h_0)$. The change of $\log m_{k,h}$ across the two endpoints is bounded by $\log(3/c)$. This proves (9).

## 4. Contraction of a fixed narrow rectangle

Fix a radius as in (1). Write $N=\log s$ and $b=\frac13\log(1/r)$. Since $\xi_k(s)\le s$, we have $4\log N\le b\le N/3$. Take $t_0$ such that
$$
 D_k=\log(\xi_k(s)/\xi_k(t_0))\quad(k=i,j),
       \qquad \max(D_i,D_j)=b.
$$
Such a choice exists by continuity, and both $\xi_i(t_0),\xi_j(t_0)\gtrsim_J s^{1/6}$ since $\min_k\xi_k(s)\gtrsim_J\sqrt s$ by [Planes §5](../fixed-ratios/planes.md). In particular $t_0\to\infty$ uniformly. Write $\int$ in the rest of this section for integration from $t_0$ to $s$ in $d\log t$.

Choose a fixed $B$ large enough that $\int q(E)\le(4+4b)/(B-2)\le b/32$ by (5) at large $s$ and $p(E)\le1/8$ throughout by the plane tail. Fix $\theta$ as in (8), set $\eta=\theta/100$, then choose $h_0$ for (9). Take $\rho=N^{-2}$. Thus $p(U)=O_J(N^{-2})$ and $\epsilon=O_{h_0,J}(N^{-1})$ uniformly, so $\int\epsilon=O(1)$ and $p(A)\ge1/2$. For the axis attaining $b$, (7) and (9) yield
$$
 \int q(U^c)\ \ge\ (1-\eta)b-O(1).
$$
It follows that
$$
 \int [q(A)-4p(U)-4q(E)]\ge b/2 .                             \tag{10}
$$

Set $\ell_k=r\xi_k(s)$ for $k=i,j$ and take the **fixed** filter
$$
 f(w)=\prod_{k=i,j}(1-|w_k|/n_k)_+,\qquad n_k=\lceil 2\ell_k\rceil.
$$
It is at least $1/4$ on the desired rectangle. Throughout $[t_0,s]$, $n_k/\xi_k(t)\le3r e^b=3r^{2/3}$. Suppose $m_f(s)\ge r^{1+\delta}$ with $\delta=\theta/24$. By (4) the same lower bound holds for $m_f(t)$. For $u\notin U$,
$$
 (p_t*f)(u)\le C N^2 r^{4/3}.
$$
Indeed if $|u_i|>\rho\xi_i(t)$, then $f(u-v)>0$ requires $|v_i|\ge \rho\xi_i(t)/2$ since $3r^{2/3}\le3N^{-8}$. At fixed $v_i,v_j$ the two-coordinate mass of $p_t$ is at most $1/[(1+|v_i|)\xi_j(t)]$ by coordinate monotonicity and the $j$-plane maximum. Sum over the two intervals of lengths at most $2n_i,2n_j$. Interchange $i,j$ for the other case. Dividing by $m_f$ gives an upper bound $C N^2 r^{1/3-\delta}\le C N^{-3/2}$, uniformly in $r,t$. Hence (4) gives $g_f\le q(U)+C N^{-3/2}$ throughout for large $s$.

Combine this inequality with (8) averaged over $h$, (9) for the two axes, and (10). We obtain
$$
 \begin{aligned}
 \log\frac{m_f(t_0)}{m_f(s)}
 &=\int(1-g_f)\\
 &\ge (1-\eta)(D_i+D_j)/2+\theta b/2-O(1)\\
 &\ge\min(D_i,D_j)+\theta b/4
 \end{aligned}
$$
for large $s$. Yet the plane maxima give $m_f(t_0)\le6r\exp(\min(D_i,D_j))$. This gives $m_f(s)\le6 r^{1+\theta/12}$, a contradiction at large $s$, and proves (1) for $p_s$. By [Domination (4)](../thermal-weight/domination.md) the other laws cost at most a factor two since the row mass of a translated rectangle is maximal at zero by coordinate monotonicity.

## 5. Inverse moments on the small scales

Divide $0<d_s(w)\le r$ into shells $(a/2,a]$ starting with $a=r$ and halving. When at least two coordinates have $a\xi_k(s)\ge1$, (1) bounds the contribution per shell by $C a^\delta$. With exactly one such axis $k$, the box is an axial segment. Its $p_s$ mass, including zero, is at most $3a\xi_k(s)/s$ since $G_s\le1$. The same upper bound times two applies to the other laws by [Domination (4)](../thermal-weight/domination.md). Thus this shell costs at most $12\xi_k(s)/s\lesssim_J s^{-5/98}$ by [Growth (G1)](../layer-comparison/growth.md). This is $O(a^\delta)$ since $a\ge1/s$ and $\delta\le1/24<5/98$. With no such axis the shell is empty. Sum the geometric series to obtain (2).

As a consequence, for $0<\gamma<\delta$,
$$
 \mathbb E\left[\mathbf1_{\{w\ne0\}}d_s(w)^{-1-\gamma}\right]
 \le C_{J,\gamma}(\log s)^{12\gamma}.
$$
Below $(\log s)^{-12}$ use (2) on successive dyadic shells. Above this cutoff take out $(\log s)^{12\gamma}$ and use the uniform first inverse moment in [Domination §3](../thermal-weight/domination.md). This excludes a spatial core of radius $(\log s)^{-12}$ as a source of nonvanishing reverse mass. [Uniform](uniform.md) extends this estimate to all radii. The comparison between different shapes remains open.
