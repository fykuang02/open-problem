# A strict critical-temperature gap from a Laplacian comparison

Consider the zero-field Ising model with one term $K_e\sigma_x\sigma_y$ per undirected edge $e=xy$. For the two identifications $P_0,P_1$ in [the cell computation](../layer-comparison/cell.md), let $A=(a,d,w)$ and $B=(c,b,w)$ with all five numbers positive. Write
$$
 \epsilon=2c/a-1,\qquad H(k,d)=2d+k/2+\sqrt{k^2/4+4d^2}.
$$
If $\epsilon>0$ and either of the following tests holds, then
$$
\begin{array}{ll}
 P_0: & b\ge H((2+1/\epsilon)a,d),\\
 P_1: & b\ge\max\{H(a,d),\,a(1/\epsilon+1-\epsilon)/2\},
\end{array}
\qquad\Longrightarrow\qquad
 \boxed{\ \beta_c(B)<\beta_c(A).\ }                              \tag{1}
$$
This includes simultaneous equalities in the two bounds for $P_1$. It also holds if the third coupling of $B$ is raised, by monotonicity. In particular two separately normalized critical vectors cannot satisfy either test. We give a positive lower bound on the gap in §4. The result concerns the location of the transition. It gives no comparison of exponents after retuning.

## 1. A Euclidean distance for the response

On any finite zero-field ferromagnet put $T=\sum_i\sigma_i$, $n=|V|$ and
$$
 G_{ij}=\langle\sigma_i\sigma_j\rangle,\qquad
 s_i=\langle\sigma_i T\rangle,\qquad
 r_{ij}=\operatorname{Cov}(\sigma_i\sigma_j,T^2).
$$
In particular $s_i\ge1$. For $\chi=\langle T^2\rangle/n$, the response to varying a single coupling $K_{ij}$ is $r_{ij}/n$. We allow $ij$ to be absent, in which case this means adding a coupling at zero.

For $W=\sum_i v_i\sigma_i$, the signed-field covariance inequality of [Ding, Song and Sun, Corollary 1.3](https://arxiv.org/pdf/2107.09243#page=2) gives
$$
 \sum_{ij}v_i v_j r_{ij}
 =\operatorname{Cov}(T^2,W^2)\le 2\langle TW\rangle^2 .           \tag{2}
$$
Indeed sum the pair inequalities over both endpoints and differentiate the variance of $T$ twice at its maximum under the tilt by $\exp(uW)$ at $u=0$. See also [the layer argument](../layer-comparison/order.md). By taking $v_i=z_i/s_i$, the symmetric matrix $d_{ij}=r_{ij}/(s_i s_j)$ has zero diagonal and nonpositive quadratic form on $\sum_i z_i=0$. It therefore consists of squared Euclidean distances. In detail, for an anchor $o$, the matrix $(d_{io}+d_{jo}-d_{ij})/2$ is positive semidefinite by subtracting $(\sum_i z_i)e_o$ from any coefficient vector $z$ in the preceding form. Its Gram vectors realize the distances.

On a transitive graph $s_i=\chi$ for all $i$. Thus we may choose vectors $v_i$ with $r_{ij}=\|v_i-v_j\|^2$. We will also need the general normalization in a graph where a single coupling is changed.

## 2. Weakening one bond

Assume the original model is transitive. For distinct $x,y,z$ write
$$
 g=G_{xy},\quad l=G_{yz},\quad k=G_{xz},\quad
 q=\langle T\sigma_x\sigma_y\sigma_z\rangle/\chi .
$$
Here $0\le g,l,k\le1$ and $0\le q\le g+l+k\le3$ by GKS and the four-point upper bound summed over the fourth site, as in [the current proof, §4](../fixed-ratios/current.md). In fact the following estimates only need $q\ge0$.

Change $K_{xy}$ by $\operatorname{arctanh} t$, where $-\tanh K_{xy}\le t\le0$. Use primes for the new model. Its measure relative to the original one has density $(1+t\sigma_x\sigma_y)/D$ with $D=1+tg$. Hence
$$
 s'_x=s'_y=\chi(1+t)/D,\qquad s'_z=\chi(1+tq)/D .
$$
In particular $1+tq>0$. The pair means are $(g+t)/D,(l+tk)/D,(k+tl)/D$ in the order $xy,yz,xz$. Differentiating these three ratios under a common auxiliary tilt by $\exp(\lambda T^2)$ at $\lambda=0$ gives
$$
\begin{aligned}
 D^2r'_{xy}&=(1-t^2)r_{xy},\\
 D^2r'_{yz}&=D(r_{yz}+t r_{xz})-t(l+t k)r_{xy},\\
 D^2r'_{xz}&=D(r_{xz}+t r_{yz})-t(k+t l)r_{xy}.
\end{aligned}
$$
Apply (2) at the changed coupling, with the auxiliary tilt removed. Multiplying $r'_{ij}/(s'_i s'_j)$ by the **same** positive factor $\chi^2(1+t)(1+tq)$ gives three squared distances
$$
\begin{aligned}
 A_1&=(1-t)(1+tq)r_{xy},\\
 A_2&=(1+tg)(r_{yz}+t r_{xz})-t(l+t k)r_{xy},\\
 A_3&=(1+tg)(r_{xz}+t r_{yz})-t(k+t l)r_{xy}.
\end{aligned}                                                     \tag{3}
$$

**Strict second difference.** Suppose $r_{xy}=r_{yz}=r$ and $K_{xy}\ge K_0>0$. Fix $0<u\le\min(\tanh K_0,1/18)$ and put $\delta=u/[2(1+2u)]$. Then
$$
 \|v_x-2v_y+v_z\|^2=4r-r_{xz}\ \ge\ \delta r .                   \tag{4}
$$
For $r=0$ this follows from the original distances. Otherwise $\lambda=r_{xz}/r\in[0,4]$ by the triangle inequality. The corresponding second difference after the change satisfies
$$
\begin{aligned}
 0\le (2A_1+2A_2-A_3)/r
 &=4-\lambda+t[2q-3+\lambda(2-g)+2g-2l+k]\\
 &\qquad +t^2[-2q+g(2\lambda-1)-2k+l].
\end{aligned}
$$
The linear coefficient at $\lambda=4$ is $5+2q-2g-2l+k\ge1$, and the quadratic coefficient is at most $8$. Taking $t=-u$ gives the upper bound $(1+2u)(4-\lambda)-u+8u^2$, proving (4).

**Incident pairs.** Suppose $\max_i\sum_{j\ne i}K_{ij}\le H_0$ and put $\kappa=1-\tanh H_0>0$. For distinct $x,z$ one has $k\le1-\kappa$ by conditioning on all spins except $\sigma_x$. If $K_{xy}\ge K_0$ and $0<u\le\min(\tanh K_0,\kappa/4,1/18)$ then
$$
 r_{xz}\ge \rho r_{xy},\qquad
 \rho=\min\{(\kappa/8)^2,u\kappa/2\}.                              \tag{5}
$$
This includes $K_{xz}=0$. For $r_{xy}>0$ and $r_{xz}/r_{xy}\le(\kappa/8)^2$, the original triangle inequality gives $r_{yz}/r_{xy}\ge(1-\kappa/8)^2\ge1-\kappa/4$. By $A_3\ge0$ at $t=-u$,
$$
 \frac{r_{xz}}{r_{xy}}
 \ge u\left[\frac{r_{yz}}{r_{xy}}-\frac{k-u l}{1-ug}\right]
 \ge u\left[1-\frac{\kappa}{4}-\frac{1-\kappa}{1-u}\right]
 \ge u\kappa/2.
$$
The other cases are immediate. The same bound holds trivially for $z=y$. Only the coupling on $xy$ needs a positive lower bound.

## 3. A higher difference controlled by both tests

Take the tori and identifications of [the cell computation](../layer-comparison/cell.md). In coordinates of the first torus the vertices are $(2u+r,y,z)$ of side lengths $(2N,N,M)$, with $N\ge4$ even, $M\ge3$, and $r=0,1$. The maps to the second torus of lengths $(N,2N,M)$ are
$$
 P_j(2u+r,y,z)=(u,2y+(r\mathbin{\oplus}(j u\bmod2)),z),
 \qquad j=0,1 .
$$
Use $y$-translation by one on the first torus, equivalently translation by two on the second, and denote its forward difference by $\Delta_y$. Pull both forms back to the first torus. The common group is generated by translations of $y,z$, the reflection $(x,y)\mapsto(1-x,-y)$ and the map $(x,y)\mapsto(x+2,(-1)^j y)$. The reflection sends the first two image coordinates $(u,v)$ to $(-u,1-v)$, and the last generator sends them to $(u+1,v)$ for $j=0$ or $(u+1,1-v)$ for $j=1$. The generators preserve each weighted graph and move between all vertices. Thus every linear interpolation is transitive.

For each test in (1) there is a size-independent $c_*>0$ with
$$
 \mathcal E_B(f)-\mathcal E_A(f)\ge c_* \|\Delta_y^2 f\|^2.          \tag{6}
$$
All norms here use counting measure, and $\mathcal E_J$ sums $J_e|f_i-f_j|^2$ over edges with no temperature factor.

For $P_0$ take $k_0=(2+1/\epsilon)a$ and $b_0=H(k_0,d)$. Put $f_r(u,y,z)=f(2u+r,y,z)$, $D=f_0-f_1$, $U=T_yf_0-f_1$ with $T_y$ the shift. The first-coordinate Young inequality in [the fixed-order proof](../layer-comparison/cell.md) leaves the lower bound
$$
\begin{aligned}
 &b_0(\|D\|^2+\|U\|^2)-k_0\|D\|^2-d(\|U-D\|^2+\|U-T_yD\|^2)\\
 &\qquad=\frac{b_0-2d}{2}
    \big(\|U+\alpha D\|^2+\|U+\alpha T_yD\|^2\big),
 \qquad \alpha=\frac{2d}{b_0-2d}.
\end{aligned}
$$
The identity uses $(b_0-2d)(b_0-2d-k_0)=4d^2$. Denote the sum in parentheses by $S$. Subtracting the two vectors gives $\|\Delta_y D\|\le\sqrt{2S}/\alpha$. Since $\Delta_y f_0=U-D$ and $\Delta_y f_1=U-T_yD$, differencing each once more bounds both $\|\Delta_y^2 f_r\|$ by $[2+(1+\alpha)\sqrt2/\alpha]\sqrt S$. Thus one can take $c_*=(b_0-2d)/(4[2+(1+\alpha)\sqrt2/\alpha]^2)$.

For $P_1$ use the normalized variables of [the alternating-order proof, (2)–(4)](../layer-comparison/cell.md). Keep $\bar b=b/a>1$ fixed. Lower $c/a$ to $(1+e)/2$ and raise $d/a$ to $d_0$, where
$$
 \bar b=(1/e+1-e)/2,\qquad
 d_0=\bar b(\bar b-1)/(4\bar b-2),\qquad L=1-e^2 .
$$
Both operations decrease the difference of normalized forms. At this boundary the four-dimensional Hermitian blocks $\mathcal L$ are positive semidefinite and for $t=4\sin^2(\phi/2)$, with $\phi$ dual to $y$, their determinants satisfy
$$
 \det\mathcal L
 \ge 4d_0^2t^2(L-2ed_0t)\ge 4d_0^2t^2e^2/L .
$$
These are exactly the determinant formula and its lower bound in that proof. Each block has operator norm at most $C=4[(1+e)/2+\bar b]$, since the positive difference is bounded above by the two-dimensional normalized $B$ form. Its smallest eigenvalue is at least $\det\mathcal L/C^3$. In the orthonormal pair coordinates the squared norm of $\Delta_y^2$ has multiplier $t^2$ on all four components. This proves (6) with $c_*=4a d_0^2e^2/(LC^3)$.

## 4. Integrating through the transition

Write $J(s)=(1-s)A+sB$ on the identified graphs, extending each edge list by zero, and set $K_e=\beta J_e(s)$. Put $\beta_*=\beta_c(A)$ and
$$
 W=\max\{a+d+w,c+b+w\},\quad
 K_0=\frac{\beta_*}{6}\min\{a,d,w,c,b\},\quad
 H_0=2\beta_* W .
$$
Use $u=\min(\tanh K_0,(1-\tanh H_0)/4,1/18)$ and the constants $\delta,\rho$ of (4)–(5). Throughout $1/3\le s\le2/3$, $\beta_*/2\le\beta\le\beta_*$, every edge of the union has strength at least $K_0$, with row sums at most $H_0$.

Let $r_y$ denote the response on a first-torus $y$ edge. This is constant over all such edges because the common group preserves that family and acts transitively on vertices, with translations in $y$. In particular successive edges on a $y$ line have the same response. Apply (6) coordinatewise to the embedding in §1. The finite-volume derivatives at fixed $\beta$ or fixed $s$ obey
$$
\begin{aligned}
 \partial_s\chi
 &=\frac{\beta}{n}\sum_{ij\ {\rm edges}}(B_{ij}-A_{ij})r_{ij}
 \ge\frac{\beta c_*}{n}\sum_x
       \|v_x-2v_{x+e_y}+v_{x+2e_y}\|^2
 \ge\beta c_*\delta r_y,\\
 \partial_\beta\chi
 &=\frac1n\sum_{ij\ {\rm edges}} J_{ij}(s)r_{ij}
 \le W r_y/\rho .
\end{aligned}
$$
Each sum over edges counts an unordered pair once. For the last bound apply (5) to each edge $ij$ with $x=i$, $y=j$ and $z=i+e_y$, where $e_y$ denotes the first-torus coordinate step. This gives $r_y\ge\rho r_{ij}$. Outside the middle third, $\partial_s\chi\ge0$ still holds by (6) and the embedding.

Choose
$$
 \eta=\min\{\beta_*/2,\ \beta_*c_*\delta\rho/(2W)\}.
$$
Starting at any $\beta_0\in[3\beta_*/4,\beta_*)$, hold $\beta$ fixed on the first and last thirds and decrease it with slope $-\eta$ on the middle third. The path remains in the indicated temperature interval. By the preceding bounds $\chi$ is nondecreasing along the whole path, so
$$
 \chi_{B,\mathrm{torus}}(\beta_0-\eta/3)
 \ \ge\ \chi_{A,\mathrm{torus}}(\beta_0).
$$
If $\beta_c(B)>\beta_*-\eta/3$, both endpoints are strictly subcritical. Take the tori to infinity at each fixed $\beta_0$ by [the uniform tail argument](../layer-comparison/order.md). The left side remains bounded by the infinite-volume $\chi_B(\beta_*-\eta/3)$ as $\beta_0\uparrow\beta_*$. The right side diverges by [the susceptibility level identity and bound](../fixed-ratios/current.md). This contradiction gives
$$
 \boxed{\ \beta_c(B)\le\beta_c(A)-\eta/3.\ }                        \tag{7}
$$
No infinite-volume regularity of the interpolating models was used.

## 5. Other symbols and the scope of the gap

Let $L_y=\Delta_y^*\Delta_y$ and write $m_j=\sum_\alpha\langle v^\alpha,L_y^j v^\alpha\rangle$ for the coordinate functions of the embedding. Then $m_1=nr_y$ and (4) gives $m_2\ge\delta m_1$. For $m_1>0$, weighting the spectral measure by $\lambda/m_1$ gives a probability on $[0,4]$ with mean at least $\delta$. Jensen's inequality yields $m_j\ge\delta^{j-1}m_1$ for every integer $j\ge2$. Thus a bound by any fixed positive multiple of $L_y^j$ in place of $L_y^2$ in (6) also suffices.

More generally, if the difference of forms dominates $q(L_y)$ where $q\ge0$ is continuous and positive on $(0,4]$, the same weighted measure has mass at least $\delta/8$ on $[\delta/2,4]$. The form summed over embedding coordinates is at least
$$
 m_1\,\frac{\delta}{8}\min_{\delta/2\le\lambda\le4}\frac{q(\lambda)}{\lambda}.
$$
This replaces $c_*\delta$ in §4 under the same symmetry and coupling hypotheses. The case $m_1=0$ is automatic. These arguments bound a local second difference from below. They do not imply linear growth of the squared distance over a long chain. The perturbation in (3) needs an actual positive bond to take $t<0$, so it cannot simply be iterated on doubled spacings.
