# Directional responses averaged over all log susceptibility levels

Consider the zero-field nearest-neighbour Ising ferromagnet on $\mathbb Z^3$ with one term $K_i\sigma_x\sigma_{x+e_i}$ per undirected bond, spins $\pm1$ and $K=\beta J$. Use the shape coordinates and critical graph of [Levels §1](../levels.md),
$$
 J(s)=(e^{s_1},e^{s_2},1),\qquad T(s)=-\log\beta_c(J(s)),\qquad
 f_u(s)=-\log b_{J(s)}(e^u),
$$
where $b_J(M)$ is the subcritical inverse temperature giving susceptibility $\chi=M>1$. Write
$$
 P(f)=(\partial_1 f,\partial_2 f,1-\partial_1 f-\partial_2 f),
 \qquad P_u=P(f_u),\qquad P_*=P(T).
$$
At the level $K=e^{-f_u(s)}J(s)$ one has
$$
 (P_u)_i=\frac{K_i\partial_{K_i}\chi(K)}
                  {\sum_j K_j\partial_{K_j}\chi(K)}.
$$
All these vectors are probability vectors wherever defined. In particular they are bounded independently of $u$. This follows from monotonicity and homogeneity of the level locations as in [Levels §1](../levels.md).

## 1. A fixed averaging rule

For Lebesgue almost every fixed shape $s$, with $H_N=\sum_{n=1}^N1/n$,
$$
 \boxed{\quad
 \lim_{N\to\infty}\frac1{H_N}\sum_{n=1}^N\frac{P_n(s)}n
 =\lim_{U\to\infty}\frac1{\log U}\int_1^U P_u(s)\,\frac{du}{u}
 =P_*(s).\quad}                                                     \tag{1}
$$
This specifies the levels and weights in advance and uses every integer log level in the first limit. [Levels §2](../levels.md) gave convergence of Cesàro averages on a selected subsequence. No existence of a thermal power or pointwise limiting response is needed in (1).

There is also a joint statement. Take a finite list of prescribed sequences $u_{a,n}$ with $a_0 n\le u_{a,n}\le a_1 n$ for fixed $0<a_0\le a_1<\infty$. Write $p_{a,n}=\nabla f_{u_{a,n}}$ and $p_*=\nabla T$, using the two shape coordinates. Then almost everywhere, for every $a,b$ in this list,
$$
 \frac1{H_N}\sum_{n\le N}\frac{p_{a,n}}n\longrightarrow p_*,
 \qquad
 \frac1{H_N}\sum_{n\le N}
       \frac{\det(p_{a,n}-p_*,p_{b,n}-p_*)}{n}\longrightarrow0 .       \tag{2}
$$
Thus persistent signed area between two response errors is excluded even if their separate averages vanish. These are signed estimates. They do not imply a decay rate for the mean absolute error.

**Curves.** For each prescribed locally Lipschitz curve $r\mapsto s(r)$ in shape space, both averages in (1) and the first in (2) hold for almost every parameter $r$ with the response replaced by
$$
 \frac{d}{dr} f_u(s(r))=\nabla f_u(s(r))\cdot s'(r)
 \quad\text{and the target by}\quad
 \frac{d}{dr}T(s(r)).
$$
The target is a derivative of the restriction. It exists almost everywhere by local Lipschitz continuity even on curves where the ambient gradient is unavailable. For $s(r)=(r,0)$ symmetry determines the other two entries from the first, giving the full averaged vector $(T_r,(1-T_r)/2,(1-T_r)/2)$ with $T_r=dT(r,0)/dr$. General curves give just the indicated projection. One may take countably many prescribed lists and, on any given parameter interval, countably many prescribed curves simultaneously.

## 2. Size and smoothness of the susceptibility graphs

On every compact shape square, uniformly for $u\ge1$,
$$
 0<f_u-T\le C e^{-u/2},\qquad
 \|D^2 f_u\|_\infty\le C e^{9u}.                                  \tag{3}
$$
The first bound follows from $\chi\le C(\beta_c-\beta)^{-2}$ in [Thermal (2)](../fixed-ratios/thermal.md). The level temperatures stay in a compact positive interval. Indeed $\beta_c$ is bounded above on the square, and the first level is bounded away from zero by comparison with the largest couplings on the square.

Here are details of the crude second bound. In a finite free box the second derivative $\partial_{K_i}\partial_{K_j}\chi$ is a sum over $z,a,b$ of joint third cumulants of
$$
 X=\sigma_0\sigma_z,\qquad Y=\sigma_a\sigma_{a+e_i},\qquad
 V=\sigma_b\sigma_{b+e_j}.
$$
Put $L=\max(\|z\|_\infty,\|a\|_\infty,\|b\|_\infty)$ and $Z=\max_i\xi_i(K)$ for the infinite-volume exponential lengths at the same couplings. We claim
$$
 |\kappa(X,Y,V)|\le C\exp[-L/(6Z)]\qquad(L\ge6).
$$
For two separated spin monomials $A,B$, their covariance in absolute value is bounded by the sum of the spin covariances across their supports. Indeed if $U,W$ sum the spins on the two supports, then $U\pm A,W\pm B$ are increasing. Add the two FKG inequalities with equal signs, then those with opposite signs. By Griffiths and the mass bound in [Levels §5](../levels.md), a cross pair at sup distance $d$ is bounded by $e^{-d/Z}$.

Join any two of the six sites at sup distance at most $L/6$. There are at least two components, since five steps of size $L/6$ cannot span distance $L$. Each bond stays in one component. If $0,z$ are separated, each moment involving $X$ in the cumulant expansion has an odd number of spin factors in the component of $0$. Split off this component, whose monomial has zero mean by spin flip. The covariance bound gives the claim. If $0,z$ are together, some component contains just one of the three variables, say $A$, with the others denoted by $B,C'$. Use
$$
 \kappa(A,B,C')=\operatorname{Cov}(A,BC')
 -\langle B\rangle\operatorname{Cov}(A,C')
 -\langle C'\rangle\operatorname{Cov}(A,B).
$$
Each covariance is across components. Both arguments allow repeated sites and cancellation of spin squares.

Summing over triples gives $C(1+Z)^9$, since the shell count is $O((1+L)^8)$. On a small closed subcritical box of couplings the upper corner gives a common summable majorant. Finite moments converge locally uniformly by uniqueness and compactness. Thus the second derivative passes to the limit just as for the first derivative in [Currents §4](../fixed-ratios/current.md). On the levels under consideration $1+Z\le C\chi$ by [Levels §5](../levels.md), and $0<\partial_{K_i}\chi\le 2\chi^2$. The radial derivative $\sum K_i\partial_{K_i}\chi$ is uniformly bounded below by a positive constant, using the variance $1-G(e_i)^2$ from a single bond and finite energy. Differentiate $\chi(e^{-f_u}J)=e^u$ twice. The first derivatives of $f_u$ are bounded, and the terms containing its second derivatives have precisely this radial coefficient. This proves (3). The same estimates with changed constants apply to restrictions on compact intervals of a $C^2$ curve by the chain rule.

## 3. Averaging proof and signed minors

Work on a fixed compact square or parameter interval with normalized Lebesgue measure. Let $E_j$ take the average on each dyadic cell of generation $j$. For a scalar derivative put $X_n=\partial f_{u_n}$ and $X_*=\partial T$, or use the restricted functions on an interval. For a pair of sequences on a square one may instead put
$$
 X_n=\det(\nabla f_{u_n},\nabla f_{v_n}),\qquad X_*=0.
$$
All level sequences here are between $a_0 n$ and $a_1 n$. Omit finitely many indices below the range of (3). First use only $C^2$ curves for the interval case. In both cases
$$
 \|E_j(X_n-X_*)\|_\infty\le C2^j e^{-a_0 n/2},
 \qquad
 \|X_n-E_jX_n\|_\infty\le C2^{-j}e^{9a_1 n}.                     \tag{4}
$$
The first inequality for a derivative follows by integrating over opposite faces using (3). For the determinant use
$$
 \det(\nabla f,\nabla g)
  =\operatorname{div}\big((f-g)(\partial_2g,-\partial_1g)\big).
$$
Here $\|f-g\|_\infty\le C e^{-a_0 n/2}$ and $\nabla g$ is bounded. The second estimate in (4) follows from the derivative bound for $X_n$ in (3) and the cell diameter.

Choose constants $\lambda,\Lambda$ with $0<\lambda\log2<a_0/2$ and $\Lambda\log2>9a_1$, and put $l_n=\lfloor\lambda n\rfloor$, $h_n=\lceil\Lambda n\rceil$. Equation (4) gives, for some $c>0$,
$$
 X_n=E_{l_n}X_*+D_n+O(e^{-cn}),\qquad
 D_n=(E_{h_n}-E_{l_n})X_n .
$$
The first term tends to $X_*$ almost everywhere by dyadic differentiation. The errors are uniformly small. It remains to average the bounded $D_n$ whose means on generation $l_n$ vanish.

Set $A_k=\sum_{2^k\le n<2^{k+1}}D_n/n$. These functions are uniformly bounded, constant on generation $\lceil\Lambda 2^{k+1}\rceil$ and of mean zero on generation $\lfloor\lambda2^k\rfloor$. Choose an integer $r$ with $\lambda2^r>2\Lambda$. Within each residue class of $k$ modulo $r$, the $A_k$ are pairwise orthogonal after discarding finitely many initial blocks. The squared $L^2$ norm of the average of the first $m$ remaining terms of a class is $O(1/m)$. Summability along $m=j^2$ gives almost sure convergence of those averages to zero. Boundedness fills the gaps between squares. Combining the classes and bounding the incomplete final block by a constant proves convergence after division by $H_N\sim\log N$.

For continuous $u$ use $l_u,h_u$ with the same formulas and integrate $D_u\,du/u$ over $[2^k,2^{k+1})$. The bounds and the orthogonality argument are unchanged. This proves (1) and the corresponding assertions for the derivatives and uncentered determinants. Expand the determinant of the two errors in (2) by bilinearity and use the convergence of the two derivative averages to obtain (2).

For a locally Lipschitz curve work on a compact subinterval. The first estimate in (4) still follows by the fundamental theorem of calculus. In the second, write $X_n(r)=\nabla f_{u_n}(s(r))\cdot s'(r)$ where $s$ is differentiable. On the generation $j$ interval $I$ containing $r$, freezing $s'$ at $r$ gives
$$
 |X_n(r)-E_jX_n(r)|\le C2^{-j}e^{9a_1 n}
       +\frac C{|I|}\int_I |s'(y)-s'(r)|\,dy .
$$
The extra term tends to zero at almost every $r$ as $j\to\infty$ by Lebesgue differentiation. At $j=h_n$ this adds an almost everywhere $o(1)$ to the decomposition, harmless under either averaging rule. The argument uses the same differentiability set of $s$ for every real $u$.

**Arbitrary prescribed levels.** Even without the linear growth restriction there is a strengthening of the convex hull conclusion in [Levels §2](../levels.md). For a finite list of Lipschitz level graphs $f_{a,n}$ converging locally uniformly to $T$ with a common Lipschitz bound, adjoin to their gradients all the numbers $\det(\nabla f_{a,n},\nabla f_{b,n})$, $a<b$. Almost everywhere the vector of repeated $\nabla T$ and zero minors belongs to the convex hull of the joint cluster points of this enlarged list. Indeed the divergence identity still holds distributionally by local mollification and strong local $L^2$ convergence of the mollified gradients. It gives weak-star convergence of all minors to zero by their uniform bound. For every rational linear functional, integrating over arbitrary measurable subsets of the square and using Fatou's lemma puts the target projection between the pointwise liminf and limsup almost everywhere. Use countability and separation in finite dimensions. The same convex weights must now match the gradients and all signed minors. For instance two joint error vectors $(v,w)$ and $(-v,-w)$ with $\det(v,w)\ne0$ could average to zero as gradients alone but cannot be the only joint cluster points on a set of positive area.

## 4. Why even stronger convergence and convexity would leave a gap

The following analytic example tests an inference about response functions. It is not an Ising model. In particular, no random-current representation is asserted. For $K_i\ge0$ put
$$
 y_i=\log(1+K_i),\qquad q=\sum_i y_i,\qquad
 g=2-\varepsilon\sum_i y_i^2,\qquad \varepsilon=1/100.
$$
For $q<1$ let $t=1-q$, $L=\log(1/t)$ and $X=t^{-g}$. Extend $F=1/X$ by zero on $q\ge1$. The response is symmetric, $X(0)=1$ and $\partial_iX(0)=2$. Since $1.99\le g\le2$ on $q<1$,
$$
 \frac{\partial_i X}{2X^2}
 =\frac{e^{-y_i}}2\,t^{g-1}(g-2\varepsilon y_i tL)
 \quad\text{lies between}\quad c X^{-1/2}\quad\text{and}\quad 1.
$$
All derivative ratios $\partial_iX/\partial_jX$ are bounded below by a fixed positive constant, using $0\le y_i\le1$ and $tL\le1/e$.

In fact **$F$ is convex in the couplings**. Take derivatives along any affine line and write $B=\sum_i (y_i')^2$. Then $q''=-B$, $|g'|\le2\varepsilon\sqrt B$ and $g''=-2\varepsilon\sum_i(1-y_i)(y_i')^2\le0$. Direct differentiation gives
$$
 \frac{F''}F
 =g(g-1)(q'/t)^2+gB/t
 +2(gL-1)g'q'/t+L^2(g')^2-Lg'' .
$$
Completing the square in $q'/t$ costs at most
$$
 \frac{(gL-1)^2(g')^2}{g(g-1)}
 \le 4\varepsilon^2(2L+1)^2 B
 \le 40\varepsilon^2 B/t ,
$$
using $tL^2\le1$. This is absorbed by $gB/t$. Both $F$ and its first derivatives tend to zero at $q=1$, so extending by zero preserves convexity along every line. In particular all susceptibility superlevel sets are convex.

For a fixed positive shape let $\beta_*$ solve $q(\beta_*J)=1$, and let $g_*=g(\beta_*J)$. The crossing is transversal and $t$ is comparable to $\beta_*-\beta$ just below it. Hence the susceptibility power of $X$ is $g_*$. At equal couplings $\sum_i y_i^2=1/3$ on the critical surface. For any unequal shape it is strictly greater, so the powers differ.

To quantify the cancellation, denote the log level and critical graphs of this example by $\widetilde f_u,\widetilde T$. On compact shape sets
$$
 \widetilde f_u-\widetilde T\asymp e^{-u/g_*},\qquad
 \|\nabla\widetilde f_u-\nabla\widetilde T\|
 \le C(1+u)e^{-u/g_*}.                                            \tag{5}
$$
Indeed $t=e^{-u/g}\le e^{-u/2}$ and $g-g_*=O(t)$ imply $\log t=-u/g_*+O(ut)$. The inverse map $(s,t)\mapsto-\log\beta$ is smooth down to $t=0$ by transversality. In these coordinates differentiation of $\log t=-u/g(s,t)$ gives $\|\nabla_s t\|\le C u t$ for large $u$, since $ut\to0$. This gives (5). Yet if $\widetilde w_u=\widetilde f_u-\widetilde f_{2u}$, then
$$
 \frac1u\log\frac{\widetilde w_u(s_1)}{\widetilde w_u(s_0)}
 \longrightarrow \frac1{g_*(s_0)}-\frac1{g_*(s_1)}.
$$
Thus even convexity of the reciprocal and exponential pointwise convergence of the responses can coexist with a nonzero limit in the [width test](../levels.md). Equations (1)–(2) give signed cancellations at fixed shapes. Transfer of the actual Ising powers still requires control relative to a vanishing scale.
