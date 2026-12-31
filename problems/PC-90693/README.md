# An exponential gain in the higher Ising responses from the sixth cumulant

Partial result · [3D Ising P3](https://openrsi.foundation/openrsi-physics/ising-3d/P3/) · PC-90693

## Statement

Consider a finite, nonempty ferromagnetic Ising graph with finite pair couplings, zero background field, and applied field $h\sum_i\sigma_i$. Alternatively use nearest neighbours on the simple cubic lattice in the free-box limit at fixed $0\le\beta<\beta_c$. For the pressure per spin $p$ write $\chi_j=p^{(j)}(0)$, $\chi=\chi_2$, $D_4=-\chi_4$, $a^2=2\chi/D_4$ and
$$
 A=\frac{\chi\chi_6}{D_4^2},\qquad x=\sqrt{A/4},\quad
 Q_n=\frac{(-1)^n\chi_{2n+2}}{(2n+1)!\,t_n\,\chi},\quad H_n=a^{2n}Q_n,
 \qquad t_n=[z^{2n+1}]\tan z .
$$
Thus $H_1=1,\ H_2=x^2$, with $x\ge1$. Define $q=1-1/x$ and let $\rho\in[0,1]$ solve
$$
 f(\rho)=q,\qquad f(s)=s\left(2+\frac34\log(1/s)\right),\qquad f(0)=0 .
$$
The function increases from zero to $2$. Write $S(d)=\sum_{k\ge0}(2k+1)^{-d}$. For $0\le u<1$ put
$$
 D_j(u)=\sum_{m\ge0}\binom{2j+1+m}{m}
 \frac{S(2j+2+2\lfloor m/2\rfloor)}{S(2j+2)} u^m,
 \qquad d_j(u)=D_j(u)-D_0(u).
$$
Here $D_j(u)$ always has an argument, to distinguish it from the fourth-cumulant constant. Let $u_\rho$ be the unique solution of $d_2(u_\rho)=\rho$. The parameters $x,q,\rho,u_\rho$ in the bound depend only on $A$.

**Theorem.** For every integer $n\ge3$,
$$
 \boxed{\displaystyle
 \frac{H_n}{x^n}\ \ge\ 1-\frac7{17}q+
 \underbrace{d_n(u_\rho)-\frac n2\rho}_{\mathcal E_n(\rho)} .} \tag{1}
$$
The added term is strictly positive if $A>4$. An elementary version, for the same orders, is
$$
 \mathcal E_n(\rho)\ge
 \frac12\left[(1+\rho)^{(n+1)/3}-1-\frac{n+1}{3}\rho\right]. \tag{2}
$$
For fixed $x>1$ the $n$th root of the full lower bound on $H_n$ in (1) tends to
$$
 x(1-u_\rho)^{-2}>x,\qquad
 (1-u_\rho)^{-2}=1+\rho/2+O(\rho^2)\quad(\rho\downarrow0). \tag{3}
$$

For $n\ge5$, (2) implies $\mathcal E_n(\rho)\ge(n+1)(n-2)\rho^2/36$ by Taylor's formula with nonnegative remainder after the quadratic term. In particular $H_n>x^n$ whenever $(n+1)(n-2)\rho^2>252q/17$ in that range. For example, at the purely illustrative input $x=201/200$ one has $\rho>1/2000$ since $\log(2000)<8$, so the strict crossing holds for every $n\ge599$. This example compares formulas without estimating the physical value of $x$.

Section 5 shows strict improvement after optimizing the mixed test over its full scale range and gives the resulting critical edge cap. Equation (8) below also sharpens the joint edge constraint and gives the best quadratic constant over finite graphs.

The bound without $\mathcal E_n$ is [Chen #14835, Theorem 1](https://github.com/Greninja933/pc-90693-ising-p3/blob/516a8c74895b411556deb5694b9247e444246f96/proof.md), following [He #14758](https://github.com/Greyyy-HJC/ising-3d/blob/f054294eb8ce3ae060891533cb0664f3861a4d3d/P3-hierarchy/proof.md) and [Yu #4769](https://github.com/OpenRSI-Foundation/physics-commons/issues/4769). Chen's Theorem 2 already implies an asymptotic restriction on the radius of convergence. A radius bound alone does not control a specified finite Taylor coefficient. Here the improvement holds for **every** order above the sixth response. The new step is to apply the two-deficit estimate inside the zero distribution, then measure the mixed-test remainder by convexity.

For comparison, log-convexity of the ordinary zero sums gives $H_n\ge(2x^2/5)^{n-1}/(3t_n)$. After division by $x^n$ this starts at $84x/85$ for $n=3$ and has successive ratios bounded by $153x/155$. Indeed $t_n/t_{n+1}$ decreases by log-convexity of the one-spin zero sums below, and $(2/5)t_3/t_4=153/155$. Thus for $1<x\le201/200$ this elementary bound lies below $1-7q/17$ at every $n\ge3$. At large $x$ it can be stronger. At $x=1$ the independent-spin example saturates (1).

In three dimensions any input $\liminf_{\beta\uparrow\beta_c} A\ge4+\varepsilon$ yields the corresponding lower bound on $\liminf H_n$ with $x=\sqrt{1+\varepsilon/4}$, separately for each $n$. Indeed $x^n(1-7q/17)$ increases and so does $\mathcal E_n$. Existing critical-gap work includes [#5929](https://github.com/OpenRSI-Foundation/physics-commons/issues/5929), [#8961](https://github.com/OpenRSI-Foundation/physics-commons/issues/8961) and [#13267](https://github.com/OpenRSI-Foundation/physics-commons/issues/13267). We use none of their numerical constants. This is a response inequality, with no improvement claimed for the critical sixth gap itself or a determination of the CFT spectrum.

## 1. Fourier tests and the choice of scale

Work first in volume $V$. Let $\alpha_i$ range over the positive Lee–Yang ordinates with repetitions and all periodic copies. Set $s_k=V^{-1}\sum_i\alpha_i^{-k}$. The paired product for $Z(h)/Z(0)$ gives $\chi=2s_2$, $D_4=12s_4$, $Q_j=s_{2j+2}/(t_js_2)$ and $t_j=2(\pi/2)^{-2j-2}S(2j+2)$ by taking one spin. See [Jiang–Newman, equation (25)](https://arxiv.org/pdf/2210.03602).

For $l>0$ put $\mu=(Vl^2s_2)^{-1}\sum_i\delta_{\alpha_i/l}$ and
$$
 L(s)=\log\frac{Z(ls)}{|Z(l(s+i\pi))|},\qquad
 I(W)=\frac{1}{Vl^2s_2}\int_{\mathbb R} W(s)L(s)\,ds .
$$
The triangle inequality implies $L\ge0$. Use
$$
 G_j(v)=\frac{v^{2j+2}}{4(2j+1)!t_j\sinh^2(\pi v/2)},\quad
 W_j(s)=\frac1{2\pi}\int_{\mathbb R}G_j(v)e^{ivs}\,dv,\quad
 F_j(y)=2\int_0^\infty G_j(v)\sinh((\pi-y)v)\,\frac{dv}{v}
$$
for $0<y<\pi$, and $F_j(y)=0$ for $y\ge\pi$. The Fourier identity of Yu and He is
$$
 l^{2j}Q_j=\int F_j\,d\mu+I(W_j). \tag{4}
$$
For clarity, a zero pair contributes $-K_y$ to $L$ with
$$
 K_y(s)=\frac12\log\frac{(s^2+(y+\pi)^2)(s^2+(y-\pi)^2)}{(s^2+y^2)^2}.
$$
The Fourier pairing of $K_y$ with $W_j$ is the integral of
$-G_j(v)[e^{-(y+\pi)v}+e^{-|y-\pi|v}-2e^{-yv}]/v$ on the positive half-line. Adding $y^{-2j-2}/t_j$ to this pairing gives $F_j(y)$ by Laplace integration. The logarithmic singularity at $y=\pi$ is locally integrable and the tail $K_y=O(y^{-2})$ for $y>2\pi$ is uniform in $s$ by a second difference. This proves (4).

Use $U_j=e_0-e_j$, $T_j=e_j+(j-1)e_0-je_1$, $J_n=T_n-\frac{n-\gamma}2T_2$, $\gamma=7/17$. For vectors of coefficients write $F[e_j]=F_j$, $W[e_j]=W_j$ and extend linearly. Chen's sections 2–3, reviewed in the appendix, give
$$
 W_0,\ W[U_1],\ W[U_2],\ W[T_2],\ W[J_n]\ \ge0,\qquad
 F[T_2],\ F[J_n]\ \ge0 . \tag{5}
$$
In particular (4) for $T_2$ at $l=a$ yields $x\ge1$.

From now on fix $l=a/\sqrt x$. Then $l^2Q_1=1-q$ and $l^4Q_2=1$. Consequently
$$
 q=\int F[U_1]\,d\mu+I(W[U_1]),\quad
 0=\int F[U_2]\,d\mu+I(W[U_2]),\qquad
 H_n/x^n-1+\gamma q\ge\int F[J_n]\,d\mu . \tag{6}
$$

## 2. Quantitative mass on the low side

Write $y_*=\pi/2$. One has $2F_j(y_*(1-u))=D_j(u)$ for $-1<u<1$, with the same series as above. Indeed expand $1/(4\sinh^2(\pi v/2))=\sum_{k\ge1}k e^{-k\pi v}$ in the integral. At order $m$ the positive odd denominator $2k-1$ acquires weight $k-(-1)^m(k-1)$, which equals 1 for $m$ even and $2k-1$ for $m$ odd. The last unpaired boundary term in the partial sum through $k=N$ is $O(N^{-2j-1-m})$. Each coefficient can be obtained under the integral by domination on compact $u$ intervals. Thus all $F_j(y_*)=1/2$. The probability measures with densities $4G_j(v)\sinh(y_*v)/v$ differ by increasing powers of $v^2$. Since $\sinh((\pi-y)v)/\sinh(y_*v)$ decreases with $v$ for $y_*<y<\pi$ and increases for $0<y<y_*$, we have
$$
 0\le F[U_1]\le F[U_2]\quad(y\ge y_*),\qquad
 F[U_2]\le F[U_1]\le0\quad(y<y_*).
$$

Set
$$
 R=\int_{y<y_*}(F_2-F_0)\,d\mu,\qquad
 P=\int_{y\ge y_*} F[U_2]\,d\mu,\qquad I_j=I(W[U_j]).
$$
Equation (6) gives $R=P+I_2$ and $q\le P+I_1$. In particular
$$
 R\ge\rho . \tag{7}
$$
Here is why the tail estimate applies without a gap in the support. With $t=|\tanh s|$ one has $W[U_1]\le r(t)W[U_2]$ for $r(t)=7/10+(3/4)\log(1/(1-t^2))$. The measure giving $I_2$ has density at most 4 in $dt$ for $|s|\ge\pi/2$ (appendix). If $R=0$ both integrals vanish. For $R\ge11/30$ the conclusion follows from $f(11/30)>1$, since $e<30/11$. For $0<R\le11/30$ set $d=2R/9$ and $t_0=1-d$. Then $t_0\ge124/135$, $r(t_0)>1$ and $\operatorname{arctanh}(t_0)>\pi/2$ since $e^{22/7}<259/11$. Consequently
$$
 \begin{aligned}
 q&\le r(t_0)R+4\int_{t_0}^1(r(t)-r(t_0))\,dt\\
 &\le r(t_0)R+3d-\tfrac34 d^2\\
 &\le R\left(\frac34\log\frac1R+
 \frac{41}{30}+\frac34\log\frac94+
 R\left(\frac{3}{4(9-R)}-\frac1{27}\right)\right)\le f(R).
 \end{aligned}
$$
Indeed $\int_{t_0}^1\log((1-t_0)/(1-t))dt=d$ and $\log((1+t_0)/(1+t))\le-(t-t_0)/2$. Use $1-t_0^2=(4R/9)(1-R/9)$ and $-\log(1-R/9)\le R/(9-R)$. In the last line substitute $\log(9/4)<13/16$ and $R\le11/30$ in the increasing correction. This proves (7). The splitting refines Chen's section 5 by moving the cutoff and retaining the second logarithm in the tail integral.

## 2a. Joint edge inequality and its quadratic constant

Let $\theta$ denote the first positive Lee–Yang ordinate, or the subcritical radius in the bulk. As in Chen set $b=2\theta/\pi$, $X=b^2Q_1$, $Y=b^4Q_2=x^2X^2$. These are positive. At $l=b$ there are no zeros below $y_*$, so (4)–(5) and the signs in §2 imply $X,Y\le1$. Now $1-Y=P+I_2$ and $1-X\le P+I_1$. The proof just given, with $R$ replaced by $1-Y$, yields
$$
 \boxed{\,1-X\le f(1-Y),\qquad Y\le 1-(1-X)^2.\,}           \tag{8}
$$
The logarithmic coefficient $3/4$ is unchanged. The additive constant inside the parentheses has decreased from $5/2$ to $2$.

For the quadratic statement, the zero sum gives $Y/X=10\theta^2s_6/(\pi^2s_4)\le10/\pi^2<11/10$. Thus for $X\le9/10$ we have $Y\le X(2-X)$. Otherwise put $t=1-X$. For $0<t\le1/10$,
$$
 f(t^2)/t=t(2+\tfrac32\log(1/t))<1,
$$
by monotonicity on this interval and $\log 10<3$. Hence $1-Y>t^2$ by the first inequality. The case $t=0$ is immediate. The bulk statement follows by the same fixed-temperature convergence used in §4, including convergence of the first zero by [Jiang–Newman (37)](https://arxiv.org/pdf/2210.03602#page=6). The quadratic improvement from $4/25$ to $1$ also follows by this combination with Chen's original $5/2$ estimate and his zero-sum comparison. It is an optimized corollary of those inputs.

The constant $1$ cannot be raised over the **finite-graph class**. Take $m^5$ isolated spins and an $m$-site ferromagnetic path, $m\ge2$. For fixed $m$ let its coupling tend to infinity. The normalized partition function tends locally uniformly to $\cosh^{m^5}(h)\cosh(mh)$ by summing configurations, so the first ordinate tends to $\pi/(2m)$ by zero continuity around the simple nearest zeros and uniform nonvanishing on smaller closed disks. Derivatives at zero converge too. Thus
$$
 X\to\frac{m^5+m^4}{m^2(m^5+m^2)},\qquad
 Y\to\frac{m^5+m^6}{m^4(m^5+m^2)} .
$$
Both tend to zero with $m$. This gives a diagonal sequence of finite couplings with $(1-Y)/(1-X)^2\to1$. No sharpness on the simple cubic lattice is inferred.

## 3. Convexity of the retained remainder

For $0\le u<1$ the functions $d_j$ are strictly increasing for $j\ge1$. Indeed $S(p+2k)/S(p)$ increases with $p$ by log-convexity, and the binomial factors increase strictly with $j$ when $m\ge1$. Also $d_2(0)=0$ and $d_2(u)\to\infty$ by comparing $D_2(u)\ge(1-u)^{-6}/S(6)$ and $D_0(u)\le(1-u)^{-2}$. Thus $u_\rho$ exists uniquely.

**Convexity lemma.** The function $z=d_2(u)\mapsto d_n(u)$ is strictly convex for $n>2$. Its derivative at zero is $n/2$.

To prove this, put $w=y_*v$, $b=1+u$. Up to a positive row factor, the row $(D_j(0),D_j'(u),D_j''(u))$ is the integral against $w^{2j+1}dw/\sinh^2 w$ of
$$
 \big(\sinh w,\ w\cosh(bw),\ w^2\sinh(bw)\big).
$$
For $0<w_1<w_2<w_3$ the determinant of these last three functions evaluated at the three arguments is positive. In their power series the coefficient row at odd power $m$ is, up to the common factor $1/m!$,
$$
 (1,\ m b^{m-1},\ m(m-1)b^{m-2}).
$$
The determinant of any three rows of increasing odd degrees is positive. Divide the rows by $m b^{m-1}$ and use strict convexity in $m>0$ of $b^{1-m}/m$ for $b\ge1$ against the columns $1,(m-1)/b$. Generalized Vandermonde determinants on ordered positive arguments are positive, by factoring the smallest power and using strict convexity again. Cauchy–Binet on partial sums, then the limit with the $1,3,5$ term kept, proves the assertion.

Now integrate the determinant, multiplying by the positive determinant of the powers $w_i^{2j}$ for $j=0,2,n$ on the ordered region and by $\prod_i w_i\,dw_i/\sinh^2 w_i$. Multilinearity and permutation symmetry give the determinant of the three integrated rows up to their positive factors. The integrals converge for $b<2$. The first column is one, so this gives
$$
 d_2'(u)d_n''(u)-d_n'(u)d_2''(u)>0 .
$$
Finally $D_j'(0)=2j+2$. This proves the lemma.

Define $\mathcal E_n(z)=d_n(u_z)-nz/2$ for all $z\ge0$. It is strictly convex, vanishes at zero and has derivative zero there. On the low side,
$$
 2F[J_n](y)=\mathcal E_n(d_2(u))+\gamma F[T_2](y),\qquad u=1-y/y_* .
$$
The measure $\nu=\frac12{\bf1}_{y<y_*}\mu$ has mass at most one, since $F_0\ge1/2$ on this side and $\int F_0\,d\mu\le1$ by (4)–(5). Complete it to probability by adding mass at $u=0$. Then $\int d_2(u)\,d\nu=R$. Equations (5)–(7) and Jensen give
$$
 H_n/x^n-1+\gamma q\ \ge\ \int\mathcal E_n(d_2(u))\,d\nu
 \ \ge\ \mathcal E_n(R)\ \ge\ \mathcal E_n(\rho),
$$
proving (1).

## 4. Explicit bonus and limiting base

Put $B_{j,m}=\binom{2j+1+m}{m}$ and $p=(n+1)/3$. For $m\ge2$ the coefficient of $u^m$ in $d_n-nd_2/2$ is at least
$$
 \frac{1}{S(6)}(B_{n,m}-\tfrac n2 B_{2,m})
 \ \ge\ \frac12(B_{n,m}-p B_{2,m}).
$$
Indeed the $D_0$ coefficient enters positively, and the odd-sum factor for $D_n$ dominates that of $D_2$. The ratio $B_{n,m}/B_{2,m}$ increases with $m$. At $m=2$ the inequality $7B_{n,2}\ge(5n-3)B_{2,2}$ reduces to $14(n-2)(n-3)\ge0$. Hence the first bracket dominates $9/16$ times the second, which is positive, and $S(6)\le1+\int_0^\infty(1+2t)^{-6}dt=11/10<9/8$. The constant and linear terms cancel on forming the increments. Summation gives a lower bound of $\frac12[(1+z)^p-1-pz]$ at $z=(1-u)^{-6}-1\ge d_2(u)$. Monotonicity proves (2).

For fixed $u\in(0,1)$,
$$
 \frac{(1-u)^{-2n-2}}{S(2n+2)}\le D_n(u)\le(1-u)^{-2n-2}.
$$
Subtracting a fixed and a linear term does not change the exponential rate. Since $d_2'(0)=4$, this also proves (3). All constants and functions here come from elementary kernels. No simulation or bootstrap data enter.

For the simple cubic model use [Jiang–Newman, Propositions 1 and 3 and Theorems 1–2](https://arxiv.org/pdf/2210.03602) for fixed-order convergence, convergence of the first zero, and positivity of the bulk radius. One has $\chi\ge1$ by ferromagnetic correlations and $D_4\ge12/\pi^4$ since $Z(h)=e^{-Vh}P(e^{2h})$ with $\deg P=V$ and $P(1)>0$, giving $V$ zeros in the strip $0<\operatorname{Im}h<\pi$ counted with multiplicity. Thus every ratio in (1) has a valid bulk limit at fixed subcritical temperature. The critical input, if used, is taken afterwards. Equation (3) concerns the analytic lower bound as a function of order, and requires no exchange of limits.

## 5. Comparison after optimizing the scale

The simpler bound (1) uses $w=1$. The parameter in the mixed test can itself be optimized. In fact let $w>0$ and write
$$
 r_w=f^{-1}((1-w/x)_+),\qquad z_w=(w^2-1+r_w)_+,\qquad
 B_n(w)=1-(n+\gamma)/2+\gamma w/x+(n-\gamma)w^2/2 .
$$
Then at every order $n\ge3$,
$$
 H_n/x^n\ \ge\ w^{-n}\left[B_n(w)+\mathcal E_n(z_w)\right].       \tag{9}
$$
Indeed take $l=a\sqrt{w/x}$ in (4). The first two responses at that scale are $w/x,w^2$. With the low- and high-side quantities of §2 computed anew at this scale,
$$
 P+I_2=1-w^2+R,\qquad 1-w/x\le P+I_1 .
$$
The cutoff proof of (7) with $P+I_2$ as the mass parameter gives $P+I_2\ge r_w$, including the trivial case $w\ge x$. Hence $R\ge z_w$. The left side of the mixed test is $w^n H_n/x^n-B_n(w)$, and §3 lower bounds it by $\mathcal E_n(R)$. This proves (9), also in the subcritical limit by continuity at fixed $w$.

Dropping the bonus gives the direct arbitrary-scale consequence of Chen's $J_n$ test. For $x>1$ it already improves on the value at one. In fact $w^{n+1}$ times the derivative of $w^{-n}B_n(w)$ is
$$
 n(n+\gamma-2)/2-(n-1)\gamma w/x-(n-2)(n-\gamma)w^2/2 .
$$
It is strictly decreasing from a positive number and has values $\gamma(n-1)q>0$ at one and $(n-2)(n-\gamma)(1-x^2)/2<0$ at $x$. At its unique positive root, $z_w\ge w^2-1>0$. Thus (9) strictly improves even on the maximum over all uncorrected scales. The elementary version (2) holds at any $z\ge0$ by the same coefficient proof. Twice integrating the power's second derivative gives the smaller bonus $(n+1)(n-2)z^2/[36(1+z)]$, since $(1+t)^{(n+1)/3-2}\ge1/(1+z)$ for $0\le t\le z$. The rational examples in `opt.py` use this smaller bonus.

### Matching the logarithmic edge constraint

For $x>1$ let $\omega\in(\sqrt{19/30},1)$ solve
$$
 f(1-\omega^2)=1-\omega/x .
$$
The left minus right is positive at the lower endpoint by §2, negative at one and strictly decreasing throughout this interval since $f'\ge5/4$. By (8), $xX\le\omega$ (if $xX\le\sqrt{19/30}$ this is automatic). Thus the ratio $\theta^2D_4/(6\chi)$ is at most $\pi^2\omega/(12x)$. For the same $x>1$ this is strictly below the cap obtained with the previous constant $5/2$, since increasing the constant moves the root strictly to the right. In particular any input $\liminf A\ge4+\varepsilon$ yields the corresponding upper limit with $x=\sqrt{1+\varepsilon/4}$, by continuity and monotonic decrease of $\omega(x)$.

Let $L_n$ be the supremum of the right side of (9) over $\omega\le w\le1$. Then
$$
 \lim_{n\to\infty}(x^n L_n)^{1/n}=x/\omega .
$$
For fixed $w\in(\omega,1]$, $z_w>0$. Section 4 gives a root of at least $1/w$ for this term before multiplying by $x$, since the bonus grows exponentially and $B_n$ is at most linear. Take $w\downarrow\omega$ after the lower limit. For the reverse bound,
$d_2(u)\ge(1-u)^{-4}-1$. The linear coefficients agree. At each $m\ge2$, the coefficient is at least $B_{2,m}/S(6)-B_{0,m}\ge B_{1,m}$ by §4 notation, since $B_{2,m}/B_{1,m}\ge21/10$, $B_{0,m}/B_{1,m}\le3/10$ and $S(6)\le11/10$. Also $r_w\le1-\omega^2$. Hence
$$
 (1-u_{z_w})^{-2}\le\sqrt{1+z_w}\le w/\omega.
$$
Use $\mathcal E_n(z_w)\le D_n(u_{z_w})\le(w/\omega)^{n+1}$ and $|B_n(w)|\le Cn$ on the compact interval. This bounds $L_n$ by $(Cn+1/\omega)\omega^{-n}$. This rate concerns the family of analytic lower bounds, with no claim that the actual response has this exact growth rate.

## Appendix. Inputs from the prior Fourier bounds

For readability these are derivations of the earlier test signs and tail bounds used above. The test family and its Fourier estimates are due to [He, sections 2–3](https://github.com/Greyyy-HJC/ising-3d/blob/f054294eb8ce3ae060891533cb0664f3861a4d3d/P3-hierarchy/proof.md) and [Chen, sections 2, 3 and 5](https://github.com/Greninja933/pc-90693-ising-p3/blob/516a8c74895b411556deb5694b9247e444246f96/proof.md).

### Remainder signs

For either $T_2$ or $J_n$ the combined multiplier $G$ has, after removing the common positive factor $v^2/(4\sinh^2(\pi v/2))$, a polynomial in $v^2$ positive at zero, with positive leading term and nonpositive interior coefficients. The integral and derivative of the associated remainder at $y_*$ vanish by the series for $D_j$. Hence the polynomial must be negative somewhere, and Descartes' rule gives exactly two positive sign changes $v_1<v_2$. For $0<y<\pi$, $y\ne y_*$, take the determinant with rows $\sinh(y_* v)$, $v\cosh(y_*v)$, $\sinh((\pi-y)v)$ evaluated in the columns $v_1,v_2,v$. It has signs $+,-,+$ as $v$ increases across the two roots. In fact the ordered positive-argument kernel $\sinh(rt)$ has positive minors of order three by the power series and generalized Vandermonde argument of section 3. Coalescing two consecutive row arguments by a difference quotient preserves positivity, since the powers $1,3,5$ have a strictly positive confluent determinant. Moving the last row into increasing order needs zero or two swaps. The last cofactor is positive since $v\coth(y_*v)$ increases. Integrating the last column against $2G(v)\,dv/v$ proves both remainder signs, including the zero values outside the interval.

### Fourier signs

Let $K(s)=\tfrac12\operatorname{sech}^2s$. Its transform $\pi v/(2\sinh(\pi v/2))$ follows by the beta integral. Hence $W_0=\pi^{-2}K*K$ and $W_j=(-1)^jW_0^{(2j)}/((2j+1)!t_j)$. Under the density $K(z)K(s-z)/(K*K)(s)$ put $R_0=\tanh^2 z$, $m=\mathbb E R_0$, $v_0=\mathbb E[R_0(1-R_0)]$. Two and four differentiations give
$$
 W_1/W_0=1-3m,\qquad W_2/W_0=1-\tfrac{15}2v_0 .
$$
The density after symmetrization in $r=|\tanh z|$ is proportional to
$(1-r^2)\sum_{k\ge0}(2k+1)t^{2k}r^{2k}$, $t=|\tanh s|$. The component with $j=2k+1$ has means $j/(j+4)$ and $4j/((j+4)(j+6))$ for $m,v_0$. Thus $m\ge1/5$, $7v_0\ge1-m$. The two $U$ signs follow directly and $W[T_2]/W_0=(15/2)(\mathbb E R_0^2-m/5)\ge0$.

For $n\ge3$ the bound $|W_n|/W_0\le4/17$ follows on splitting $n$ derivatives onto each factor. The ratio is at most $\|P_n\|_{\infty,[-1,1]}^2/((2n+1)!t_n)$ with $P_0=1$, $P_{n+1}=(1-r^2)P_n'-2rP_n$. For $n=3,4$ the extrema of $16r-24r^3$ and $16-120r^2+120r^4$ have absolute values at most $8,16$. For $5\le n\le10$ the largest absolute Bernstein coefficients on $[0,1]$ suffice by parity. The included verifier checks these finite rational bounds.

For $n\ge11$ use $\|P_n\|_\infty\le(n+1)!$. To see this write $p=(1+r)/2$, $P_n=2^n(1-p)^nE_n(-p/(1-p))$. Substitution gives $E_0=1$ and
$$
 E_{n+1}=(1+(n+1)z)E_n+z(1-z)E_n'.
$$
These polynomials are monic, have symmetric coefficients by the recurrence, and $E_n(1)=(n+1)!$. All roots are negative and simple by induction, since $z(1-z)E_n'$ alternates in sign on the old roots, with the endpoint signs at $-\infty$ and zero supplying the outer roots. Factor $E_n(z)/E_n(1)=\prod_i(1-p_i+p_i z)$ with $0<p_i<1$. Symmetry gives $\sum_i p_i=n/2$. After substitution each absolute factor including $1-p$ is bounded by $(1-p_i)(1-p)+p_i p$. Their mean is $1/2$, proving the bound by AM–GM and continuity. At $n=11$ the squared factorial ratio is below $4/17$. Consecutive ratios are at most $(25/8)(n+2)^2/((2n+2)(2n+3))<1$ for $n\ge11$, since $t_n/t_{n+1}\le(\pi^2/4)(1+1/(2n+1))<25/8$.

Now $c=(n-\gamma)/2\ge22/17$, so
$$
 W[J_n]/W_0\ge -21/17+3\gamma m+(15/2)c v_0
 \ge (15c/14-21/17)(1-m)\ge0 .
$$

### Tail comparison

Writing $z=t^2$, the symmetrized expansion above gives
$$
 \pi^2 W[U_2]/K=\sum_{k\ge0} b_k z^k=:B(z),\qquad
 \pi^2 W[U_1]/K=\tfrac7{10} B(z)+\tfrac15 zB'(z),
 \qquad b_k=\frac{60(2k+1)}{(2k+3)(2k+5)(2k+7)} .
$$
The partial sum before $k$ is $C_k=4k(4k+1)/((2k+3)(2k+5))\to4$, as is checked by subtraction. For $k\ge1$, $k^2 b_k\le(15/4)C_k$, whence $k b_k\le(15/4)\sum_{i<k} b_i/(k-i)$. Thus $B\le4$ and $zB'\le(15/4)B\log(1/(1-z))$, proving the ratio bound in section 2.

For $|s|\ge\pi/2$, let $v=\pi^2/(s^2+y^2)$. Then
$$
 e^{2K_y(s)}=1-2v+(1+4s^2/\pi^2)v^2\ge1-2v+2v^2\ge e^{-2v}.
$$
Consequently $L(s)\le \pi^2Vl^2s_2$ there. The pushforward of $K(s)\,ds$ under $|\tanh s|$ is $dt$, so the contribution to $I_2$ in the tails indeed has density at most 4.

### Verification scope

Run `python -B verify.py` using the Python standard library. The verifier checks finite coefficient arithmetic, several exact small ferromagnetic graphs and an upper estimate for the full right side of (1) on those examples. The general argument and thermodynamic step require mathematical review.

An independent check, `python -B check_edge.py`, enumerates the 729 labelled four-spin graphs with each $e^{2K_e}$ equal to 1, 2 or 7. It reduces them to 66 absolute magnetization laws, derives the series by formal division of the partition-function derivative, and brackets the nearest zero through a quadratic in $\cos(2\theta)$. The 924 order-and-law tests for $3\le n\le16$ and both edge inequalities pass. Floating-point trial endpoints are checked by rational inequalities. Run with assertions enabled.

The three standard-library scripts check the coefficient comparisons, finite-graph response and edge examples, and the optimized scalar comparison, respectively.

## Reproduction and review

Run from this directory with Python 3.14. These are supporting checks for expert review. They do not certify the infinite-volume arguments.

```text
python -I -B verify.py
python -I -B check_edge.py
python -I -B opt.py
```

[Recorded output](checks-run.txt) · [Research log](log.md) · [Redacted research trajectory](trace/README.md)
