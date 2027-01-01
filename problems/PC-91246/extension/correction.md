# The next term in the optimal switching rate

Use the variables and equations of the [narrow-branch proof](shape/README.md). Fix any finite $M>0$. The following expansion is uniform for $0<H\le M$ as $a\downarrow0$.

Let $B=5H/4$, $L=\coth(H/2)-2/H$ and $y_0=\sqrt{B/L}$. Let $X,Y$ be independent variables with density $p(x)=He^{-Hx}/(1-e^{-H})$ on $[0,1]$. Define

$$
P=\frac L8+\frac12\,\mathbb E[(1-X-Y)|1-X-Y|],\qquad
T=\frac{3H^2}{4}\coth(H/4)-\frac{H^3}{16}\operatorname{csch}^2(H/4).
$$

The peak of the **exact** current satisfies

$$
a f_* = C_0(H)+C_1(H)\sqrt a+O_M(a),\qquad
C_0=\frac{5H}{8L},\qquad
C_1=\frac{y_0}{L}\left(P y_0^2-\frac{T}{y_0^2}\right).
\tag{1}
$$

In fact $a f_*$ has a smooth expansion in $\sqrt a$ through every fixed order. The leading coefficient satisfies $C_0=15/4+H^2/16+O(H^4)$. Since $P/H\to17/240$ and $T/H\to2$, we obtain $C_1(0)=127\sqrt{15/2}/80$. Indeed the derivative of the pair density at zero is $1-X-Y$ and the uniform-law integral of $|1-X-Y|^3$ is $1/10$.

## 1. Why the mixed Taylor coefficient drops out

With $j=2J$, put $S=4/(H-j)$ and $\mu=\tanh(H/4)+4/H$. Near $(r,\delta)=(0,0)$ the function $(S-\mu)/H$ extends smoothly through $H=0$. Indeed $g=j/H^3$ is smooth there, $H-j>0$ for $H>0$ at the corner, and $(S-4/H)/H=4g/(1-H^2g)$. The first derivatives computed in the narrow-branch proof give

$$
S=\mu-Lr-B\delta+P r^2+T\delta^2+U r\delta+O_M\big(H(r+\delta)^3\big).
\tag{2}
$$

The pure coefficients are proved below. At fixed shape $r\delta=a/b$ is constant, so $U$ disappears under $E=r\partial_r-\delta\partial_\delta$. The Taylor remainder obeys the same bound after applying $E$, by smoothness. Since $S$ is strictly increasing as a function of $j$, the stationary condition is $ES=0$.

Set $\eta=\sqrt{a/b}$ and $r=\eta y$, $\delta=\eta/y$. The stationarity equation divided by $H\eta$ extends smoothly to $\eta=H=0$ for $y$ in compact positive intervals. At $\eta=0$ its zero is $y_0$, with $y$-derivative $-2L/H$ bounded away from zero. The implicit function theorem gives

$$
 y=y_0+\eta\,\frac{P y_0^2-T/y_0^2}{L}+O_M(\eta^2).
$$

This describes the unique maximum from the narrow-branch theorem. Since $a f_*=y^2/(2b)$, it proves (1) and the smooth expansion. Smoothness here asserts Taylor formulas with remainders, without a convergence claim for an infinite series.

## 2. Computing the short-branch coefficient

In (4) and (7) of the narrow-branch proof, expand the kernel as $K_r=K_0+rK_1+r^2K_2+O(r^3)$ in operator norm, with
$$
K_1(y,z)=-(y-z)/4,\qquad K_2(y,z)=(y-z)|y-z|/8.
$$
Write $R=(I+HK_0)^{-1}$, $F=R1=Qp$, $D_0=HQ/4=\tanh(H/2)/2$ and $\bar p(y)=p(1-y)$. Then $R^*1=Q\bar p$. The two nonconstant terms through order two of $D(r)=(H/4)\int(I+HK_r)^{-1}1$ are
$$
rD_0^2 L+r^2\frac{H Q^2}{4}
\left(H^2\langle\bar p,K_1 R K_1 p\rangle-H\langle\bar p,K_2p\rangle\right).
$$
Inverting $D(r)$ in (7) yields
$$
P=D_0 L^2-4H\langle\bar p,K_1 R K_1 p\rangle+4\langle\bar p,K_2p\rangle.
$$
The function $u=R K_1p$ solves $u'+Hu=-1/4$ with $u(0)+u(1)=-L/4$, hence
$$
u=-1/(4H)+(1/(4H)-L/8)F .
$$
Using $\int y p(y)\,dy=(1-L)/2$ gives
$$
-4H\langle\bar p,K_1u\rangle=-L/8+D_0 L/H-D_0L^2/2.
$$
Since $D_0(L/2+1/H)=1/4$, the first two terms of $P$ sum to $L/8$. The last one is precisely the expectation in (1) multiplied by $1/2$.

## 3. Computing the long-branch coefficient

When $r=0$, $S$ equals $2\coth(H/2)$ minus four times the series in equation (8) of the narrow-branch proof. Put $k=2\pi n$, $z=H/2$, $R_k=(k^2+\delta^{-2})/(k^2+\delta^{-2}/2)$ and $\phi(x)=(3x^2+2)/(4(1+x^2)^2)$. The excess of that series over its value at $\delta=0$ is
$$
H\delta^2\sum_{k\ne0}\phi(k\delta)
\frac{k^2 R_k^2}{H^2+k^2R_k^2}\frac{4k^2}{H^2+4k^2}.
$$

First include $k=0$ with the product of the two fractions set to zero. Replacing the product by one gives a sum of $\phi(k\delta)$ equal to $5/(16\delta)+O(\delta)$ before multiplication by $H\delta^2$. This follows by the trapezoidal rule with integrable second derivative, since $\int_\mathbb{R}\phi(x)\,dx/(2\pi)=5/16$. For the difference, the absolute error in the product is bounded by $C_M/(1+k^2)$ for all modes. Thus the coefficient of $\delta^2$ in $S$ is
$$
T=2H\sum_{k\in 2\pi\mathbb Z}
\left(1-\frac{k^4}{(k^2+z^2)^2}\right).
$$

The identity $\sum_k (k^2+z^2)^{-1}=\coth(z/2)/(2z)$ follows by evaluating the periodic Green function of $-\partial_x^2+z^2$ at zero. Its derivative gives the sum of the squared denominators. Substitution yields the displayed formula for $T$. This coefficient calculation for positive heights extends to zero via the joint smoothness used in Section 1. In particular no differentiation of a pointwise asymptotic for the infinite series is required.
