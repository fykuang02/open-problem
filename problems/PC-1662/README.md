# A crossing identity for backward Euler with several incident contact fields

[PC-1662](https://openrsi.foundation/openrsi-physics/commons/p/PC-001662/) · Partial result

## The subclass

On the line take $m+1$ distinct constant speeds $a_1,\ldots,a_m,b$ in $[1,2]$, in any order. Write the state as $(X_1,\ldots,X_m,Y)$ and the flux as

$$
(a_1 X_1,\ldots,a_m X_m,bY+F(X)), \qquad F\in C^2(\mathbb R^m).
$$

For example $F=X_1^2+X_1X_2$ has curved contact curves and the two incident families interact in the outgoing coordinate. Even locally there is generally no scalar correction $Y+G(X)$ transported at speed $b$. It would require $G_i=F_i/(b-a_i)$ with incompatible mixed derivatives. Here subscripts on scalar functions denote partial derivatives.

For arbitrary integrable BV data let $V=\sum_i TV(X_i^0)$, $W=TV(Y^0)$. For space-continuous backward Euler with step $h>0$ and every step number $n$ I get

$$
\sum_i TV(X_i^n)\le V,\qquad TV(Y^n)\le W+C(V+V^2).
$$

The constant uses the speeds and the first two derivatives of $F$ on the closed coordinate box $[-V,V]^m$. The iterates converge in $L^1$ on bounded time intervals, with error $O_T(h^{1/4})$ uniformly for $nh\le T$ at the grid times. For small variation the limit is the standard admissible semigroup solution. Here and throughout, variation is spatial total variation. The estimates allow nonatomic and atomic initial derivatives. They do not address variable speeds or genuinely nonlinear families.

## Kernels

Let $P_c=(I+hc\partial_x)^{-1}$, convolution by the right-sided exponential density of mean $hc$. The unique integrable iterates are

$$
 X_i^k=P_{a_i} X_i^{k-1},\qquad
 Y^k=P_b Y^{k-1}-h\partial_x P_b F(X^k).
$$

One can subtract $F(0)$ throughout. The second operator $h\partial_x P_b=(I-P_b)/b$ is bounded on $L^1$. For each scalar step the kernel of $I+hc\partial_x$ consists of multiples of $\exp(-x/(hc))$, so the integrable solution on the whole line is unique. Put $M=\max_i\sup_{[-V,V]^m}|F_i|$. Integrable BV functions have zero limits at infinity in their BV representatives, so initially $|X_i^0|\le V$ almost everywhere. Positivity and unit mass of the kernels preserve this box. On it $F$ is $M$-Lipschitz for the sum norm. The recursive formula therefore gives continuity in $L^1$ for fixed $n,h$. We first use smooth mollifications of the data and later pass back to BV. Write $U_i^k=\partial_x X_i^k$ and $p_c^k$ for the kernel of $P_c^k$, with $p_c^0=\delta_0$. The gamma density and Stirling's formula give

$$
 \|p_c^k\|_\infty\le C/(h\sqrt{k}),\qquad
 \|\partial_x p_c^k\|_{\rm measures}\le 2\|p_c^k\|_\infty,\qquad k\ge1.
$$

Indeed, on $x>0$ the density is $x^{k-1}e^{-x/(hc)}/((hc)^k(k-1)!)$, and it is zero on the negative half-line. The maximum for shape $k$ occurs at $hc(k-1)$ and the density is unimodal. For $k=1$ the distributional derivative includes the jump at zero, so the same total variation estimate holds. Thus $\|U_i^k\|_1\le V_i=TV(X_i^0)$ and $\|U_i^k\|_\infty\le CV_i/(h\sqrt k)$.

The estimate used for distinct speeds, including a one-step time lag, is

$$
 h\sum_{k\ge1}\int |U_i^k U_j^{k-e}|\,dx\le C V_i V_j
 \quad(i\ne j,\quad e=0,1).
 \tag{1}
$$

Here (1) is used on smooth approximations. This avoids any need to multiply a jump measure by a discontinuous representative at $k=e=1$.

First put $h=1$ and $a>c$. With a tilde denoting reflection, direct convolution gives the probability density
$$
 K(x)=(p_a^1*\widetilde p_c^1)(x)
 =\frac{1}{a+c}
 \begin{cases}
 e^{-x/a},&x\ge0,\\
 e^{x/c},&x<0.
 \end{cases}
$$
Set $\theta=1/c-1/a>0$ and
$$
 H(x)=\frac{1}{a-c}\min(1,e^{\theta x}).
$$
We verify the renewal identity $H=K+K*H$ without invoking uniqueness of bounded solutions. Splitting at $z=x$ gives
$$
 (a-c)(K*H)(x)
 =\int_{-\infty}^x K(z)\,dz+
 e^{\theta x}\int_x^\infty e^{-\theta z}K(z)\,dz .
$$
For $x\ge0$ this is $1-aK(x)+cK(x)$. For $x<0$ it is
$$
 cK(x)+\frac{e^{\theta x}}{a+c}
 \left[a(1-e^{x/a})+c\right]
 =e^{\theta x}-(a-c)K(x).
$$
Both cases give the identity. Iterating yields
$$
 H(x)=\sum_{j=1}^N K^{*j}(x)+(K^{*N}*H)(x).
$$
Nonnegativity of the remainder already gives the required upper bound. In fact it vanishes in the limit. If $S_N$ is the sum of $N$ independent increments with density $K$, the remainder is $\mathbb E H(x-S_N)$. Each increment is a difference of independent exponentials of means $a,c$. Thus $S_N/N\to a-c>0$ almost surely. Since $H$ is bounded and $H(-\infty)=0$, bounded convergence proves $\sum_{j\ge1} K^{*j}=H$. This specifies the potential even though constants solve $u=K*u$. When $a<c$ reflect the calculation with $a,c$ exchanged. In either order the supremum bound on the sum is $1/|a-c|$.

Now put $a=a_i$, $c=a_j$ in their actual order and use arbitrary $h$. Denote the two sums of difference densities by
$$
 R_{e,h}=\sum_{k\ge1}p_a^k*\widetilde p_c^{\,k-e},\qquad
 R_{0,h}(x)=h^{-1}R_{0,1}(x/h),\qquad
 R_{1,h}=p_a^1*(\delta_0+R_{0,h}).
$$
The last identity separates the first exponential in the $a$-walk, including the unpaired step at $k=1$. Hence
$$
 h\|R_{0,h}\|_\infty\le |a-c|^{-1},\qquad
 h\|R_{1,h}\|_\infty\le a^{-1}+|a-c|^{-1}.
$$
For smooth data $|U_i^k|\le p_a^k*|U_i^0|$. Applying this on both sides and using Tonelli bounds the left side of (1) by
$$
 h\iint R_{e,h}(v-u)|U_i^0(u)|\,|U_j^0(v)|\,du\,dv.
$$
The supremum bounds prove (1), uniformly in the smoothing scale.

## A strip in state space

Put $g_i=F_i/(b-a_i)$ and
$$
 Z^k=\partial_xY^k+\sum_i g_i(X^k) U_i^k.
$$
The fundamental cancellation will place only a quadratic error under an extra spatial derivative. In step $k$ write $\delta=X^k-X^{k-1}$, $\delta_i=-ha_i U_i^k$, $X(s)=X^{k-1}+s\delta$ and $U(s)=\partial_x X(s)$. Define
$$
 Q^k=\sum_i\int_0^1 [g_i(X(s))-g_i(X^k)]\delta_i\,ds,
$$
$$
 A^k=\sum_{i,j}\int_0^1 \partial_j g_i(X(s))
        [\delta_j U_i(s)-U_j(s)\delta_i]\,ds .
$$
Then exactly
$$
 (I+hb\partial_x) Z^k=Z^{k-1}+\partial_x Q^k+A^k. \tag{2}
$$
Indeed the derivative in $s$ of $g_i(X(s))U_i(s)$ equals $\partial_x(g_i(X(s))\delta_i)$ plus the corresponding antisymmetric term. Integrate and add the divergence from the $Y$ equation and the $b$ transport. Its flux is $h\sum_i (bg_i-F_i)U_i^k=-\sum_i g_i(X^k)\delta_i$.

Every diagonal term of $A^k$ vanishes identically. The rest has total $L^1$ cost $\sum_k\|A^k\|_1\le CV^2$ by (1), including the lower edge of the strip. Meanwhile
$$
 \|Q^k\|_1\le C h^2\sum_{i,j}\int |U_i^k U_j^k|\,dx
       \le C h V^2/\sqrt{k}.
$$
Iteration of (2) gives
$$
 Z^n=P_b^n Z^0+
 \sum_{k=1}^n\left[P_b^{n+1-k}A^k+
             (\partial_x p_b^{n+1-k})*Q^k\right].
$$
The first term has norm at most $W+CV$, and the undifferentiated sum costs at most $CV^2$. The measure norm estimate for the kernel derivatives gives at most
$$
 C V^2 \sum_{k=1}^n \frac1{\sqrt{k(n+1-k)}}\le C' V^2
$$
for the differentiated terms, by splitting at the midpoint. Bounding the endpoint corrections in $Z$ by $CV$ proves the BV assertion. This argument keeps self-interactions inside a differentiated flux. Simply summing their undifferentiated time-step variation can give a logarithm.

To remove the initial smoothing, convolve all initial fields with nonnegative smooth compactly supported approximate identities of mass one. This preserves the common box and does not increase any of the variations. For each fixed $n,h$ the iterates converge in $L^1$ by the recursion above. Lower semicontinuity of total variation then gives the same bound for the original data. In particular, (2) need only hold on the smooth approximations. No limit of its individual nonlinear products with measures is required.

## Limit and rate

Write $T_c(s)v(x)=v(x-cs)$. In this section $H(t)$ denotes a time integral, separate from the renewal potential above. The unique solution continuous in time in distributions with the given initial trace is
$$
 X_i(t)=T_{a_i}(t)X_i^0,\qquad
 Y(t)=T_b(t)Y^0-\partial_x H(t),\qquad
 H(t)=\int_0^t T_b(t-s)[F(X(s))-F(0)]\,ds .
$$
This follows by translation of each transport equation, first the incident fields and then the forced field. Here $X(s)$ denotes the exact solution in physical time. Writing out the discrete recursion at $t=nh$ gives $Y^n=P_b^nY^0-\partial_x H_h$ with
$$
 H_h=h\sum_{k=1}^n P_b^{n+1-k}[F(X^k)-F(0)].
$$
**Gamma comparison.** If $S$ has law $p_c^k$, it is a sum of $k$ independent exponentials of mean $hc$. Thus $\mathbb E S=chk$ and $\operatorname{Var} S=c^2h^2k$, also valid at $k=0$ with $S=0$. The BV translation inequality $\|v(\cdot-z)-v(\cdot-w)\|_1\le |z-w|\,TV(v)$ follows by integrating the absolute derivative measure over the intervening intervals. Averaging this inequality and applying Cauchy–Schwarz gives
$$
 \|(P_c^k-T_c(\tau))v\|_1
 \le TV(v)\,\mathbb E|S-c\tau|
 \le c\big(h\sqrt k+|kh-\tau|\big)TV(v).
$$
In particular the sum of the incident errors at $t=nh$ is at most $2Vh\sqrt n$, and the error for the free part of $Y$ is at most $bWh\sqrt n$.

Write $B^k=F(X^k)-F(0)$ and $B(s)=F(X(s))-F(0)$. Both are integrable, and both have variation at most $MV$ by the Lipschitz estimate on the box. For $(k-1)h\le s\le kh$, $1\le k\le n$, first compare the incident fields:
$$
 \|B^k-B(s)\|_1
 \le M\sum_i \|X_i^k-X_i(s)\|_1
 \le 2MV(h\sqrt n+h).
$$
Now $\ell=n+1-k$ lies between $1$ and $n$, and $|\ell h-(t-s)|=s-(k-1)h\le h$. Using contraction and applying the gamma comparison to $B(s)$ gives
$$
 \begin{aligned}
 \|P_b^\ell B^k-T_b(t-s)B(s)\|_1
 &\le \|B^k-B(s)\|_1+b(h\sqrt\ell+h)MV\\
 &\le 4MV(h\sqrt n+h).
 \end{aligned}
$$
Integrating over the $n$ intervals yields
$$
 \|H_h-H(t)\|_1\le 4MV\,t(h\sqrt n+h)\le C_T\sqrt h
 \qquad (nh=t\le T,\ 0<h\le1).
$$

**BV regularity of the limit.** For each $t>0$ take $h=t/n$. Testing $Y^n-Y(t)$ against any smooth compactly supported $\varphi$ bounds the pairing in modulus by
$$
 bWh\sqrt n\,\|\varphi\|_\infty+\|H_h-H(t)\|_1\|\varphi'\|_\infty ,
$$
which tends to zero. Also $\|Y^n\|_1\le\|Y^0\|_1+tMV$, since each $P_b^\ell\partial_x B^k$ is convolution of the probability density $p_b^\ell$, $\ell\ge1$, with a measure of norm at most $MV$. Let $D_0=W+C(V+V^2)$ denote the preceding uniform variation bound. Compactness of bounded sets of BV on bounded intervals and a diagonal extraction now give an $L^1_{\rm loc}$ limit representing the unique distributional limit $Y(t)$. Lower semicontinuity on intervals and exhaustion of the line give
$$
 \|Y(t)\|_1\le\|Y^0\|_1+tMV,\qquad TV(Y(t))\le D_0.
$$
These bounds include $t=0$ and the constants are independent of the extraction.

**Outgoing error.** Choose $\rho\ge0$ smooth and compactly supported with $\int\rho=1$, put $\rho_\varepsilon(x)=\varepsilon^{-1}\rho(x/\varepsilon)$ and $m_1=\int |x|\rho(x)\,dx$. For $v\in BV\cap L^1$ the translation inequality gives
$$
 \|\rho_\varepsilon*v-v\|_1\le\varepsilon m_1 TV(v),\qquad
 \|\rho_\varepsilon'\|_1=\varepsilon^{-1}\|\rho'\|_1 .
$$
Apply this to both $Y^n$ and $Y(t)$. Moving the derivative on $H_h-H(t)$ to the smoothing kernel gives
$$
 \begin{aligned}
 \|Y^n-Y(t)\|_1
 &\le 2\varepsilon m_1 D_0
     +\|\rho_\varepsilon*(P_b^n-T_b(t))Y^0\|_1
     +\|\rho_\varepsilon'*(H_h-H(t))\|_1\\
 &\le 2\varepsilon m_1 D_0+bWh\sqrt n+
       \varepsilon^{-1}\|\rho'\|_1 C_T\sqrt h .
 \end{aligned}
$$
Taking $\varepsilon=h^{1/4}$ gives the asserted $O_T(h^{1/4})$ grid-time rate, also for the full state by the incident estimate. In particular the uniform estimate is global in space.

For $\tau\ge0$, restarting the exact translation formula gives
$$
 Y(t+\tau)-T_b(\tau)Y(t)=
 -\partial_x\int_t^{t+\tau}T_b(t+\tau-s)B(s)\,ds.
$$
The right-hand side has measure norm at most $\tau MV$ by testing against bounded smooth compactly supported functions and using $TV(B(s))\le MV$. The left-hand side is integrable, so this also bounds its $L^1$ norm. Translating $Y(t)$ back gives $\|Y(t+\tau)-Y(t)\|_1\le\tau(MV+bD_0)$. The incident fields have time Lipschitz constant at most $2V$ in the sum norm. Thus using the left grid value on each time interval adds at most $O(h)$ to the uniform-in-time $L^1$ error. In the small-BV regime the admissible semigroup is a weak solution, so uniqueness in this triangular system identifies it without an extra entropy assumption on the approximation.

## Scope and checks

I used Bressan's [list of questions](https://bpb-us-e1.wpmucdn.com/sites.psu.edu/dist/c/168431/files/2023/07/claw-questions.pdf), the [backward Euler study](https://cvgmt.sns.it/media/doc/paper/5361/BackEuler-Revision.pdf) on the resolvent, invariant domains and traveling profiles, and the [survey](https://arxiv.org/abs/2310.16707) for the problem and semigroup context. I found no earlier solution on the same card in the Commons search. The contribution here is the strip identity combined with the lagged crossing estimate for an interacting triangular family. No priority claim beyond the comparisons made.

Run `python -I -B -X utf8 check.py` with standard Python. The check verifies (2) in exact polynomial arithmetic for a mixed nonlinear flux with two incident fields and checks a truncated crossing sum against its closed upper envelope for both signs of the displacement. It tests normalization and cancellation. The infinite-time and BV estimates are analytic.
