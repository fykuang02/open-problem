# Small uphill width with no restriction on the deep-well scaling

This extension of the [fixed-shape proof](README.md) treats all sequences $a\to0$, $H\to\infty$. It uses its equations (1)–(3), root notation and mode numbering. As there, the model and original two deep-well limits come from [Zhang and Cui's proposal analysis](https://github.com/DelicateNorman/flashing-ratchet-resonance/blob/b745916a45cb8220228d1ee2c61c942a67aa082b/proof.md) for [PC-91246](https://github.com/OpenRSI-Foundation/physics-commons/issues/11147).

**Theorem.** Fix $a_0<1/2$. For all sufficiently large $H$, uniformly on $0<a\le a_0$, there is exactly one critical point of $J$, a nondegenerate maximum. The current increases strictly before the maximum and decreases strictly afterward. In the joint limit $a\to0$, $H\to\infty$, write $\mu=aH$ and let $f_*$ denote the peak rate. Then

- for $\mu\to\infty$, $a^2 f_*\to4$;
- for $\mu\to\mu_0\in(0,\infty)$, $f_*/H^2\to t_*^{-2}$ with $t_*=t(q_*)$ defined by the unique minimizer in Section 4;
- for $\mu\to0$, $a f_*/H\to5/8$.

The first case includes the proposal's compact positive $Ha^2$ scaling. Even when the velocity is almost flat on a wide interval, the inverse-current derivative below resolves its sign.

## 1. An exact subtraction and the bounded-rate endpoint

Set
$$
 w=\sqrt f,\quad t=H/w,\quad \rho=aw,\quad
 \mu=t\rho,\quad D=w\partial_w=\rho\partial_\rho-t\partial_t.
$$
The derivative $D$ fixes $a,H$. Write $d=b-a$ and $M_0=M-dk$. In any regime in which $M_0,k$ are positive use
$$
 R=\frac{H M_0}{k},\qquad J=\frac{H^2}{2(dH+R)}. \tag{S1}
$$
In particular $\operatorname{sign}(DJ)=-\operatorname{sign}(DR)$. The term $dH$ may be much larger than $R$ but is constant in rate. We prove positivity along the sequences where (S1) is used.

Consider an arbitrary sequence $a\to0$, $H\to\infty$. At bounded $w$, Section 1 of the fixed-shape proof gives $u=W_-+O(1/H)$ in $L^1$, uniformly also in this sequence. The kernel's jump requires a slight change in evaluating $L_f W_-$. In the separation of the two random points with densities $W_+,W_-$, both lie on the long branch with probability $b^2\to1$. On this event the first is $a+Y$ and the second $1-X$ with $X,Y\ge0$, of mean $O(1/H)$ by exponential decay. Their difference modulo one approaches zero from the right in probability. The uniformly bounded kernels converge there to their right limit $1/2$, uniformly on the compact complex neighborhoods in Section 1. Hence $J\to f/4$ including two derivatives in $f$ on bounded intervals, and the derivative is strictly positive there. For the rest of the proof $w\to\infty$.

## 2. Above the spatial rate window, $\rho\to\infty$

We first show $DJ<0$ along every such sequence. Pass to subsequences according to the size of $F=F_a=H/\rho=t/a$.

**Bounded $F$.** The bottom and top interpolation triples in the fixed-shape proof stay separated, since $F_b=aF/b\to0$. Write $G(F)=(1-r(F)^2)/(2-r(F)^2)$ using the positive slow root magnitude for the cubic with coefficient $F$. Thus $E_2=e^{-HG(F)}$ and $E_3=e^{-HG(aF/b)}$. For $F$ bounded away from zero, all other attenuations are exponentially smaller than $E_2$, by a fixed positive gap in the exponents divided by $H$. In particular $G(F)<1/2$, and $p_a/F>r_a/F$. The zero-attenuation solution of the bottom equation has $c_3<0$ bounded away from zero, by the Vandermonde formula of Section 3. Hence $HM_0$ tends, up to $o(1)$, to $-2c_3$ evaluated at zero attenuation because $t/r_b\to2$ and $t/r_a\to0$. Its $F$ derivative is bounded. The factors $E_4,E_6$ with logarithmic derivative of order $H/a$ decay at least as $e^{-cH/a}$. All other exponential derivatives cost at most $O(H)$ on this range. As in Section 3 we obtain
$$
 \partial_F\log(k/(HM_0))=-H G'(F)+O(1)>0 .
$$
Here $k/E_2=L(x_2)+o(1)>0$. Since $DF=-F$, this gives the required sign.

If $F\to0$ apply the argument of Section 5 with $q$ there replaced by $F^2$. For clarity, the two attenuation functions now have slopes $-1/16$ and $-(a/b)^2/16$ at zero, uniformly separated. The four Lagrange coefficients in (4) are again $1+O(F^2)$ with bounded $F^2$ derivatives, since $x_1+x_4,x_5+x_6,x_2,x_3$ are $O(F)$. The fast exponentials and derivatives are bounded by $O(e^{-cH/F})$ after reducing $c$. For the long branch the actual exponent is at least $cH/(aF)$, absorbing the extra derivative factor $1/a$. The slow mass factors are $t/r_a=a(2+O(F^2))$ and $t/r_b=b(2+O((aF/b)^2))$. Fast-mode mass terms are $O(F^2)$ before the exponentially small errors, with exactly the factorization used in Section 5. Thus $\partial_{F^2} k\ge cH E_2$, $|k|=O(E_2)$, $HM_0=2+o(1)$ and $\partial_{F^2}(HM_0)=O(1+H E_2)$. These bounds imply $\partial_{F^2}J>0$ directly from (2), since $M= M_0+dk$ and the terms containing $d$ cancel in the derivative. Positivity of $M$ follows as $H E_2=o(1)$. Positivity of $k$ also follows by integrating the derivative of $k$ from $F=0$ with $H,a$ fixed, as in Section 5.

**$F\to\infty$ with $t$ bounded.** Put $\epsilon=1/F=\rho/H=a/t$. The short roots satisfy
$$
 \epsilon s_a=1+O(\epsilon^2),\qquad
 r_a=1-\epsilon/2+O(\epsilon^2),\qquad
 p_a=1+\epsilon/2+O(\epsilon^2)
$$
analytically near zero. Set $c_1=\epsilon^2 d_1$ in (1). Its bottom column tends to $(0,0,1)^\top$. Together with $T(r_b),T(s_b)$ the limiting bottom matrix is invertible even when $t\to0$. The top matrix remains invertible. All attenuations vanish: $E_1,E_3,E_4,E_6$ are at most $e^{-cH}$ on these sequences, while $E_2,E_5\le e^{-c\rho}$. Since $\rho=o(H)$, the former four are negligible even relative to $E_2$. Derivatives $D$ preserve these bounds after reducing $c$, with $E_4,E_6\le e^{-cH/t}$ absorbing possible $1/t$ factors. The rescaled first column cancels any large $s_a$ powers.

At zero attenuation and $\epsilon=0$, the first two bottom rows give $c_3+c_4=-1$, $r_b c_3+s_b c_4=1$, so $c_3=-(s_b+1)/(s_b-r_b)$ and $c_4=(1+r_b)/(s_b-r_b)$. Consequently
$$
 HM_0=t\left(1+\frac{r_b+s_b+1}{r_bs_b}\right)+o(1).
$$
This coefficient extends to a strictly positive limit when $t\to0$ since $r_b\sim t/(2b)$. It stays bounded above and below and has bounded $D$ derivative, as does $HM_0$. Equation (3) gives $k/E_2=2(1-1/p_b)+o(1)$, also bounded below with bounded $D$ derivative, because $p_b$ is separated from $1$. Since $D\log E_2=-\rho(1+O(\epsilon))$, equation (S1) gives $DJ<0$.

The remaining case $t\to\infty$ is covered next, without restricting $\rho$.

## 3. Large $t$, including bounded $\rho$

Let $Z=1/t=w/H\to0$, so $\epsilon=aZ$ and $\rho=aw$. Put
$$
 c_1=a^2 Z d_1,\qquad c_4=Z d_4,\qquad k=Z K.
$$
Multiply the last row of the bottom equation by $Z$. The bottom columns for $d_1,c_3,d_4$ tend to
$$
 (0,0,1)^\top,\qquad(1,1,0)^\top,\qquad(0,1,1)^\top.
$$
The top projections of Section 4 continue to apply. The scaled first column here is important: $a^2Z s_a^2=O(1/Z)$, with no negative power of $a$. After division by $Z$, the fast contributions to (3) are $O(Z^{-2}e^{-cH})$. The other top projections incur at most one fewer inverse power, and $Z^{-1}\le H$ eventually. Also $L(x_2)/Z=1+O(Z)$, $L(x_3)/Z=1+O(Z)$ because $a+b=1$. All regular expansions are analytic in $Z,a$ near zero.

For $\rho\to\infty$, all attenuations tend to zero. We have $E_3/E_2=O(e^{-cw})$ since $a\to0$ while $b\to1$. The estimates of Section 4 give $K/E_2\to1$ and $wM_0\to2$, both with $D$ derivatives tending to zero. The mass here excludes the particular solution exactly. Hence $DR>0$ from $D\log R=-2+\rho(1+O(\epsilon))+o(1)$. This finishes Section 2.

For bounded $\rho$ write $A=e^{-\rho}$. Then $E_2,E_5=A+o(1)$ while $E_3,E_6=O(e^{-cw})$. The top equation in projected form gives
$$
 K=A+o(1),\qquad c_5=o(1),\qquad c_6=-A+o(1),
$$
because $x_2\to-1=x_6+o(1)$. These leading terms contain none of the bottom unknowns. Even though $E_5$ need not vanish, the limiting system is triangular after the top projections, hence invertible. The bottom first row gives $c_3=-1+o(1)$. The mass formula is
$$
 wM_0=(1-A)+1+A+o(1)=2+o(1).
$$
The errors are $o(1)$ through two $D$ derivatives: $D\rho=\rho$, $DZ=Z$, the short slow exponentials differ from $A$ by $O(\epsilon)$ on bounded $\rho$, and the other exponentials absorb any fixed degree of their exponents. In particular
$$
 D\log R=\rho-2+o(1),\qquad D^2\log R=\rho+o(1).
$$
This proves the rising sign at $\rho\to0$ and the appropriate signs on either side of $\rho=2$. For $\mu\to\infty$ the convergence is uniform near $\rho=2$, where $t=\mu/\rho\to\infty$, and gives a single simple peak there.

## 4. The crossover on bounded $t,\rho$

For each fixed bounded rectangle $t,\rho\ge0$, regard $H$ as the large parameter and $a=t\rho/H$, $b=1-a$. In the interior use the equations of Section 2 with $\epsilon=\rho/H$ and $c_1=\epsilon^2 d_1$. They extend smoothly to the edges in the scaled variables. We claim
$$
 R=\mathcal R(t,\rho)+o(1)
$$
uniformly through two ordinary partial derivatives on the rectangle, with
$$
 \mathcal R(t,\rho)=
 \frac{p^2 e^\rho}{2(p-1)^2}-\frac{2}{p^2-1}
    +\frac{p^2 e^{-\rho}}{2(p+1)^2},\qquad
 t=\frac{p(2-p^2)}{p^2-1},\quad 1<p\le\sqrt2.             \tag{S2}
$$

Here are the details. The short roots $r_a,p_a,\epsilon s_a$ are analytic functions of $\epsilon$ near zero and converge to $1$. Thus $E_2,E_5\to A=e^{-\rho}$ and $E_1=e^{-H\epsilon s_a}\to0$ with two derivatives. For the long branch the roots converge to $r,s,p$ for cubic coefficient $t$. The factor $t/r_b$ extends regularly to $t=0$ with value $2b$. The long slow attenuation is $e^{-H G(t/b)}$ with smooth $G$ bounded below on the given range. The other long exponentials are at most $e^{-cH/t}$, absorbing all negative powers of $t$ from differentiation. This proves convergence of the system and mass coefficients with two derivatives. The limiting top projections are independent of unknown bottom amplitudes. The bottom columns are the invertible triple from Section 2, even with $E_5$ present. Thus the solution and $HM_0$ converge through two derivatives, by uniform invertibility. This uses only products, matrix inversion and roots on regular compact sets.

With $h=(p-1)/(p+1)$, the limiting top projections read
$$
 k=2A(p-1)/p,\quad c_5=A h,\quad c_6=-2A/[p(p+1)].
$$
In this paragraph the symbols denote limits. The bottom first two rows give
$$
 c_3+c_4=k-1-h A^2,\qquad r c_3+s c_4=1-h A^2 .
$$
Therefore the limiting $HM_0$ is
$$
 t\left[(1-A)(1+Ah)+\frac{2A}{p^2(p+1)}
 +\frac{(1-h A^2)-(r+s)(k-1-h A^2)}{rs}\right].
$$
Substitution of $r+s=p+t$ and $rs=t/p$ and division by $k$ give (S2), including its continuous value at $t=0$. The limit of $k$ is bounded away from zero on the rectangle, and positivity of $\mathcal R$ is apparent from the next expression.

Put $q=1/(p^2-1)\ge1$, so $t=t(q)=(q-1)\sqrt{1+1/q}$ is strictly increasing. Then
$$
 \mathcal R=(q+1)(2q+1)\cosh\rho+
   2(q+1)\sqrt{q(q+1)}\sinh\rho-2q .                           \tag{S3}
$$
For fixed $\mu>0$, let $\rho=\mu/t(q)$. The resulting function is strictly convex in $u=q-1>0$ with second derivative at least $4$. Indeed expand in $\mu^m/m!$. The coefficients for $m=0,1,2,3$ are
$$
 2q^2+q+1,\quad
 2(u+3+2/u),\quad
 2+5/u+3/u^2,\quad
 2(u+1)^2/u^3 .
$$
Each later coefficient is obtained from that two indices earlier by multiplication by
$$
 \frac{u+1}{u^2(u+2)}=\frac{1}{2u^2}+\frac{1}{2u(u+2)}.
$$
From $m=2$ on, all these factors and coefficients are positive decreasing convex functions, a property preserved by multiplication. The series and its derivatives converge on compact positive $u$ intervals by the hyperbolic series. The constant coefficient alone supplies the lower curvature bound. Divergence at both endpoints gives exactly one minimizer $q_*$, with positive second derivative.

If $\mu\to\mu_0\in(0,\infty)$ this leaves one simple maximum of the exact current near $t(q_*)$ by the two-derivative convergence and monotonic change of coordinate. No other critical point can persist on compact positive $t$ intervals. At $t\to0$ the large-$\rho$ result applies, and at $t\to\infty$ Section 3 gives the rising sign for large $w$.

## 5. The corner $\mu\to0$

In the rectangle when $t\to0$ and $\rho$ has a positive finite limit, $\mathcal R_\rho>0$ at $t=0$ by (S3). This gives $DR>0$. When $\rho\to0$ and $t$ has a positive finite limit, $\mathcal R_t>0$ at $\rho=0$, giving $DR<0$. At $t,\rho\to0$ the two-derivative control of Section 4 is crucial. At the origin
$$
 \mathcal R_t=5/\sqrt2,\qquad \mathcal R_\rho=4\sqrt2.
$$
Write $C=5/\sqrt2$, $B=4\sqrt2$. The exact $R$ satisfies
$$
 DR=B\rho-Ct+o(\rho+t),\qquad
 D^2 R=B\rho+Ct+o(\rho+t).
$$
Indeed the first expression uses the first partial derivatives and the second uses bounded second partial derivatives multiplied by terms quadratic in $t,\rho$. No relative size requirement on $\mu$ and the convergence error is needed. The second expression is strictly positive throughout a sufficiently small fixed square for sufficiently large $H$. The rate curve crosses this square in an interval. At $\rho/t=(C/B)/2$ and $\rho/t=2C/B$ it lies inside the square as $\mu\to0$ and the first expression has opposite signs. Hence there is exactly one critical point there, a nondegenerate minimum of $R$, with $\rho/t\to C/B=5/8$. Since $\rho/t=af/H$, this is the third scaling above.

## 6. Sequence argument

If the assertion failed at arbitrarily large heights with $0<a\le a_0$, take a subsequence with a limiting shape. A positive limiting shape is covered by the fixed-shape proof. At limiting shape zero pass to a subsequence on which $\mu$ converges in $[0,\infty]$. Sections 3–5 each give one simple peak in the appropriate case. Any extra critical point can be followed along a subsequence on which $w,t,\rho$ have extended limits. Bounded $w$ is excluded by Section 1. For $w\to\infty$ the cases $\rho\to\infty$ and $t\to\infty$ are covered by Sections 2–3. All remaining possibilities have bounded $t,\rho$ and are covered by Sections 4–5. In each case either the sign is strict or the point must lie in the neighborhood where uniqueness was proved. This contradiction proves the theorem. Strict signs follow from the bounded-rate slope and the simple maximum, with positivity by the endpoint limits.
