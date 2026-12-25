# Restrictions from the full time kernel

This argument uses (1)–(4) and time reversal. It requires no scaling ansatz for the two-point function. As in [the projection argument](ratio.md), take $\alpha=2/3$. Assume throughout the necessity arguments that the proposed answer holds at **every fixed ratio**, i.e.
$$
 \frac{V(au)-V(bu)}{W(au,bu)}\ \longrightarrow\
 \frac{a^\alpha-b^\alpha}{(a+b)^\alpha}
 \qquad (u\to\infty,\ a,b>0).
 \tag{K1}
$$

Two consequences are as follows.

* Without assuming regular variation, the limiting slopes of $\log V$ on all sufficiently long logarithmic intervals satisfy
$$
 0.586<\beta_-\le\beta_+<0.8761,\qquad
 \beta_\mp=\lim_{R\to\infty}
 \underset{x\ge R,\,h\ge R}{\operatorname{inf/sup}}
 \frac{\log V(e^{x+h})-\log V(e^x)}{h},
 \tag{K2}
$$
where the lower index uses the infimum and the upper index uses the supremum. In particular, both diffusive and ballistic variance growth exponents are excluded. We also identify the optimal interval for these abstract time constraints.
* If additionally the discarded backward-forward correlations are $o(V(u))$ at each fixed pair $au,bu$ with $a\ne b$, then $V$ is regularly varying of index $\alpha$. This implication closes the converse of the test (10) when all ratios are available.

Section 5 gives a limitation of such arguments in the abstract Hilbert space setting.

## 1. Comparability and a converse

For each $q>1$, eventually $V(qt)>V(t)$ by (K1). The closed subsets of $[2,3]$ defined by $V(qt)\ge V(t)$ for all $t\ge n$, $n=1,2,\ldots$, cover that interval. By the Baire theorem one contains an interval $[c,d]$ of positive length. Thus $V(wt)\le V(t)$ uniformly on $[1/d,1/c]$ for all sufficiently large $t$. Stationarity gives
$$
 \|D_v-D_w\|_2^2=V(v-w).
$$
Taking differences of points in this interval yields $V(zt)\le4V(t)$ for $|z|\le1/c-1/d$. By subdividing a displacement into equal pieces and using subadditivity of $\sqrt V$, we obtain
$$
 V(zt)\le C(1+|z|)^2 V(t) \quad (z\in\mathbb R,\ t\ge t_0).
 \tag{K3}
$$
On any compact positive range of multipliers there is also a uniform lower comparison by reversing the roles of $t$ and $zt$.

At $(2t,t)$ the positive limit in (K1), the lower bound $W(2t,t)\ge V(3t)/2$ and eventual $V(3t)\ge V(t)$ give $V(2t)\ge 2^\delta V(t)$ for some $0<\delta<1$ and all large $t$. Iteration and compact comparison give $V(t)\ge c_0 t^\delta$ at large times and
$$
 V(zt)\le C z^\delta V(t)\qquad(0\le z\le1,\ t\ge t_0).
 \tag{K4}
$$
Indeed, when $zt\ge t_0$, double $zt$ until it is between $t/2$ and $t$. For $zt<t_0$ use $V(v)\le C v^2$ on the bounded range, since the cutting current has finite norm. Increase $t_0$ as needed.

Thus $F_u(a)=V(au)/V(u)$ is locally uniformly bounded and equicontinuous as $u\to\infty$. The difference of its square roots at $a,b$ is bounded in absolute value by $\sqrt{F_u(a-b)}$. Any sequence tending to infinity has a subsequence with locally uniform limit $F$, positive on $(0,\infty)$ and satisfying $F(1)=1$.

If $\langle (1-P)D_{-au},(1-P)D_{bu}\rangle=o(V(u))$ for every fixed $a\ne b>0$, (3) and (K1) give
$$
 F(a)-F(b)=(a^\alpha-b^\alpha)G(a+b),\qquad G(a)=F(a)/a^\alpha.
$$
Integrate in $a\in[x,y]$, $0<x<y$, as $b\downarrow0$. The integral of $a^\alpha[G(a)-G(a+b)]$ is $O_{x,y}(b)$ by shifting the second integration range and using boundedness of $G$ there. Therefore
$$
 \lim_{b\downarrow0}F(b)/b^\alpha
 =\frac{1}{y-x}\int_x^y G(a)\,da .
$$
Every such interval has the same average, hence $G=1$. This proves the regular variation assertion by uniqueness of subsequential limits.

## 2. Averaging to extract powers

Return to (K1) alone. Equations (K3)–(K4) imply $\delta\le\beta_-\le\beta_+\le2$. Also $\beta_-\le1$ because $V(t)=O(1+t)$ in this chain, as follows by restricting the two halves to $O(1+t)$ sites via locality and bounding the norm of the change by twice the norm of this truncated charge.

We describe positive averaging measures in $x=\log u$, supported arbitrarily far to the right, normalized by $\int V(e^x)\,d\mu_n(x)=1$, such that
$$
 \int V(ae^x)\,d\mu_n(x)\ \longrightarrow\ a^\beta
 \quad(a>0).
 \tag{K5}
$$
Put $w(x)=e^{-\beta x}V(e^x)$. Its values at bounded separations are comparable uniformly at large $x$ by (K3).

For $\beta_-<\beta<\beta_+$ choose $a_n<c_n\le d_n<b_n$, $a_n\to\infty$, such that $w(c_n)/w(a_n)$ and $w(d_n)/w(b_n)$ tend to infinity. The definitions allow first an interval of growth with slope of $\log V(e^x)$ bounded above $\beta$, then a later interval of decrease of $\log w$ with slope bounded away from zero, both of arbitrary minimum length. Set
$$
 d\mu_n(x)=\frac{\mathbf1_{[a_n,b_n]}(x)e^{-\beta x}\,dx}
                   {\int_{a_n}^{b_n} w(y)\,dy}.
$$
The denominator dominates the $w$-mass in every fixed-width strip around either endpoint by a factor tending to infinity, by comparison with unit intervals at $c_n,d_n$. Shifting the integration range by $\log a$ proves (K5).

If $\beta_-=\beta_+=\beta$, take $\epsilon_n\downarrow0$ and $a_n\to\infty$ so that
$$
 |\log w(x+h)-\log w(x)|\le\epsilon_n h/2
 \qquad (x\ge a_n,\ h\ge a_n).
$$
Use the preceding measures with $\mathbf1_{[a_n,b_n]}$ replaced in numerator and denominator by
$\mathbf1_{x\ge a_n}\exp(-\epsilon_n|x-z_n|)$, where $z_n\ge2a_n$ and $\epsilon_n(z_n-a_n)\to\infty$. The integrals converge at infinity. The denominator is at least a constant times $w(z_n)$ by local comparison and $w(z_n)\ge w(a_n)\exp(-\epsilon_n(z_n-a_n)/2)$. Hence the weighted mass in fixed-width strips at $a_n$ is negligible. A fixed shift changes the exponential factor by a ratio tending uniformly to one. This again gives (K5). In the case of distinct endpoints we may pass to the endpoints in each continuous necessary inequality below.

## 3. A positive matrix test involving all ratios

Use the same measures for all pairings, evaluating times at $ae^x,be^x$. By (K1), (K3), (4) and (K5) the limiting average of $W$ for $a\ne b$ is
$$
 W_\beta(a,b)=(a+b)^\alpha\frac{a^\beta-b^\beta}{a^\alpha-b^\alpha}.
 \tag{K6}
$$
Indeed the error from replacing the ratio by its limit, multiplied by $W$, is uniformly $o(V(e^x))$ on the support. The diagonal follows by continuity. In (3), changing $b$ to $b'$ changes the cross pairing after averaging by at most the product of the averaged norms in the Cauchy–Schwarz bound, with limiting value $a^{\beta/2}|b-b'|^{\beta/2}$. The variance terms converge individually. This justifies the extension of (K6) without using (K1) uniformly near the midpoint.

The limiting Gram kernels of the even and odd parts of $D$ are
$$
 \mathcal E(a,b)=\tfrac12(a^\beta+b^\beta)
       -\tfrac14[(a+b)^\beta+|a-b|^\beta],\qquad
 \mathcal O(a,b)=\tfrac14[(a+b)^\beta-|a-b|^\beta].
$$
This follows by polarizing stationary increments. Since $P$ commutes with time reversal, the projected backward-forward pairing is the difference of the projected even and odd Gram kernels. In the order on positive semidefinite matrices evaluated at **any finite list of times**, its limit lies between $-\mathcal O$ and $\mathcal E$. The unprojected pairing equals $\mathcal E-\mathcal O$. Subtraction yields
$$
 -\mathcal E\preceq\mathcal J\preceq\mathcal O,\qquad
 \mathcal J(a,b)=\tfrac12[(a+b)^\beta-W_\beta(a,b)].
 \tag{K7}
$$

Divide each kernel by $(ab)^{\beta/2}$, a diagonal congruence. For $r=\log(a/b)$ the three kernels become
$$
\begin{aligned}
 E_\beta(r)&=\cosh(\beta r/2)
 -\tfrac14[(2\cosh(r/2))^\beta+|2\sinh(r/2)|^\beta],\\
 O_\beta(r)&=\tfrac14[(2\cosh(r/2))^\beta-|2\sinh(r/2)|^\beta],\\
 J_\beta(r)&=\tfrac12(2\cosh(r/2))^\beta
 -\tfrac12(2\cosh(r/2))^\alpha
       \frac{\sinh(\beta r/2)}{\sinh(\alpha r/2)} .
\end{aligned}
$$
All are integrable for $0<\beta\le1$. At infinity their leading growing exponentials cancel and the remaining decay rates are at least $\min(\beta/2,\alpha-\beta/2,1-\beta/2)>0$. Thus for every $\beta\in[\beta_-,\beta_+]\cap(0,1]$ and every real frequency $\xi$,
$$
 \boxed{\quad -\widehat E_\beta(\xi)\le\widehat J_\beta(\xi)
             \le\widehat O_\beta(\xi).\quad}
 \tag{K8}
$$
Here $\widehat f(\xi)=\int_{\mathbb R}e^{-i\xi r}f(r)\,dr$. Use (K7) first at an arbitrary interior exponent or at the common exponent and then pass to the endpoints in (K7) by continuity. To see (K8), test each positive convolution kernel on $e^{i\xi x}\mathbf1_{[-R,R]}(x)$ by Riemann sums, divide by $2R$, and let $R\to\infty$.

## 4. A rational certificate at frequency zero

For fixed $r>0$, $J_\beta(r)$ strictly decreases for $0<\beta\le1$. To verify this, let $x=r/2$, $u=e^{-2x}$ and $A=2\cosh x$. In the derivative test
$$
 \frac{A^\beta}{\cosh(\beta x)}\log A
 < \frac{x A^\alpha}{\sinh(\alpha x)}
$$
the left side increases with $\beta$ since $\log A>x$. At $\beta=1$ this reduces to
$$
 \log(1+u)(1-u^\alpha)
 < x[(1+u)^\alpha-1+u^\alpha].
$$
The left side is at most $2\alpha ux$ and the right side at least $2^\alpha ux$ by concavity. Here $2\alpha<2^\alpha$. Also $O_\beta(r)$ strictly increases, since $2\cosh x>1$ and $0<2\sinh x<2\cosh x$.

For $1/2\le\beta\le1$, $E_\beta(r)$ decreases. In fact
$$
 4E_\beta(r)=2u^{\beta/2}+u^{-\beta/2}D_\beta(u),\qquad
 D_\beta(u)=2-(1+u)^\beta-(1-u)^\beta.
$$
We have $0\le D_\beta(u)\le u^\beta$ by concavity and $(1-u)^\beta+u^\beta\ge1$. The binomial expansion of $D_\beta$ has only positive even-power coefficients for $\beta<1$, each decreasing on $[1/2,1]$ by its product expression with factors $\beta(1-\beta),(2-\beta),\ldots$. Consequently the derivative of $4E_\beta$ is at most $-r u^{\beta/2}+(r/2)u^{\beta/2}$.

We certify
$$
 \widehat O_{0.586}(0)-\widehat J_{0.586}(0)<-1/2500,\qquad
 \widehat E_{0.8761}(0)+\widehat J_{0.8761}(0)<-1/2500.
 \tag{K9}
$$
These inequalities and monotonicity prove (K2) by (K8). In particular $\beta_+>1$ would still force the forbidden exponent $1$ to satisfy (K8) because $\beta_-\le1$.

For reproducibility, the following finite certificate uses rational operations. Write $c_n=\binom{\beta}{n}$, $d_n=\binom{\alpha}{n}$. Substitution $u=e^{-r}$ for $r>0$ yields
$$
\begin{aligned}
 \widehat E_\beta(0)&=2/\beta-\sum_{n\ge2,\ n\text{ even}}\frac{c_n}{n-\beta/2},
 &\widehat O_\beta(0)&=\sum_{n\ge1,\ n\text{ odd}}\frac{c_n}{n-\beta/2},\\
 \widehat J_\beta(0)&=\sum_{n\ge1}\frac{c_n-d_n}{n-\beta/2}+\sum_{n\ge0}d_n A_n,
 &A_n&=\sum_{m\ge0}
 \left(\frac1{n+m\alpha+\beta/2}-\frac1{n+(m+1)\alpha-\beta/2}\right).
\end{aligned}
$$
Indeed the integrand for $\widehat J$ after factoring out $u^{-1-\beta/2}$ on $(0,1)$ is
$$
 (1+u)^\beta-(1+u)^\alpha
 +(1+u)^\alpha\,\frac{u^\beta-u^\alpha}{1-u^\alpha}.
$$
The last quotient has modulus at most one since $0<\beta\le2\alpha$. Expansion of the geometric denominator in this term keeps the sign of each paired difference. Its integral for $n=0$ converges since $\alpha-\beta/2>0$. The binomial coefficients are absolutely summable with $\sum_{n\ge1}|c_n|=\sum_{n\ge1}|d_n|=1$, by taking the increasing limit in the positive series for $1-(1-u)^\beta$ and $1-(1-u)^\alpha$. These observations justify the expansions and bound $|A_n|\le 1/(n-\beta/2)$ for $n\ge1$.

Let $t_c,t_d$ be the corresponding absolute binomial tails past $N$. For either test in (K9), the total truncation error in $n$ is at most $2(t_c+t_d)/(N+1-\beta/2)$. The absolute tail in $A_n$ starting at $m=M$ is at most $1/(M\alpha)$ by telescoping with step $\alpha\ge|\alpha-\beta|$. Truncating each retained summand toward zero to a multiple of $1/Q$ adds at most $M/Q$ for each $A_n$. The sum of $|d_n|$ including $n=0$ is two. The table index $j=3n+2m$ uses $\alpha=2/3$.

```python
from fractions import Fraction as F

a, N, M, Q = F(2,3), 500, 30000, 10**12

def coeff(z):
    c = [F(1)]
    for n in range(1,N+1):
        c.append(c[-1]*(z+1-n)/n)
    return c, 1-sum(map(abs,c[1:]))

for b in [F(586,1000),F(8761,10000)]:
    c, tc = coeff(b)
    d, td = coeff(a)
    E = 2/b-sum(c[n]/(n-b/2) for n in range(2,N+1,2))
    O = sum(c[n]/(n-b/2) for n in range(1,N+1,2))
    J = sum((c[n]-d[n])/(n-b/2) for n in range(1,N+1))
    h = [int((1/(F(j,3)+b/2)-1/(F(j,3)+a-b/2))*Q)
         for j in range(3*N+2*M)]
    J += sum(d[n]*sum(h[3*n:3*n+2*M:2])/Q for n in range(N+1))
    err = 2*(tc+td)/(N+1-b/2)+2*(F(M,Q)+1/(M*a))
    val = O-J if b < a else E+J
    assert val+err < -F(1,2500)
```

## 5. What the abstract time constraints allow

There is an obstruction to deducing regular variation, or invisibility of the middle projection, from (K1) and the time Hilbert space identities alone. We give a smooth real Hilbert space cocycle, with an orthogonal projection commuting with time reversal, for which (K1) holds but $V$ is not regularly varying. This is a counterexample only to an abstract inference. It does not realize a microscopic spin measurement.

Use two real components over frequencies $\nu>0$, with measure
$$
 C\nu^{-1-\alpha}(1+\eta\cos(\sigma\log\nu))\,d\nu .
$$
At first retain all frequencies. Let
$D_t(\nu)=(\cos(\nu t)-1,\sin(\nu t))$, and let the evolution rotate the two components by $\nu t$. Then $D_{t+s}=D_t+U_t D_s$, and reflection of the second component implements time reversal. Choose $C>0$ to give $V(t)=|t|^\alpha$ at $\eta=0$. In general
$$
 V(t)=|t|^\alpha+\eta\,\Re(c|t|^z),\quad
 z=\alpha+i\sigma,\qquad
 c=2C\int_0^\infty(1-\cos v)v^{-1-z}\,dv .
$$
Take $\sigma>0$ small enough that $c\ne0$, possible by dominated convergence at $\sigma=0$. Take $\eta>0$ small after fixing $\sigma$.

Denote the actual even and odd Gram kernels by $\mathcal E',\mathcal O'$ and the unperturbed ones by $\mathcal E_\alpha,\mathcal O_\alpha$. We have
$$
 \mathcal E'\succeq(1-\eta)\mathcal E_\alpha,\qquad
 \mathcal O'\succeq(1-\eta)\mathcal O_\alpha,\qquad
 \mathcal E_\alpha\succeq\mathcal O_\alpha .
$$
The first two follow by measure comparison. For the last, their difference is $(a^\alpha+b^\alpha-(a+b)^\alpha)/2$, the Gram kernel of $1-e^{-a v}$ against a positive constant times $v^{-1-\alpha}dv$ by scaling.

Let $\mathcal J_z$ be the formula in (K7) with exponent $\beta=z$ in both the first term and (K6), keeping the target exponent $\alpha$ real. Put $\Delta=\eta\Re(c\mathcal J_z)$. We claim that
$$
 -C_\sigma\eta\mathcal O_\alpha\preceq\Delta
 \preceq C_\sigma\eta\mathcal O_\alpha.
 \tag{K10}
$$
After dividing by $(ab)^{\alpha/2}$, the complex kernel is
$e^{i\sigma(x+y)/2}J_z(x-y)$, $x=\log a$, $y=\log b$. The function $J_z$ is smooth at zero with the removable quotient filled in. It and its first two derivatives decay exponentially at infinity. Indeed for $r>0$, put $u=e^{-r}$ and write
$$
 2J_z(r)=u^{-z/2}
 \left[(1+u)^z-(1+u)^\alpha
     +(1+u)^\alpha\frac{u^z-u^\alpha}{1-u^\alpha}\right].
$$
The bracket and its first two derivatives under $u\partial_u$ are $O(u^\alpha)$ near zero. Hence $|\widehat J_z(\xi)|\le C_\sigma/(1+\xi^2)$. On the other hand
$$
 O_\alpha(r)=\tfrac12\sum_{n\ge1,\ n\text{ odd}}
          \binom{\alpha}{n}e^{-(n-\alpha/2)|r|}.
$$
All coefficients are positive and already the $n=1$ term gives $\widehat O_\alpha(\xi)\ge c_0/(1+\xi^2)$. The series converges in $L^1$, and the nonnegative transforms integrate to $2\pi O_\alpha(0)$. For real coefficients and $F(\xi)=\sum_k a_k e^{i x_k\xi}$, the complex quadratic form has absolute value bounded by
$$
 \int_{\mathbb R} |\widehat J_z(\xi)|
       |F(\xi+\sigma/2)F(\xi-\sigma/2)|\,\frac{d\xi}{2\pi}
 \ \le\ C_\sigma \int_{\mathbb R}\widehat O_\alpha(\xi)
                              |F(\xi)|^2\,\frac{d\xi}{2\pi}.
$$
Use twice the product bounded by the sum of squares and comparability of $(1+\xi^2)^{-1}$ under fixed shifts. This proves (K10).

Prescribe the **discarded** even and odd Gram kernels as
$$
 G_e=\mathcal O_\alpha/2-\Delta,\qquad G_o=\mathcal O_\alpha/2 .
$$
By (K10) they are positive and bounded by $\mathcal E',\mathcal O'$, respectively, for small $\eta$. Thus on the closed spans of the even and odd vectors these quadratic forms define positive contractions. Indeed each is well-defined on finite linear combinations by the upper bound, and extends continuously. Take their orthogonal direct sum $T$, extended by zero on the complement. On a doubled space with duplicated evolution and reflection, embed the cocycle in the first copy and define
$$
 1-P=\begin{pmatrix}
 T&\sqrt{T(1-T)}\\ \sqrt{T(1-T)}&1-T
 \end{pmatrix}.
$$
Squaring verifies that this is an orthogonal projection, and it commutes with reflection. Its discarded backward-forward pairing is $G_e-G_o=-\Delta$. Thus (3) gives exactly
$$
 W(a,b)=V(a+b)-2\Delta(a,b)
       =(a+b)^\alpha\frac{V(a)-V(b)}{a^\alpha-b^\alpha}
       \quad (a\ne b).
$$
For $\eta=0$ the discarded pairing vanishes even though each discarded component has nonzero norm.

Finally restrict the cocycle vectors to $0<\nu\le1$ by setting them to zero outside that range, keeping the projection unchanged on the ambient space. This makes the vectors smooth in time, since each derivative of positive order is square integrable there. The removed vectors have uniformly bounded norm. For fixed $a,b>0$, the resulting errors in $V(au),V(bu),W(au,bu)$ are $O_{a,b}(1+u^{\alpha/2})$ by Cauchy–Schwarz, whereas $W(au,bu)\ge V((a+b)u)/2\gtrsim_{a,b}u^\alpha$ for the original cocycle. Thus (K1) still holds, including the automatic midpoint. The nonconstant periodic modulation of $V(u)/u^\alpha$ in $\log u$ persists up to $o(1)$, so for a multiplier with $\sigma\log a=\pi$ the variance ratio has distinct subsequential limits. By Section 1 the discarded pairing cannot be negligible at every fixed ratio in this example.

## 6. Exact scope of the Fourier test

In fact the zero-frequency test is sharp for the entire family (K8). Let $\beta_{\rm lo}$ and $\beta_{\rm hi}$ be the roots
$$
 \widehat O_{\beta_{\rm lo}}(0)-\widehat J_{\beta_{\rm lo}}(0)=0,\qquad
 \widehat E_{\beta_{\rm hi}}(0)+\widehat J_{\beta_{\rm hi}}(0)=0
$$
in $(0.586,\alpha)$ and $(\alpha,0.8761)$, respectively. Existence and uniqueness follow from Section 4, continuity, and $J_\alpha=0$. Then for $0<\beta\le1$, (K8) at all real frequencies holds **if and only if**
$$
 \beta\in[\beta_{\rm lo},\beta_{\rm hi}].
 \tag{K11}
$$
Each such exponent can actually occur in a smooth abstract cocycle with (K1).

We need only prove sufficiency. Set $c=\beta/2$, $d=1-c$. The binomial series of Section 4 give $E_\beta,O_\beta$ as positive sums of $e^{-\lambda|r|}$ with rates $\lambda\ge c$ in both cases. In detail,
$$
 E_\beta=\tfrac12 e^{-c|r|}
 -\tfrac12\sum_{n\ge2,\ n\text{ even}}\binom\beta n e^{-(n-c)|r|},
 \qquad
 O_\beta=\tfrac12\sum_{n\ge1,\ n\text{ odd}}\binom\beta n e^{-(n-c)|r|}.
$$
Each transform therefore exceeds or equals its value at zero times $c^2/(c^2+\xi^2)$. Also $\widehat E_\beta\ge\widehat O_\beta$ by the positive-kernel representation of their difference in Section 5 with exponent $\beta$.

**Envelope for the correction.** We claim
$$
 |\widehat J_\beta(\xi)|\le |\widehat J_\beta(0)|
                       \frac{c^2}{c^2+\xi^2}.
 \tag{K12}
$$
The case $\beta=\alpha$ is immediate. Otherwise put $\delta=\beta-\alpha$ and for $x>0$ let
$$
 A=2\cosh x,\quad F=A^\alpha\frac{\sinh(\beta x)}{\sinh(\alpha x)},
 \quad G=A^\beta,\quad
 q=\frac{\beta\coth(\beta x)-\alpha\coth(\alpha x)}{\delta}.
$$
Then $G-F=2J_\beta(2x)$ has constant sign by Section 4. The number $q$ is the average, for $s$ between $\alpha$ and $\beta$, of
$h(sx)$ with $h(y)=\coth y-y/\sinh^2y$. For $y>0$,
$$
 \tfrac23\tanh y\le h(y)\le\tanh y .
$$
The upper bound is $y\ge\tanh y$. The lower one follows from $3\sinh y+\sinh^3y-3y\cosh y\ge0$, whose derivative is $3\sinh y(\sinh y\cosh y-y)\ge0$. By concavity of $\tanh$ we obtain
$$
 \tfrac23\min(1,\beta/\alpha)\tanh(\alpha x)\le q\le\tanh x.
$$

Differentiating twice gives
$$
 \frac{(\beta^2-\partial_x^2)(F-G)}{\delta F\,\operatorname{sech}^2 x}
 =
 2\alpha\frac{\cosh x\cosh((1-\alpha)x)}{\sinh(\alpha x)}q
 -\frac{\alpha(1-\alpha)-\beta(1-\beta)G/F}{\delta}.
$$
For instance $R=\sinh(\beta x)/\sinh(\alpha x)$ satisfies
$R''+2\alpha\coth(\alpha x)R'=(\beta^2-\alpha^2)R$ and $R'=\delta q R$.
The first term on the right is at least $\tfrac43\min(\beta,\alpha)>\alpha$. Since $(\log(G/F))'=\delta(\tanh x-q)$, the subtracted quotient is at most its value at zero,
$$
 \alpha\left[1-(1-\beta)\frac{2^\delta-1}{\delta}\right]\le\alpha .
$$
Thus $(c^2-\partial_r^2)|J_\beta(r)|\ge0$ on the line. The functions are smooth at zero and decay together with their first two derivatives, by the expansion used in Section 5. Taking a Fourier transform and bounding its modulus by the integral of this nonnegative function gives (K12).

If $\beta<\alpha$, (K12) and the zero-frequency test imply $|\widehat J_\beta|\le\widehat O_\beta\le\widehat E_\beta$. For $\beta>\alpha$, we get $|\widehat J_\beta|\le\widehat E_\beta$ and must still check $\widehat J_\beta\le\widehat O_\beta$.

**Upper bound at $\beta>\alpha$.** For $\xi^2\ge5/4$, use the first term of the odd series and the bound on the even series
$$
 \widehat O_\beta(\xi)\ge\frac{2cd}{d^2+\xi^2},\qquad
 c^2\widehat E_\beta(0)\le C:=c+\frac{c^2(1-2c)}{2-c}.
$$
Here all absolute binomial coefficients from $n=2$ on sum to $1-\beta$. The requisite inequality
$C/(c^2+\xi^2)\le 2cd/(d^2+\xi^2)$
is equivalent to $\xi^2\ge1+c-c^2$, by multiplication and cancellation using $c<1/2$. This proves the claim at those frequencies by (K12).

At lower frequencies a sign estimate suffices. Put $r=2x>0$, $u=e^{-r}$. Direct rearrangement gives
$$
 -2J_\beta(r)=D(x)-R_1(x),\qquad D(x)=\frac{\sinh(\delta x)}{\sinh(\alpha x)},
$$
$$
 R_1(x)=e^{\beta x}[(1+u)^\beta-(1+u)^\alpha]
         -[(1+u)^\alpha-1]D(x).
$$
The even function $D$ is positive definite. Indeed Euler's product for $\sinh$ expresses it as $\delta/\alpha$ times a product of ratios
$(1+\delta^2 x^2/(\pi n)^2)/(1+\alpha^2 x^2/(\pi n)^2)$.
Each ratio is a convex combination of the constant one and a rescaled $(1+x^2)^{-1}$, both positive definite by the elementary Fourier transform of an exponential. Finite products preserve this property by tensoring Gram vectors, and pointwise limits preserve it. As $D$ is integrable, its Fourier transform is nonnegative.

We have $(\delta/\alpha)e^{-\alpha x}\le D(x)\le\delta/\alpha$ by $\sinh(\delta x)\ge\delta x$, $\sinh(\alpha x)\le\alpha x e^{\alpha x}$ and convexity. Thus $R_1\ge0$. Indeed its first term is at least $\delta(1+u)^\alpha\log(1+u)\ge\delta u$, and its subtracted term is at most $\alpha u\,\delta/\alpha$. To see the logarithmic inequality put $v=1+u\in[1,2]$ and use $1+\alpha\log v\ge v^{1-\alpha}$ by comparison of derivatives, then differentiate $v^\alpha\log v-v+1$.

For an upper bound use
$$
 (1+u)^\beta-(1+u)^\alpha
 \le\delta(1+u)\log(1+u)\le\delta(u+u^2/2).
$$
Also $(1+u)^\alpha-1\ge\alpha u(1-u/6)$ by Taylor's formula, and
$D(x)\ge(\delta/\alpha)(1-\alpha^2 x^2/6)$ since
$(1-y^2/6)\sinh y\le y$ by the power series. Together these lower bounds give
$$
 [(1+u)^\alpha-1]D(x)
 \ \ge\ \delta u(1-u/6-\alpha^2 r^2/24).
$$
The inequality is automatic when the right side is negative. Hence at every frequency,
$$
 \widehat J_\beta(\xi)\le\int_0^\infty R_1(r/2)\,dr
 \le\delta\left(\frac1d+\frac1{2(2-c)}-1+\frac1{12}+\frac1{27}\right)
 <\frac{16}{61},
$$
using $d>0.56$, $2-c>1.56$, $\delta<0.21$. But $\widehat O_\beta(\xi)\ge 2cd/(d^2+\xi^2)\ge16/61$ for $\xi^2\le5/4$ since $1/3\le c\le1/2$. This completes (K11).

**Abstract attainability.** Use the unmodulated cocycle of Section 5 with exponent $\beta$ in the measure. For the discarded even and odd kernels in logarithmic variables take the inverse Fourier transforms of $(-\widehat J_\beta)_+$ and $(\widehat J_\beta)_+$, respectively. They are integrable in frequency by (K12). By (K8) their kernels lie between zero and $E_\beta,O_\beta$ in positive matrix order, as follows by integrating against squared moduli of exponential sums. Restore the factor $(ab)^{\beta/2}$ by diagonal congruence. The two discarded kernels have difference $-\mathcal J$ by Fourier inversion. Applying the projection construction in Section 5 gives (K6) exactly. Cutting off frequencies $\nu>1$ as there gives smooth vectors with $V(t)\sim |t|^\beta$ and (K1). Thus the interval in (K11) is optimal for these time constraints. Additional microscopic information can restrict it further.

## 7. Stronger bounds with a spatial profile

Suppose (13) of the projection calculation holds with the length scale regularly varying of some index $\beta>0$, allowing it to differ from the target exponent $\alpha=2/3$ in (K1). Let $\rho=(\mathbb E\sqrt{|X|})^2/m$ and $\Pi=\Pi_{10}+\Pi_{01}$ as in [the calculation of the lowest angular momenta](scalar.md). We show that (K1) requires
$$
 \frac{2\rho}{\beta}\le\widehat E_\beta(0)+\widehat J_\beta(0).
 \tag{K13}
$$
In particular **if $\rho\ge0.844$, then $\beta<0.716$**. For the same shape threshold, if also $\beta\ge0.662$, a nonvanishing contribution to the time-odd vector must come from $\Pi$.

Indeed $V$ is regularly varying of index $\beta$ by the mass assumption, hence the limits of Gram kernels in Section 3 hold directly with normalization $V(T)$, without averaging, and $0.586<\beta<0.8761$. To see the last assertion directly apply (K6)–(K9) to this exponent, using $\beta\le1$ from $V(T)=O(1+T)$. With the logarithmic times normalized individually by $\sqrt{V(Te^u)}$, the limiting kernel of the projected backward-forward pairing is $E_\beta-O_\beta+J_\beta$. The single-site density kernel is
$$
 H_\beta(z)=
 \frac{\mathbb E\min(|X|,e^{-\beta|z|}|X'|)}{2m e^{-\beta|z|/2}},
 \qquad \int H_\beta=2\rho/\beta .
$$
Here $X'$ is an independent copy. This follows from (5), the proof of (14) with exponent $\beta$, and the survival integral for the minimum. Explicitly $h(v)=e^{v/2}\Pr(|X|>e^v)$ gives $H_\beta(z)=\int h(v)h(v+\beta z)\,dv/(2m)$ and $\int h=2\mathbb E\sqrt{|X|}$.

Put $Y_{T,L}=L^{-1/2}\int_0^L O_{Te^u}/\sqrt{V(Te^u)}\,du$. For each such real superposition, the projected even norm squared dominates the single-site norm squared. The projected odd norm squared is at most $2/5$ of the total odd norm squared plus $3/5$ of the norm squared in $\Pi$, by (8). The difference of the projected even and odd squared norms tends at fixed $L$ to the integral of $E_\beta-O_\beta+J_\beta$ against $(1-|z|/L)_+$. All normalized pairings are bounded by one, so this passage follows by dominated convergence. Letting $L\to\infty$ gives
$$
 \frac35\liminf_{L\to\infty}\liminf_{T\to\infty}\|\Pi Y_{T,L}\|_2^2
 \ \ge\
 \frac{2\rho}{\beta}-\widehat E_\beta(0)-\widehat J_\beta(0)
                   +\frac35\widehat O_\beta(0).
 \tag{K14}
$$
The norm squared in $\Pi$ cannot exceed the total, which tends in these limits to $\widehat O_\beta(0)$. This proves (K13).

For $\beta\ge0.662$ in the permitted range,
$\widehat E_\beta(0)+\widehat J_\beta(0)-2\rho/\beta$
strictly decreases. The first term of the even series after subtraction is $2(1-\rho)/\beta$, nonincreasing by Cauchy–Schwarz. The remaining positive even terms have logarithmic derivative at most
$(1-2\beta)/[\beta(1-\beta)]+1/(4-\beta)<0$ by their product formulas. Use Section 4 for strict decrease of $\widehat J_\beta(0)$ and increase of $\widehat O_\beta(0)$. At $\rho=0.844$, the left minus right side of (K13) exceeds $0.004$ for $\beta=0.716$, while the right side of (K14) exceeds $0.009$ for $\beta=0.662$. These are rational certificates from the code of Section 4 with the loop and the last two lines replaced respectively by

```python
for b in [F(716,1000), F(662,1000)]:
```

and

```python
    val = E+J-2*F(844,1000)/b - (F(3,5)*O if b<a else 0)
    assert val+err < (-F(9,1000) if b<a else -F(4,1000))
```

The same error bound applies since the even and odd binomial tails are disjoint and the extra odd coefficient has modulus below one. Increasing $\rho$ only strengthens both obstructions. These tests concern a hypothesized scaling profile, without presupposing that the XXX chain has one.
