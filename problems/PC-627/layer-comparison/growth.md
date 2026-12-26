# Growth of a plane susceptibility from two smaller scales

Consider the zero-field nearest-neighbour Ising ferromagnet on $\mathbb Z^3$ with strictly positive couplings $K_k=\beta J_k$, one term per undirected bond. Use the subcritical two-point function $G(x)$, susceptibility $\chi=\sum_x G(x)$, exponential lengths $\xi_k$ and plane sums
$$
S_k(n)=\sum_{x_k=n}G(x),\qquad B_k=S_k(0).
$$

**Claim.** For distinct axes $i,j$ and $0<\beta\le\beta'<\beta_c(J)$ with $\xi_i(\beta),\xi_j(\beta)\ge 10^5$,
$$
\frac{B_i(\beta')}{B_i(\beta)}
\ \ge\ \frac{1}{2\cdot27^p}
\left(\frac{\xi_j(\beta')}{\xi_j(\beta)}\right)^p,
\qquad p=\frac5{49}. \tag{G1}
$$
Together with $\xi_i B_i\le\chi$ and $\xi_j\gtrsim_J\sqrt{\chi}$, this gives
$$
\chi\gtrsim_J \xi_i\xi_j^{5/49},\qquad
B_i\gtrsim_J\chi^{5/98},\qquad
\xi_i\lesssim_J\chi^{93/98}
$$
near criticality, by fixing the initial parameter in (G1). In particular $\max_i\xi_i/\min_j\xi_j\lesssim_J \chi^{22/49}$. The argument for (G1) works along a coordinatewise increasing segment of positive subcritical coupling vectors as well. It leaves the boundedness of the ratios of the different axial lengths open.

We use the plane profile from [Planes §§2–3](../fixed-ratios/planes.md),
$$
\tfrac12 B_k r_k^n\le S_k(n)\le B_k r_k^n,\qquad
S_k(n+l)\le r_k^l S_k(n),\qquad r_k=e^{-1/\xi_k},\quad n,l\ge0,
$$
and the coordinate reflections, continuity and monotonicities proved there. Give $X$ the law $G(x)/\chi$. For $v\ge0$ and $N=\lfloor v\xi_k\rfloor+1$, shifting the positive and negative tails gives
$$
\Pr(|X_k|>v\xi_k)\le r_k^N(1+B_k/\chi)
\le (1+1/\xi_k)e^{-v}. \tag{G2}
$$

## 1. Probability of a narrow strip

Write $L=\xi_j$, $r=e^{-1/L}$, $a=1/30$ and $\epsilon=1/10^5$. We show
$$
\Pr(|X_j|\le aL)\le 0.056 \qquad(L\ge1/\epsilon). \tag{G3}
$$
All terminating decimals in this argument are exact rationals.

Put $s_n=S_j(n)/B_j$. For $d=0,1$ every finite principal submatrix of $(s_{u+v+d})_{u,v\ge0}$ is positive semidefinite. Indeed take matching transverse square sums in the layers indexed by $u$, reflect through a site or bond plane and pass to the area-normalized limit as in [Planes §2](../fixed-ratios/planes.md). The ratios $s_n/r^n$ decrease weakly to some $c\ge1/2$. For any finite set of indices append a further index $M$ larger than all of them. The Schur complement at $M$ subtracts
$$
\frac{s_{u+M+d}s_{v+M+d}}{s_{2M+d}}
\ \longrightarrow\ c r^{u+v+d}
$$
from each matrix entry. Add back $(c-1/2)r^{u+v+d}$, a positive semidefinite matrix. Thus for each $d$ the same positivity holds for the sequence
$$
R_n=2s_n-r^n .
$$
The two-by-two principal minors on successive indices, using both parities, show that $R$ is log-convex. It is nonnegative by the profile and $R_0=1$.

Here is a useful bound for any nonnegative, summable, log-convex sequence $f_n$ with $f_0=1$ and total $W$. Its tails $W_k=\sum_{n\ge k}f_n$ are log-convex by summing $f_{n+1}\le\sqrt{f_n f_{n+2}}$ and applying Cauchy–Schwarz. Consequently $W_m\ge W(1-1/W)^m$ for $m\ge1$ by the monotone ratios, with the case $W=1$ immediate. For $x=1-1/W$ this gives
$$
\sum_{n=0}^{m-1} f_n\le\sum_{n=0}^{m-1}x^n
\le \frac{m}{1+(m-1)/(2W)}. \tag{G4}
$$
For the second inequality, $m-\sum_{n<m}x^n=(1-x)\sum_{n<m}(m-1-n)x^n$. Pairing $n$ with $m-1-n$ bounds the last sum below by $\frac{m-1}{2}\sum_{n<m}x^n$.

Apply (G4) separately to $r^n$ and $R_n$. Write $U=\sum_{n\ge0}r^n$, $W=\sum_{n\ge0}R_n$, $z=W/L$, $m=\lfloor aL\rfloor+1$. Then
$$
L\le U\le L+1,\qquad \chi/B_j=U+W-1.
$$
The bounds on $U$ follow from $1-e^{-1/L}\le1/L$ and $e^{1/L}-1\ge1/L$. Counting the central layer twice in the numerator for an upper bound and setting
$$
A=a+\epsilon,\qquad t=(a-\epsilon)/2,\qquad
v=(1+\epsilon)/(1+\epsilon+t),
$$
we obtain
$$
\Pr(|X_j|\le aL)
\le \frac{A}{1+z-\epsilon}\left(v+\frac{z}{z+t}\right)
\le 0.056 .
$$
Indeed $m/L\le A$ and $(m-1)/(2L)\ge t$. For the last inequality put $b=0.056$ and clear denominators. The quadratic
$$
bz^2+[b(1-\epsilon+t)-A(v+1)]z+t[b(1-\epsilon)-Av]
$$
has positive leading coefficient and negative discriminant, verified in §4.

## 2. Mass outside the central part of a plane

Use the events
$$
E=\{|X_i|\le 0.3\xi_i\},\quad H=\{|X_j|\le aL\},\quad
D=\{|X_j|\le L\}.
$$
For any fixed coordinates other than $j$, $G$ decreases weakly in $|x_j|$. Hence
$$
\Pr(E^c\cap H)\ge u\Pr(E^c\cap D),\qquad
u=\frac{2\lfloor aL\rfloor+1}{2\lfloor L\rfloor+1}\ge a-\epsilon .
$$
For the last inequality one may use $(2aL-1)/(2L+1)$. Subtracting the mass in $H$ and restoring its part outside $E$ gives
$$
\Pr(E\cap H^c)\ge (1-u)\Pr(E)+u\Pr(D)-\Pr(H)
>0.359(0.6+\epsilon).
$$
Here use (G2) at $0.3$ and $1$ and (G3). The lower bound on $\Pr(D)$ used in this substitution exceeds the one on $\Pr(E)$, so replacing $u$ by its lower bound is valid.

Let $\mu$ assign to each $x$ on the plane $x_i=0$ its full-space weight $G(x)$. The central $i$ layer maximizes the mass in $H^c$ among all layers by coordinate monotonicity. There are at most $(0.6+\epsilon)\xi_i$ layers in $E$, and $\chi/\xi_i\ge B_i$. This proves
$$
\mu(|x_j|\le aL)\le 0.641 B_i . \tag{G5}
$$

## 3. A recurrence for the central mass

At any one temperature let $Q(n)=\sum_{x_i=0,\ x_j=n}G(x)$. Reflection positivity for matching line segments parallel to the remaining axis gives $Q(n+1)^2\le Q(n)Q(n+2)$ for $n\ge0$. Divide by segment length and use summability exactly as for the plane sums. Since $Q(n)\le S_j(n)\le B_j e^{-n/L}$, the increasing successive ratios are at most $e^{-1/L}$. Thus for integers $b\ge d\ge0$,
$$
\mu(|x_j|>b)\le e^{-(b-d)/L}\mu(|x_j|>d). \tag{G6}
$$
Both tails start at the first integer strictly beyond the specified cutoff.

Set $L_0=\xi_j(\beta)$ and $L_1=\xi_j(\beta')$. For each $L\in[L_0,L_1]$ select a temperature parameter in $[\beta,\beta']$ with $\xi_j=L$, using continuity. The parameters are ordered by monotonicity. In case of a plateau, choose one representative per level. For $L_0=L_1$ the claim follows directly by Griffiths. Otherwise one can use the prescribed endpoints. Write $\mu_L,B(L)$ for the selected plane measure and its total $B_i$, and put
$$
C(L)=\mu_L(|x_j|\le 0.9L).
$$
By Griffiths the measures increase entrywise, so $C$ is nondecreasing. For $L\ge27 L_0$ in this interval, (G5) gives
$$
C(L/27)\le\mu_L(|x_j|\le aL)\le0.641 B(L).
$$
Use (G6) with $b=\lfloor0.9L\rfloor$ and $d=\lfloor0.8L\rfloor$. The factor is at most $e^{-0.1+\epsilon}<r_*=0.905$. At level $L$ the mass inside the smaller cutoff is at least $C(8L/9)$ by Griffiths. Hence
$$
B(L)-C(L)\le r_*[B(L)-C(8L/9)],
$$
and therefore
$$
C(L)\ge r_* C(8L/9)+\frac{1-r_*}{0.641}C(L/27). \tag{G7}
$$
The exponent $p=5/49$ satisfies
$$
r_*(8/9)^p+\frac{1-r_*}{0.641}\,27^{-p}>1.
$$
At the initial level (G6) with $d=0$ gives $C(L_0)\ge(1-e^{-0.9+\epsilon})B(L_0)\ge B(L_0)/2$. Consequently
$$
C(L)\ge \frac{B(L_0)}{2}\left(\frac{L}{27L_0}\right)^p
$$
up to $27L_0$ by monotonicity. Apply (G7) to extend this bound successively up to $27L_0(9/8)^m$ for positive integers $m$, stopping at $L_1$. This proves (G1) since $B(L_1)\ge C(L_1)$.

## 4. Integer checks

The following [Python 3 code](check_growth.py) uses only integer arithmetic and ratios of integers. It checks the quadratic for (G3), lower bounds for positive exponential series, the slab estimate and the fractional powers in (G7). It runs unchanged under optimization.

~~~python
from fractions import Fraction as F
from math import factorial

def verify(condition):
    if not condition:
        raise ArithmeticError("inequality failed")

def below_exp(x):
    verify(x > 0)
    return sum(x**n / factorial(n) for n in range(13))

eps, a = F(1, 100000), F(1, 30)
A, t = a + eps, (a - eps) / 2
v, b = (1 + eps) / (1 + eps + t), F(56, 1000)
linear = b * (1 - eps + t) - A * (v + 1)
constant = t * (b * (1 - eps) - A * v)
verify(b > 0 and linear**2 < 4 * b * constant)

h, r = F(3, 10), F(905, 1000)
eh, e1 = F(74082, 100000), F(36788, 100000)
verify(eh * below_exp(h) > 1 and e1 * below_exp(F(1)) > 1)
verify(r * below_exp(F(1, 10) - eps) > 1)
verify(below_exp(F(9, 10) - eps) > 2)
q, u = F(359, 1000), a - eps
slab = 1 - (1 + eps) * ((1 - u) * eh + u * e1) - b
verify(e1 < eh and slab > q * (2 * h + eps))

x, y = F(98805, 100000), F(7144, 10000)
verify(x**49 < F(8, 9)**5 and y**49 < F(1, 27)**5)
verify(r * x + (1 - r) * y / (1 - q) > 1)
print("growth inequalities verified")
~~~
