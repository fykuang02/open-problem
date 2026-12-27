# PC-91148 · Compactness and optical slaving of exact small-mass pulses

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091148/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10155) · [Log](log.md) · [Checks](check.py)

## Partial result

Fix $c>\sqrt 2$ and a finite budget $E>0$. Consider **any** exponentially localized nonzero solution in the question with

$$
 \int_{\mathbb R} (f_0^2+f_1^2)\,dx\le E.
$$

Neither a uniform decay rate nor a bound on the individual localization constants is imposed. There is no sign or symmetry condition. Pair the two bonds meeting at a light mass and put
$$
 A(x)=f_0(x),\quad B(x)=f_1(x+1),\quad R=A+B,\quad D=A-B,
 \qquad \Phi(u)=u/2+u^2/4.
$$
Subscripts $+$ and $-$ on functions translate their arguments by $+2$ and $-2$ respectively. Then, for sufficiently small mass ratio $m$,

1. $|A(x)|+|B(x)|\le C e^{-\alpha\,\mathrm{dist}(x,S)}$ for a nonempty set $S$ of at most $N$ centers. The constants $C,\alpha>0$ and $N$ depend only on $c,E$. In addition $\|R\|_\infty\ge\eta(c,E)>0$.
2. For every fixed nonnegative integer $k$, uniformly as $m\to0$,
$$
 \|R\|_{C^k}\le C_k,\qquad
 \left\|D-\frac{m}{2(1+R)}\big(\Phi(R_-)-\Phi(R_+)\big)\right\|_{C^k}
 \le C_k m^2 .                                                   \tag{1}
$$
Here the norm includes the supremum of each derivative through order $k$. Together with the finite set of centers this gives $\|D\|_2\to0$, excluding a broad optical train carrying a nonvanishing part of the budget.
3. Along any sequence with $m\to0$ a subsequence decomposes, in $L^2$ and every fixed $C^k$, into a finite nonzero number of mutually separating translates. Each limiting pair is $(A,B)=(U/2,U/2)$ with $U$ a strictly positive exponentially decaying solution of
$$
 c^2 U=T*\Phi(U),\qquad T(x)=(2-|x|)_+ .
$$
Each such core obeys $\max U>c^2-2$. In particular any bounded-budget accumulating family has $\liminf_{m\to0}\max R>c^2-2$ along the family.

This is a necessary condition on an accumulating family. It neither constructs the mass sequence nor rules out exact cancellation of radiation. Families with unbounded integrated squared strain are outside the compactness theorem. The results concern the exact quadratic force $F(u)=u+u^2$ on the entire real line.

## 1. Three identities

Constants denoted by $C$ may change from line to line. Every individual profile is smooth with exponentially decaying derivatives of every fixed order. The equation first gives decay of the second derivative, then the first derivative has zero limits by localization, and differentiation gives the rest. No uniform constants are used here.

Let $U_0=(F(A)+F(B))/2=\Phi(R)+D^2/4$ and $V_0=(F(A)-F(B))/2=(1+R)D/2$. Define heavy and light displacement derivatives $P,Q$ by integrating from $-\infty$,
$$
 c^2 P'=F(A)-F(B_-),\qquad mc^2Q'=F(B)-F(A).
$$
Both vanish also at $+\infty$, since integrating the $A$ equation yields $\int F(A)=\int F(B)$. Direct substitution and integration give
$$
 A'=Q-P,\quad B'=P_+-Q,\quad R'=P_+-P,\quad
 R(x)=\int_x^{x+2}P(s)\,ds,\qquad 2Q=D'+P+P_+ .
$$
Thus for $\delta^2=mc^2/2$,
$$
 \delta^2D''+aD=\delta^2 G,\qquad a=1+R,\quad G=-P'-P'_+.          \tag{2}
$$
Since $V_0=-mc^2 Q'/2$, integrating the equation for $P$ gives
$$
 c^2P(x)=\int_{x-2}^x U_0(s)\,ds-\frac{mc^2}{2}(Q+Q_-).
$$
Integrating once more over a length-two interval yields
$$
 c^2 R=T*U_0-\frac{mc^2}{4}(R_-+2R+R_++D_+-D_-).                \tag{3}
$$

Finally, with $W(u)=u^2/2+u^3/3$, the derivative of
$c^2(P^2+mQ^2)/2+W(A)+W(B)$ equals $P_+F(B)-PF(B_-)$. The flux identity is therefore
$$
 \frac{c^2}2(P^2+mQ^2)+\frac{R^2}4+\frac{R^3}{12}
        +\frac{1+R}4D^2
 =\int_{x-2}^x P(s+2)F(B(s))\,ds.                             \tag{4}
$$
It is essential that the right side uses the heavy velocity, and that the potentially indefinite cubic terms on the left combine as displayed.

## 2. Bounds independent of the original localization

Let $M=\max(\|A\|_\infty,\|B\|_\infty)$. Each second derivative is at most $C(M+M^2)/m$ in absolute value. At an extremum attaining $M$ in modulus, Taylor's bound keeps that modulus above $M/2$ for an interval of length at least $c_1\sqrt{m/(1+M)}$. The budget gives $M\le C m^{-1/3}$ for $m\le1$.

The positive operator $T*/(2c^2)$ has supremum norm $2/c^2<1$. Invert $I-T*/(2c^2)$ in (3) by a Neumann series. The term $T*(R^2+D^2)/(4c^2)$ is nonnegative and uniformly bounded by the budget. The remaining shifted terms cost $O(mM)$. Consequently
$$
 \|R\|_\infty\le C,\qquad R\ge-Cm^{2/3},\qquad a\ge1/2
$$
for sufficiently small $m$. In particular the left side of (4) controls $P^2+R^2+D^2$. On any interval of length two, $\int |F(B)|\le\sqrt{2E}+E$. Taking suprema in (4) first gives $\|P\|_\infty^2\le C\|P\|_\infty$ and then uniform suprema for $R,D$. From now on all coefficients and first derivatives of the force on this bounded strain range are uniformly bounded.

### A uniform estimate away from large values

Let $\mathcal H=\{x:|R(x)|+|D(x)|\ge b\}$ for a sufficiently small fixed $b>0$. Use the weight
$$
 \rho(x)=\exp\big(\alpha\min\{\mathrm{dist}(x,\mathcal H),L\}\big),
 \qquad |g|_\rho=\sup_x \rho(x)|g(x)|,
$$
with arbitrary finite $L$ and $\alpha>0$ so small that $2e^{2\alpha}/c^2<1$. For an empty $\mathcal H$ use $\rho=1$. Put $e_*=1$ if the set is nonempty and $e_*=0$ otherwise. All estimates below are independent of $b$ sufficiently small and of $L$.

Write $X=|R|_\rho$, $Y=|D|_\rho$, $Z=|P|_\rho$. Bounded shifts cost at most $\exp(\alpha|\text{shift}|)$, uniformly in $L$. Since $|R^2+D^2|_\rho\le b(X+Y)+Ce_*$, (3) with the weighted Neumann bound implies
$$
 X\le C[e_*+(b+m)(X+Y)] .                                         \tag{5}
$$
We have $|P'|_\rho+|G|_\rho\le C(X+Y)$. Taylor's formula over an interval of length $\delta$ in (2) gives
$$
 |D'|_\rho\le C\delta^{-1}(X+Y).
$$
The integral formula for $P$ and $2Q=D'+P+P_+$ now give
$$
 Z\le C[X+e_*+(b+\sqrt m)(X+Y)+m Z] .
$$
The flux identity and $|F(B)|_\rho\le C(X+Y)$ give $Y^2\le C Z(X+Y)$. It follows from these estimates that
$$
 X+Y\le C(X+Z)\le C'[e_*+(b+\sqrt m)(X+Y)].
$$
Choose $b$ small, then $m$ small and absorb. Nontriviality requires $e_*=1$. Let $L$ grow to infinity. We obtain the stated exponential majorant about $\mathcal H$ for $R,D,P$. It remains to reduce $\mathcal H$ to a uniformly bounded collection of centers. The fast oscillator could in principle make very narrow peaks.

At every point of $\mathcal H$ the left side of (4) is at least $c_2 b^2$. Uniform boundedness of $P,B$ and Cauchy–Schwarz imply
$$
 \int_{x-2}^x |B(s)|^2 ds\ge c_3 b^4 .
$$
A maximal set $S\subset\mathcal H$ of points at least two apart has at most $E/(c_3 b^4)$ elements. Every point of $\mathcal H$ is within two of $S$. This proves uniform exponential control around finitely many centers even for narrow optical peaks. In particular $R,D,P,P',G$ and $R'$ have bounded first norms. Below, $|\cdot|_\rho$ uses the uncapped weight based on $S$.

## 3. Uniform differentiability through the singular limit

First, every fixed derivative has a crude weighted bound by some power of $\delta^{-1}$. The bound on $D'$ was just proved. Use $R'=P_+-P$, the formula for $P'$ and (2) recursively, noting that products of weighted-bounded functions remain weighted-bounded since $\rho\ge1$. In particular, for each fixed derivative $Y$ of $D$ we can use
$$
 \|Y\|_1\le C_k(1+\log(1/\delta)\|Y\|_\infty) .                 \tag{6}
$$
Indeed take intervals of radius $C_k'\log(1/\delta)$ about the bounded number of centers, with $C_k'$ large enough to integrate the polynomially costly exponential bound to at most one outside.

We prove by induction on $k\ge0$ that
$$
 \|D^{(k)}\|_\infty+\delta\|D^{(k+1)}\|_\infty\le C_k\delta^2 .  \tag{7}
$$
At this step all derivatives of $R$ through order $k+1$ are bounded in first and supremum norms. For orders zero and one this follows from Section 2. For the remaining orders use $R''=P'_+-P'$ and the expression for $P'$ depending polynomially on $R,D$ and shifts through order $k-1$, with the previous induction steps and (6). Put $Z=D^{(k)}$. Its supremum is already bounded by Section 2 or the preceding induction step. Consequently
$$
 \|G^{(k)}\|_\infty\le C_k,\qquad
 \|G^{(k+1)}\|_1\le C_k(1+\|Z'\|_1).
$$
For the last estimate one may use $G$ as a polynomial in $R,D$ and their shifts. Each term containing $Z$ of order $k$ and no higher derivative either has another differentiated factor with bounded first norm, or, when $k=1$, is a product of two first derivatives. In the latter case $\|D'\|_1$ is bounded by (6) and the step $k=0$. At $k=0$ the ordinary chain rule suffices.

Define
$$
 H_k=\delta^2 G^{(k)}-\sum_{j=1}^k {k\choose j}a^{(j)}D^{(k-j)} ,
 \qquad \delta^2 Z''+aZ=H_k .
$$
Its supremum is at most $C_k\delta^2$. Differentiating the sum, separate the sole term with $Z$,
$$
 H_k'=-k a' Z+J_k,\qquad
 \|J_k\|_1\le C_k\delta^2(1+\|Z'\|_1).
$$
Indeed each other product has an $a$ derivative bounded in first norm and a $D$ derivative of order at most $k-1$.

Let $Y=Z-H_k/a$ and $u=(\delta^2 Z'^2+aY^2)^{1/2}$. In $(u^2)'$, the terms containing $Z'Y$ cancel. Using $Z=Y+H_k/a$ gives
$$
 u'\le C_k |a'|u+C_k(\delta^2 |a'|+|J_k|).
$$
This applies by regularizing the square root and passing to the limit at zeros. All profiles and derivatives tend to zero at the left end, and $\|a'\|_1$ is bounded. Gronwall therefore gives
$$
 \|Z\|_\infty+\delta\|Z'\|_\infty
 \le C_k\delta^2(1+\|Z'\|_1)
 \le C_k'\delta^2(1+\log(1/\delta)\|Z'\|_\infty).
$$
Absorption for small $\delta$ proves (7). Each fixed order may have its own threshold on $m$. The uniform estimate on every derivative of $R$ follows simultaneously.

Now (2) gives $D=\delta^2 G/a+O_{C^k}(\delta^4)$ since (7) holds also two degrees higher. As
$$
 c^2 G=(U_0)_--(U_0)_+-(V_0)_--2V_0-(V_0)_+ ,
$$
we obtain (1). In particular the lower bound for $\max R$ follows from nonemptiness of $\mathcal H$, the small negative part of $R$ and (7).

## 4. Limits at the finitely many centers

Take a subsequence on which the number of points of $S$ is fixed and each pairwise distance either stays bounded or tends to infinity. Group the points with bounded separation and take one representative $s_{j,m}$ per group. The bounds of Section 3 and diagonal compactness give local $C^k$ convergence for every fixed $k$ around each representative. The limit of $D$ is zero, while the limit $U_j$ of $R$ is nonnegative with $U_j(0)\ge b$ by membership in $\mathcal H$. Equation (3) gives $c^2 U_j=T*\Phi(U_j)$.

The exponential envelope is uniform about the representatives, after increasing its constant by a factor depending on the bounded group diameters. Hence
$$
 R-\sum_j U_j(\cdot-s_{j,m})\longrightarrow0,\qquad D\longrightarrow0
$$
in both $L^2$ and the supremum norm, by first restricting to fixed-radius intervals and then sending that radius to infinity. For the supremum norms of derivatives use interpolation, successively bounding the derivative of a uniformly small function by its supremum and a uniformly bounded second derivative. All required higher derivatives of the limits are bounded by local convergence and the global bounds.

The kernel is positive on $(-2,2)$, so positivity of each $U_j$ propagates from the origin to the entire line. If its maximum is $M_*>0$, then $c^2 M_*\le4\Phi(M_*)$ since $\int T=4$. Equality would propagate the maximum to every point, contradicting decay. Thus $M_*>c^2-2$. Taking a subsequence realizing any hypothetical lower limit at most $c^2-2$ contradicts the same argument. This finishes the proof.

## Relation to earlier work and verification

The light midpoint and heavy separation coordinates have antecedents in [Hoffman and Wright, Section 1](https://arxiv.org/pdf/1703.00026). [Faver and Hupkes, Section 1.4](https://arxiv.org/pdf/2207.05121) discuss the vanishing of periodic amplitudes. [Lustri](https://arxiv.org/abs/1905.07092v2) studies cancellation using exponential asymptotics. For comparison, [the monoatomic initial-value approximation, Theorem 1](https://arxiv.org/pdf/2003.00046) controls evolution on a fixed time interval from data close to a chosen scalar solution. Here localization at spatial infinity supplies the estimates, with no prescribed limiting core. The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10155) reports three individual mass ratios at one speed. No numerical certificate from it is an input here. The contribution here is an a priori compactness and all-fixed-derivative estimate for arbitrary **exact** localized profiles under a common integral budget. The weighted estimate derived from (4) and the absorption in Section 3 are what permit the original localization constants to vary. These bounds do not fix a beyond-all-orders radiation coefficient.

Run `python -B -I -X utf8 check.py` in this directory with Python 3. The [output](check_output.txt) checks the finite algebraic identities in rational arithmetic. The asymptotic arguments are analytical. The platform specifies expert review and provides no official checking program.
