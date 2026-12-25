# Fourth and sixth angular obstructions to isospectrality with an ellipse

**Result and scope.** Partial result for [PC-8134](https://openrsi.foundation/openrsi-physics/commons/p/PC-008134/). For either length model separately, agreement through degree five with a sufficiently round ellipse forces a one-sided fourth Fourier condition on the radius of curvature. It gives rigidity, in particular, if the fourth mode vanishes. For Birkhoff billiards the seventh coefficient gives a sixth-mode condition and improves the distance estimate by a further power. The comparison table needs no a priori closeness or symmetry. We also prove rigidity for the joint data of the two models near a circle, and show why three coefficients alone cannot solve the unrestricted single-model problem.

## Statements

Normalize both perimeters to $2\pi$. Use normal angle $\theta$ and write the positive radius of curvature as $r(\theta)$, with $ds=r\,d\theta$. Put $\langle f\rangle=(2\pi)^{-1}\int_0^{2\pi} f(\theta)d\theta$. The reference ellipse has radius function
$$
 E=Q^{-3/2},\qquad Q=a+b\cos 2\theta,\qquad a>b\ge 0,\qquad \langle E\rangle=1 .
$$
Indeed its support function is the square root of a positive quadratic form in the unit normal, and the radius is the determinant of that form divided by the cube of the support function. Conversely all the indicated functions come from ellipses, by scaling an ellipse of the corresponding axis ratio. Rotate the comparison table so that $\langle r\sin 2\theta\rangle=0$ and $\langle r\cos 2\theta\rangle\le0$. Set $v=r-E$ and $v_j=\langle v\cos j\theta\rangle$.

There exist absolute $b_*>0$ and $C<\infty$ such that for $0<b<b_*$:

1. Agreement of coefficients of degrees 1, 3 and 5 in either model gives
$$
 \|v\|_{H^1}^2\le C b^2 v_4,\qquad \|v\|_{H^1}\le Cb^2 .
 \tag{1}
$$
If the aligned fourth cosine moment of $r$ is at most that of $E$, the tables are congruent. In particular this applies to every table with absent fourth mode, since $\langle E\cos4\theta\rangle=15b^2/32+O(b^3)>0$. No restriction on modes above four is imposed.

2. Agreement also at degree 7 for Birkhoff billiards gives
$$
 \|v\|_{H^2}^2\le C b^3 v_6,\qquad \|v\|_{H^2}\le Cb^3 .
 \tag{2}
$$
Thus any distinct table must have both $v_4>0$ and $v_6>0$ in the prescribed alignment.

3. If the degree 1, 3 and 5 data agree in **both** models with those of the same ellipse, then $v=0$.

For any noncircular ellipse, even outside this range, each model separately has nonelliptic analytic tables sharing its degree 1, 3 and 5 data arbitrarily close to it.

## Data and normalization

Use [Sorrentino, Theorem 1, pp. 9–10](https://arxiv.org/pdf/1309.1008#page=9) for the inner billiard and [Baracco, Bernardi and Fierobe, Theorem 6](https://arxiv.org/pdf/2504.11915#page=6) for the outer length billiard. Equality through degree five in one model is equivalent to equality of perimeter and of
$$
 L(r)=\langle r^{1/3}\rangle,\qquad
 F_c(r)=\langle r^{-1/3}+c r^{-7/3}(r')^2\rangle,\qquad
 c=\begin{cases}8/9&\text{inner},\\1/18&\text{outer}.\end{cases}
$$
The choice of ordinary versus factorial Taylor coefficients does not affect equality. Here $k=1/r$ and the arc derivative is $r^{-1}\partial_\theta$. The same substitution in Sorrentino's $I_7$ gives, after dividing by $2\pi$,
$$
 G(r)=\langle 9r^{-1}+24r^{-3}(r')^2+24r^{-3}(r'')^2-40r^{-5}(r')^4\rangle .
$$
The two mixed terms in $r''(r')^2$ cancel. With lower data already fixed, agreement at degree seven is equivalent to equality of $G$ in the inner model. Closure of each curve gives vanishing first Fourier mode, and $v$ has zero mean. The case $b=0$ follows from strict concavity in the definition of $L$.

## Uniform reduction near the circle

Throughout, the constants are uniform for the two indicated $c$ values. By the implicit function theorem at $a=1,b=0$,
$a=1+O(b^2)$ and $E=1-\tfrac32 b\cos2\theta+O(b^2)$ in every fixed smooth norm.

Set $u=r^{-1/6}$. Jensen's inequality and equality of $F_c$ give
$$
 1+36c\langle (u')^2\rangle\le F_c(r)=F_c(E)=1+O(b^2).
$$
Since $r$ takes the value one somewhere, $\|u-1\|_\infty=O(b)$ by Cauchy–Schwarz. Thus $\|v\|_{H^1}+\|v\|_\infty=O(b)$. Taylor expansion of $L$ with $\langle v\rangle=0$ yields
$$
 b v_2=\langle Qv\rangle=(1/3+O(b))\langle v^2\rangle .
 \tag{3}
$$
In particular $0\le v_2\le 3b/4+O(b^2)$ by the alignment. The entire squared norm of the second harmonic is therefore bounded by
$$
 2v_2^2\le (1/2+O(b))\langle v^2\rangle .
 \tag{4}
$$
This ensures that the higher modes control the full Sobolev norms used below. In particular $D=\langle(v')^2-4v^2\rangle\ge c_0\|v\|_{H^1}^2$ for some $c_0>0$, since the Fourier weight on $j\ge3$ is $j^2-4$.

## The fifth-order identity

The Euler derivative of $F_c$ at $E$, with respect to the normalized angular integral, is
$$
 -A Q^2-6caQ+9c(a^2-b^2),\qquad A=1/3+3c.
$$
Indeed the general expression is $-r^{-4/3}/3+(7c/3)r^{-10/3}(r')^2-2c r^{-7/3}r''$. Use $Q''=4a-4Q$ and $(Q')^2=4(b^2-(Q-a)^2)$. The quadratic part at the circle is $\langle 2v^2/9+c(v')^2\rangle$. Replacing the expansion about $E$ by this quadratic part while keeping the exact linear term costs $O(b)\|v\|_{H^1}^2$. This follows by expanding the smooth coefficient functions on $1/2\le r,E\le2$, using $E'=O(b)$ for the mixed term and bounding the varying coefficient of $(v')^2$ in the sup norm. Hence
$$
 0=F_c(r)-F_c(E)
 =-(2A+6c)a b v_2-\tfrac A2 b^2 v_4+
 \langle 2v^2/9+c(v')^2\rangle+O(b)\|v\|_{H^1}^2 .
$$
By (3) this reduces to
$$
 cD=\tfrac A2 b^2 v_4+O(b)\|v\|_{H^1}^2 .
 \tag{5}
$$
Absorption and $|v_4|\le\|v\|_2$ prove (1). Since $A/(2c)$ takes two different values, subtracting the two equations after division by $A$ gives $D=O(b)\|v\|_{H^1}^2$ for joint data, proving assertion 3.

## The seventh-order identity

In this section $c=8/9$. For $x=\cos2\theta$ the Euler derivative of $G$ at $E$ is
$$
 -9a^3-1224ab^2-(1467a^2b+360b^3)x-819ab^2x^2-225b^3x^3 .
$$
For verification, write $V=(r')^2$, $W=r''$. Before substituting $E$, differentiate the integrand with respect to $r$ holding $V,W$ fixed and add
$$
 -48(W/r^3-3V/r^4)+160(3VW/r^5-5V^2/r^6)+48(W/r^3)'' .
$$
The derivative of $G-273aF_c$ then has zero $x^2$ term. Up to its constant it is
$$
 (1627a^2b-360b^3)x-225b^3 x^3 .
$$
Because $x^3=(3x+\cos6\theta)/4$, (3) shows that pairing it with $v$ gives
$(1627/3)\langle v^2\rangle-(225/4)b^3 v_6+O(b)\|v\|_2^2$.

The quadratic part of $G$ at the circle is $\langle 9v^2+24(v')^2+24(v'')^2\rangle$. The error in using this quadratic term with the exact linear term is $O(b)\|v\|_{H^2}^2$, with no a priori bound on $r''$. For the squared second derivative the proof is the same coefficient expansion as for $F_c$, using $E''=O(b)$. For the quartic, integration by parts gives $\|v'\|_4^2\le3\|v\|_\infty\|v''\|_2$. Terms quadratic and higher in $v'$ are bounded by a constant times $b^2\|v'\|_2^2+\|v'\|_4^4$, and expansion of the remaining coefficient $r^{-5}$ only adds lower-order terms of the stated size.

Write $\widehat v_j=\langle v e^{-ij\theta}\rangle$. Combining the quadratic terms, with $a=1+O(b^2)$, yields
$$
 \sum_{j\in\mathbb Z}\frac83(j^2-4)(9j^2-46)|\widehat v_j|^2
 =\frac{225}{4}b^3 v_6 +O(b)\|v\|_{H^2}^2 .
$$
The weights dominate a fixed positive multiple of $(1+j^2)^2$ on $|j|\ge3$. Now (4) and absorption prove (2). Equality $v=0$ always implies congruence by integrating the tangent vector with $ds=E\,d\theta$.

## A limitation of the first three coefficients

For $b>0$ fix one model. The derivatives of perimeter, $L$, and $F_c$ at $E$ form a triangular nonsingular matrix on $1,\cos2\theta,\cos4\theta$, by the Euler formulas above. Add $t\cos3\theta$ to $E$ and adjust the three indicated modes by the implicit function theorem to keep all three data fixed. Positivity persists for small $t$. The zero first mode gives a closed curve, and positive radius with one full turn gives a strictly convex embedded curve. Indeed each linear projection has exactly one maximum and one minimum around the curve. For $t\ne0$ the curve cannot be centrally symmetric, because its radius has a nonzero odd Fourier component. This establishes the claimed analytic examples. They need not share later coefficients.

## Checks and context

[check.py](check.py) under Python with SymPy, run by `python -B -I check.py`, checks the Euler identities, the cancellation and the factorized frequency weights. See [output](output.txt) and [work log](log.md). There is no official checking program for this problem.

The comparison uses the coefficient formulas above. Sorrentino's Proposition 1 treats comparison within ellipses. [Bialy](https://arxiv.org/abs/2209.12765) and [Baranzini, Bialy and Sorrentino](https://arxiv.org/abs/2509.06915) give related rigidity context. The restrictions (1) and (2) apply separately to the single-model question, without integrability assumptions. They leave open nonelliptic tables satisfying all the one-sided conditions and matching every coefficient of one model. No claim is made that agreement in one model implies agreement in the other.
