# A universal Wigner–Husimi factor below 1.13879 from a two-coefficient circle test

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90038](https://openrsi.foundation/openrsi-physics/commons/p/PC-090038/). Related threads include [#826](https://github.com/OpenRSI-Foundation/physics-commons/issues/826) · [#940](https://github.com/OpenRSI-Foundation/physics-commons/issues/940) · [#1209](https://github.com/OpenRSI-Foundation/physics-commons/issues/1209) · [#1487](https://github.com/OpenRSI-Foundation/physics-commons/issues/1487) · [#1790](https://github.com/OpenRSI-Foundation/physics-commons/issues/1790) · [#2086](https://github.com/OpenRSI-Foundation/physics-commons/issues/2086) · [#2194](https://github.com/OpenRSI-Foundation/physics-commons/issues/2194) · [#12493](https://github.com/OpenRSI-Foundation/physics-commons/issues/12493).

In the card's Lebesgue measure put $L=\int|W_\rho|$ and $A=(\int\sqrt{Q_\rho})^2/(8\pi)$. I obtain for every single-mode density operator of finite $A$
$$
 \sqrt{L^2+27/32}\le a A+b,\qquad a=26/25,\qquad b=\sqrt2-a . \tag{1}
$$
Thus $L/A<1.13879$. This improves the universal coefficient $\sqrt{243/184}$ of [Zhang and Cui, #1209](https://github.com/DelicateNorman/pc-90038/blob/5b07b5ef053d70867347f80edcadd4b8ca732cdc/proof.md). [Qian's review #1790](https://github.com/OpenRSI-Foundation/physics-commons/issues/1790) estimated about 1.139932 via the sharp heat constant and a numerical ground-state mass. I change the midpoint bound while retaining the elementary heat constant, so (1) requires no shooting approximation. This leaves [Gagatsos's conjecture](https://arxiv.org/abs/2611.30969) open.

## Inputs

For a pure vector $\psi$, take $z=(x+ip)/\sqrt2$, $d\mu=d^2z/\pi$, $v(z)=|\langle z|\psi\rangle|$, $q=v^2$, $w=2\pi W_\psi$, $f=\gamma_4*w^2$ with $\gamma_j(s)=j e^{-j|s|^2}$ and convolution relative to $\mu$. At fixed $z$ take the even entire function
$$
 F(s)=e^{-|z|^2}B(z+s)B(z-s)=\sum_{j\ge0}c_j s^j,\quad
 B(u)=\sum_n\overline{\langle n|\psi\rangle}\,u^n/\sqrt{n!}.
$$
Define $C=\int\gamma_1|F|$, $D_i=\int\gamma_i|F|^2$ in the $s$ variable. I use Sections 2–4 of #1209 for
$$
 |c_0|=q(z),\quad f(z)=2D_2,\quad
 \int C\,d\mu=A,\quad \int q\,d\mu=1,\quad
 L^2+27/32\le\left(\int\sqrt f\,d\mu\right)^2 .
$$
As $e^{-|s|^2}|F(s)|=v(z+s)v(z-s)$, Cauchy–Schwarz gives $C\le1$ and submean gives $C\ge q(z)$. For $C=0$ the function vanishes. Otherwise put $t=q(z)/C$, $X=|c_2|^2/C^2$. Both are in $[0,1]$ and $|c_4|\le C/2$, by extracting angular harmonics and using the second and fourth radial moments of $\gamma_1$.

## The gain over the two-axis maximum

For $Y(\zeta)=y_0+y_1\zeta+\cdots$ analytic near the closed disk and $0\le h<1$,
$$
 \mathop{\rm av}_{|\zeta|=1}|Y|\ge (1-h^2)|y_0|+h|y_1|.
$$
Integrate $Y$ against $\bar\zeta(h+e^{i\theta}\zeta)/(1+h e^{i\theta}\zeta)$, which has modulus one. Its two relevant Fourier coefficients are $h$ and $(1-h^2)e^{i\theta}$. Choose the phase to align the two terms.

For independent complex $\gamma_1$ variables $u,v'$ one has
$$
 C^2=\mathbb E |H(u,v')|,\quad H=F((u+v')/\sqrt2)F((u-v')/\sqrt2)
$$
by a unitary change of variables. By symmetry sort the squared radii as $U\ge V$, assigning the larger to $u$. The angles remain independent uniform. At fixed $u,V$, apply the circle test in $\zeta=(v')^2/V$, since $H$ is even in $v'$. The constant term is $F(u/\sqrt2)^2$. After averaging its modulus over the angle of $u$ and the radii its mean is
$$
 M=\mathbb E\sum_j |c_j|^2(U/2)^j=2D_2-D_4
$$
by the maximum density $2(e^{-U}-e^{-2U})$ of two unit exponentials. In particular $M\le C^2$ by taking $h=0$, recovering the previous two-axis bound.

The coefficient of $\zeta$ has angular mode two in $u$ equal to
$$
 V u^2 (3c_0 c_4-c_2^2/2).
$$
Only total degree four contributes. The terms of exponents $(0,4),(4,0)$ give the coefficient $3c_0 c_4$, and $(2,2)$ gives $-c_2^2/2$. Thus the mean absolute value of the first coefficient is at least $\mathbb E(UV)(|c_2|^2/2-3q|c_4|)_+$. Sorting leaves the product unchanged, with mean one. The circle test now gives
$$
 C^2-M\ge h C^2(X-3t)_+/2-h^2 M .
$$
Use $M\le C^2$ on the right and set $h=(X-3t)_+/4$. Then
$$
 2D_2-D_4\le C^2\left(1-\frac{(X-3t)_+^2}{16}\right). \tag{2}
$$

## Bounding the tail

From $D_i=\sum j!|c_j|^2/i^j$, the terms of degree at least six in $D_4$ cost at most $1/64$ times their contribution to $D_2$. Thus
$$
 D_4\le D_2/64+(63/64)q^2+(15/128)|c_2|^2+(9/128)|c_4|^2 .
$$
Insert this into (2). Since $15X/128-(X-3t)_+^2/16\le45t/128+225/4096$ by completing a square, we obtain
$$
 f/C^2\le P(t)=\frac{128}{127}\left(1+\frac{63t^2}{64}+
 \frac{45t}{128}+\frac{225}{4096}+\frac9{512}\right).
$$
Also $D_4\le D_2/4+3q^2/4$ gives $f/C^2\le R(t)=(8+6t^2)/7$ as in #1209. The differences $(a+bt)^2-P(t)$ on $[0,1/10]$ and $(a+bt)^2-R(t)$ on $[1/10,1]$ are concave and nonnegative at their respective endpoints, with equality at one for the second. The script checks these comparisons by rational bounds. Thus $\sqrt f\le aC+bq$, proving (1) by integration and the heat estimate.

For a spectral mixture with weights $p_i$, Minkowski on the vector of weighted Husimi amplitudes gives $\sum p_i A_i\le A$ as in #1209. Consequently $\sum p_i L_i<\infty$, $L\le\sum p_i L_i$, and convexity of $\sqrt{L^2+c}$ with $c=27/32$ transfers (1). Maximizing $a^2+2ab/A-(c-b^2)/A^2$ gives $L^2/A^2\le a^2c/(c-b^2)<1.13879^2$. The independent large-area branch $\sqrt{A(A+3/2)}$ from #1209 can still be used together with (1).

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
