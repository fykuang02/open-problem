# One switch in spring strength and reentrance in friction

**PC-91105 · partial result.** Fix $\kappa,a,\gamma>0$. As $b$ increases from zero, the alternating word and the paired word exchange their ordering **exactly once**, with nonzero slope of the difference. The switching value obeys

$$
\frac{17}{10\sqrt8}<\frac{b_*}{a}<\frac7{2\sqrt8}.
$$

Alternation wins below $b_*$ and pairs win above. For every fixed $\kappa,a$ there are also fixed choices of $b$ for which **increasing friction** gives pairs, then alternation, then pairs again. For instance $\kappa=a=1$, $b=51/50$ gives these strict winners at $\gamma=1/100,1/10,1$, respectively.

[Zhang and Cui, #9729](https://github.com/OpenRSI-Foundation/physics-commons/issues/9729) give the problem and [a proof on special parameter sets](https://github.com/DelicateNorman/harmonic-bath-patterns/blob/cf6ef0da28009a68caa57e9e6ec26cf977227e89/proof.tex). Their weak-spring path holds $a+b$ fixed. [Soga, #10304](https://github.com/OpenRSI-Foundation/physics-commons/issues/10304) reports the global optimality and equality theorem without counting switches on general paths. Combined with that result, our ordering describes the optimal periodic words up to translation and repetition. The comparison here is independent of the all-word certificate. It specializes the scalar factorization of [Soga, section 3](https://github.com/gawakkyu0603-bit/physics/blob/4ca245a0a4223bebaa8e594e57bbfd2980bad025/OpenRSI-Physics/physics-commons-pc91105/solution.md) and gives a separate exact interval proof in three variables. For background on Langevin harmonic crystals see [Bonetto, Lebowitz and Lukkarinen](https://arxiv.org/abs/math-ph/0307035).

## 1. Candidate responses

Use units $a=1$ and set $K=2+\kappa/a$, $B=b/a$, $g=\gamma/\sqrt a$, $t=\sqrt8 B$. Write $h_A=1-4J(+-)$ and $h_P=1-4J(++--)$. Thus the smaller response wins. For $\xi=\cos\theta$ and uniform angular average, the two responses are

$$
h_A=1-\frac4{\sqrt{4+g^2K}\big(\sqrt{4+g^2K}+g\sqrt{K+4B}\big)},\qquad
h_P=\left\langle\frac{\lambda^2 (K+2B-\sqrt2\xi)}{Z(\xi)}\right\rangle ,
$$

$$
Z(\xi)=\lambda^2(K+2B-\sqrt2\xi)+(1-\xi^2)(1+t\xi)^2,\qquad \lambda=g/\sqrt2 .
$$

Indeed for squared frequencies $X,Y$ at wave numbers $\theta\pm q/2$, the temperature multiplier is the angular mean of $2g^2(X+Y)/[(X-Y)^2+2g^2(X+Y)]$. This follows by setting the time derivatives of the position-position, position-velocity and velocity-velocity covariances to zero as in the two preceding submissions. The normalized power is one quarter the spin-spectrum average of one minus this multiplier. The words have spectral support at $\pi$ and $\pm\pi/2$ respectively. Substitution of $X(k)=K+2B-2\cos k-2B\cos(2k)$ gives the stated formulas, using $\langle\sin^2\theta/(A\sin^2\theta+D\cos^2\theta)\rangle=1/[\sqrt A(\sqrt A+\sqrt D)]$ for the first. In particular $h_A$ strictly increases with $t$.

Define $f>0$ by $f^2+1/(2f^2)=K+2B$ with the larger root for $f^2$. Put

$$
z=\frac1{\sqrt2 f^2}=\frac2{h+\sqrt{h^2-4}},\quad h=\sqrt2 K+t,\quad
m=tz,\quad d=z^2,\quad U=1+d-m,\quad V=1+d+m.
$$

Then $K=f^2 U$ and $K+4B=f^2 V$. Use the unique root $0<r<1$, $w=1-t^2r>0$ of

$$
(1-r)\sqrt{w/r}=\lambda f F,\qquad W=\sqrt{1+rm(2+m)},\quad F=1+rm+W. \tag{1}
$$

The left side decreases from infinity to zero while the right side is positive and nondecreasing. Define

$$
R=2\left(\frac1{1-r}+\frac{F_r}{F}\right),\quad E=rR,\quad D=1+wE .
$$

We have $h_P=\sqrt w/D$. Here is a verification to make explicit the branch of the factorization. Set $e=1/(\sqrt2 f)$, $Y=\sqrt{w/r}$, $G=1/\sqrt r$, $L=(t-\lambda Ye)/G$. Since $te=mf$, equation (1) gives $(Y-\lambda f)^2=\lambda^2 f^2+r(Y+\lambda mf)^2$. Expanding gives

$$
Z=[\lambda(f-e\xi)-Y(1-\xi^2)]^2+(1-\xi^2)(G\xi+L)^2.
$$

With $\zeta=\exp(i\theta)$ multiply the first bracket minus $i\sin\theta(G\xi+L)$ by $\zeta^2$. The resulting polynomial has constant term $(Y+G)/4$ and is zero-free in the disk. Indeed, replace $(1+t\xi)^2$ in $Z$ by $\rho^2(1+t\xi)^2$ for $0\le\rho\le1$, keeping $f,e,t$ fixed. Use $G=\sqrt{Y^2+\rho^2t^2}$, $r=\rho^2/G^2$, $L=(\rho^2 t-\lambda Ye)/G$, and $(1-r)Y=\lambda f F$. This gives the same factorization by expansion. The solution varies continuously by monotonicity in $Y$ for $r<1$. At $\rho=0$ the polynomial is $\lambda(f-e\zeta)$, and $Z>0$ prevents any unit-circle crossing.

Thus $\langle\log Z\rangle=2\log((Y+G)/4)$. Differentiate at $\rho=1$ to get $h_P=gY_g/G$. In (1), $\partial\log g/\partial\log r=-D/(2w)$ and $\partial\log Y/\partial\log r=-1/(2w)$, proving the formula.

## 2. Removing degeneracies from the comparison

Define

$$
X=\sqrt{2rF^2+(1-r)^2 w U},\qquad G_0=(1-r)R=2(1+(1-r)F_r/F).
$$

For the sign test we use

$$
C=2F^2-\left(\frac{(1-r)t^2}{1+\sqrt w}+wG_0\right)
\left((1-r)\sqrt w\,U+X\sqrt V\right). \tag{2}
$$

Indeed put $Y_0=(1-r)\sqrt{wV}$. Substituting (1) into $h_A$ gives $1-h_A=2rF^2/[X(X+Y_0)]$. Subtracting responses yields

$$
h_P-h_A=
\frac{(1-r)\sqrt w\,r\,C}
{[(1-r)+rwG_0]X(X+Y_0)} . \tag{3}
$$

This removes the vanishing factors as friction approaches either extreme in the range $t>1$. The certificate in section 4 gives $C>0$ throughout $0\le t\le17/10$ and $C<0$ at $t=7/2$.

## 3. A derivative along the physical path

Keep $K,g$ fixed and denote differentiation with respect to $\log t$ by a dot. For $t\ge17/10$ put $u=1/t^2$. From the defining equations,

$$
\ell=\dot{\log(f^2)}=\frac m{1-d},\qquad
\dot m=m(1-\ell),\qquad M=\ell+2\dot m F_m/F .
$$

Logarithmic differentiation of (1) gives

$$
-\frac{\dot r}r=\frac{2(1-w)+wM}D,\qquad
\dot w=-\frac{w(1-w)}D[2(1+E)-M].
$$

Using $\dot E=E_r\dot r+rR_m\dot m$ in $h_P=\sqrt w/D$ now yields

$$
\frac{\dot h_P}{h_P}=-\frac{1-w}{2D^2}\,S,\qquad
S=(1-wE)[2(1+E)-M]
-2wu\left([2(1-w)+wM]E_r-D\dot m R_m\right). \tag{4}
$$

The partial derivatives hold the other variable in $(r,m)$ fixed. The certificate gives $S>0$ on this entire range. Thus $h_P$ decreases while $h_A$ increases. The signs in section 2 prove existence, uniqueness and transversality. The implicit function theorem gives a real analytic switching value $t_*(K,g)$ on $K>2,g>0$.

## 4. Exact interval certificate

[check.py](check.py) uses integer endpoints in units of $2^{-44}$. It rounds products outwards by floor and ceiling over all four endpoint products, forms an outward reciprocal of positive divisors and encloses square roots by integer square root and one unit above it. An inconclusive box is bisected along a longest unit-cube coordinate. The script fails if the depth cap is reached without a strict sign. No external libraries or floating point operations enter the certificate.

For (2) let $y,s\in[0,1]$, $h_0=\sqrt8+t$ and $z=2y/(h_0+\sqrt{h_0^2-4})$. This covers every $K>2$. For $t\le1$ use $r=s,w=1-st^2$, and above one use $r=s/t^2,w=1-s$. Equation (2) uses the finite expression for $G_0$ even at $r=1$. For (4) take $c=1/t\in[0,10/17]$, $w,y\in[0,1]$, $u=c^2$, $r=u(1-w)$ and

$$
h_1=1+\sqrt8 c,\qquad m=\frac{2y}{h_1+\sqrt{h_1^2-4u}},\qquad d=m^2u .
$$

This also covers the entire claimed domain. Here are the numbers of final boxes. The [recorded output](check_output.txt) includes certified lower bounds.

| Positive quantity | Range | Boxes |
|---|---|---:|
| $C$ | $0\le t\le1$ | 73 |
| $C$ | $1\le t\le17/10$ | 260 |
| $-C$ | $t=7/2$ | 124 |
| $S$ | $t\ge17/10$ | 224 |
| $C$ | $t=5/2$, $s=1$ | 1 |
| $-C$ | $t=5/2$, $s=0$ | 3 |

The last two tests distinguish the friction limits. For the numerical example at the beginning, the code brackets $s=t^2r$ by bisection of the squared equation (1) and verifies (2) over each entire final bracket.

## 5. Reentrance for every pinning ratio

Fix $K>2$. In the closed interval $17/10\le t\le7/2$, let $D_g(t)=h_A-h_P$. As $g\downarrow0$, $w\to0$ and $r\to1/t^2$. The root equation is regular in $\sqrt w$ there and has a locally odd analytic solution for $\sqrt w$ as a function of $g$. Thus $h_P$ has no quadratic term, and

$$
D_g(t)=g\,L(t)-B g^2+O(g^3),\qquad
L(t)=\frac{\sqrt{K+4B}}2-\frac{f F(1/t^2,m)}{\sqrt2\,t(1-1/t^2)} .
$$

The linear coefficient of $h_P$ is nonincreasing in $t$ by (4) and passage to the limit. Consequently $L'(t)>0$. By (3), $L$ has sign opposite to $C$ evaluated at $s=1$ since $\sqrt w/g$ has a strictly positive limit. The tests at $5/2$ and $7/2$ give a unique root $t_0\in(5/2,7/2)$. Hence

$$
t_*(K,g)=t_0+\frac{t_0}{\sqrt8\,L'(t_0)}g+O(g^2).
$$

At the other extreme $g\to\infty$, $r\to0$ and $g^2r\to1/(2f^2)$ by (1). Thus $g^2D_g(5/2)$ tends to a strictly positive number by the last certificate and (3). The switch eventually lies below $5/2$. Choose small $g_1>0$ such that $t_*(K,g_1)>t_0$ and any $t$ strictly between them. Then pairs win for sufficiently small $g$, alternation wins at $g_1$, and pairs win for sufficiently large $g$. This proves at least two switches on such friction paths. The precise number of friction switches is left open.

## Reproduction

Run `python -B -I -X utf8 check.py` from this directory. See the [research record](log.md) and [expected output](check_output.txt). The checks certify signs for the candidate comparison only. Any conclusion about all periodic competitors invokes the separate theorem in #10304.
