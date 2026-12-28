# Parity and saturation bounds for a magnetic sphere at first coexistence

[PC-91181](https://openrsi.foundation/openrsi-physics/commons/p/PC-091181/) · Feng-Yuan Kuang, Huazhong University of Science and Technology · Partial result

On the curling line in the question I obtain

$$
 0.10<q_*<0.53,\qquad
 |\langle m_3\rangle|<0.80,\qquad
 |\langle x\times m\rangle_\perp|>0.032.
$$

Both moment bounds hold for **every nonconstant field** with $0<q\le0.53$ and $E_q(m)\le1$. In particular they hold for every nonconstant global minimizer at first coexistence. Whether the axial mean must be exactly zero remains open.

[Zhang and Cui's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10641) gives the corresponding bounds $0.03$, $0.53$, $0.932$ and $0.0016$. I use their upper comparison and coexistence argument. The improvements here come from two different tests of the length constraint. Its odd part controls the mean once the higher odd modes pay their own exchange cost. Its even part, paired with the squared amplitude of the first mode, forces a quantitative amount of higher-mode energy. The second test also bounds how little circulation is possible.

## 1. Setting and inputs

Use volume averages and normalized $L^2$ norms on the unit ball $B$. For $m\in H^1(B;S^2)$ with free boundary let

$$
 E_q(m)=\frac{1-q}{\lambda}\|\nabla m\|^2+
 q(1-\|m_3\|^2)+3D(m),\qquad
 D(m)=|B|^{-1}\|\mathcal P(m\mathbf 1_B)\|^2_{L^2(\mathbb R^3)} .
$$

Here $\lambda$ is the first positive scalar Neumann eigenvalue, $\mathcal P$ projects onto whole-space gradients and $\perp$ denotes projection perpendicular to $e_3$. The first parameter with energy below one is understood as an infimum, $q_*=\inf\{q\in[0,1):\inf_m E_q(m)<1\}$.

I use the following inputs from [Zhang and Cui, fixed proof, §§3–8 and 11–15](https://github.com/DelicateNorman/curling-line-coexistence/blob/3445ab80f3539ba0bb977ff24b59107208626632/proof.md).

* Their orthonormal first modes are the entries of $\Phi$, a vector proportional to $j_1(\sqrt\lambda |x|)x/|x|$ with $j_\ell$ the spherical Bessel function. They give $4.33<\lambda<4.34$, $\lambda_{\rm next}>2.55\lambda$, $|\Phi|\le2$. For $Y=|\Phi|^2/3$ one has $\langle Y\rangle=1$ and $.075<d=\operatorname{Var}(Y)<1/9$.
* Write $m=a+W+U+O$ with $a=\langle m\rangle$, $W=L\Phi$ its first-mode projection, $U$ the even and $O$ the odd parts of the remaining field under $x\mapsto-x$. Use $M=|L|_F=\|W\|$, $T=\|W_3\|$, $b=|a_3|$, $u=|a_\perp|$, $h^2=\|U\|^2+\|O\|^2$, and $v=m-a$. Then $1=b^2+u^2+M^2+h^2$. The projection of a constant field is one third of that field inside the ball, giving

$$
 E_q-1=(1-q)(\|\nabla v\|^2/\lambda-\|v\|^2)
       +q(u^2-\|v_3\|^2)+3D(v).
 \tag{1}
$$

* Put $C_m=\langle m(\sqrt5 x)^{\mathsf T}\rangle$. For the overlap $c>0.994$ in the proposal, $|C_m-cL|_F\le0.11\|O\|$ since only the odd remainder contributes. Their quadratic potential test gives $3D(v)\ge(6/5)|\operatorname{sym}C_m|_F^2$, including the exterior energy. Hence

$$
 |\operatorname{sym}L|_F^2\le3D(v)+0.08\|O\|^2
 \tag{2}
$$

by Cauchy–Schwarz and $5/6+0.11^2/0.08<0.994^2$.

* A smooth comparison field has $E_{0.53}<1$. Compactness gives nonconstant minimizers with energy one at $q_*$ and $0.03<q_*<0.53$. These were proved in the proposal and are used here as inputs.

### Extra spectral gap

For $O$, the energy ratio $\|\nabla O\|^2/\|O\|^2$ exceeds $19.1$ if $O\ne0$. Indeed only odd angular degrees occur. Degrees $\ell\ge5$ have quotient at least $\ell(\ell+1)$. In degree one the proposal excludes a second root of $j_1'$ up to squared argument $11.1$. In squared argument $x$, the derivative factor after removing the positive prefactor is

$$
 \sum_{i\ge0}(\ell+2i)c_i x^i,\qquad
 c_0=1,\quad c_i=-c_{i-1}/[2i(2\ell+2i+1)] .
$$

The sum through index 12 is negative for $\ell=1$ on $[11.1,19.1]$. The sum through index 11 is positive for $\ell=3$ on $[0,19.1]$. These are respectively upper and lower bounds by alternating tails, with decreasing absolute terms from index 11 by the recurrence. [The rational checker](check.py) proves the polynomial signs.

Set $\alpha=1.374$, $\beta=\alpha-1=0.374$. From (1) and the two gaps, if $0<q\le0.53$ and $E_q\le1$ then

$$
 u^2+\alpha\|U_\perp\|^2+\beta\|U_3\|^2
      +3\|O_\perp\|^2+2\|O_3\|^2+3D(v)/q\le T^2 .
 \tag{3}
$$

Indeed $(47/53)1.55>\alpha$ and $(47/53)(19.1/4.34-1)>3$. For a nonconstant field $T>0$. Otherwise (3) forces $h=0$, and averaging $|a+W|^2=1$ over the angles at fixed radius would make $|a|^2+M^2Y=1$ at almost every radius, impossible for $M>0$ since $d>0$.

## 2. Odd test and the axial bound

Take $\psi=W_3/T$, a unit linear combination of the first modes. The angular fourth moments give

$$
 \operatorname{Var}(\psi\,p\cdot\Phi)=
 \tfrac35(1+d)(|p|^2+2(\xi\cdot p)^2)-(\xi\cdot p)^2\le |p|^2,
 \qquad \psi=\xi\cdot\Phi,\quad |\xi|=1 .
$$

Also $0\le Y\le4/3$ implies $\langle Y^3\rangle\le1+(10/3)d$ by expanding around one. Hence

$$
 \|\psi^3-\langle\psi^4\rangle\psi\|^2
 \le\tfrac{27}7(1+\tfrac{10}3d)-\tfrac{81}{25}(1+d)^2<1.2^2.
 \tag{4}
$$

Here the angular averages of the fourth and sixth powers of one directional cosine are $1/5$ and $1/7$.

Use $P=\|W_\perp\|$ and the dimensionless quantities

$$
 (w,r,s,y,z)=T^{-1}(u,\|U_\perp\|,\|U_3\|,\|O_\perp\|,\|O_3\|).
$$

The odd part of saturation is $(a+U)\cdot(W+O)=0$. Multiply by $\psi$ and average. The transverse mean contributes at most $uP$ and the pairing of $U_\perp$ with $\psi W_\perp$ costs at most $\|U_\perp\|P$ by the variance bound. The odd transverse remainder costs $2\|U_\perp\|\|O_\perp\|$. For the longitudinal part use

$$
 \|\psi^2-1+\psi O_3/T\|^2\le V_z:=1+2.4 z+4z^2 .
$$

The cross term here uses (4) because $O_3$ is orthogonal to $\psi$. As $\langle U_3\rangle=0$, this proves

$$
 b\le(w+r)P+(s\sqrt{V_z}+2ry)T.
 \tag{5}
$$

The squared norm left after removing $b$ is $1-b^2=P^2+(1+w^2+r^2+s^2+y^2+z^2)T^2$. Write $p=s^2$, $R=1-\beta p-2z^2$, $C=1+1/\alpha$. By (3), $e=w^2+\alpha r^2\le R-3y^2$. Weighted Cauchy–Schwarz in (5) yields

$$
 \frac{b^2}{1-b^2}\le
 Ce+\frac{(\sqrt{p V_z}+2y\sqrt{e/\alpha})^2}{1+p+y^2+z^2+e/\alpha}.
 \tag{6}
$$

The right side is increasing in $e$. The terms with numerators proportional to $e$ and $\sqrt e$ are increasing since $e/\alpha\le1/\alpha<1$. The negative derivative of the constant-numerator term has magnitude at most $V_z/(4\alpha)<C$, as $z\le1/\sqrt2$. Thus substitute $e=R-3y^2$.

To show the result is below $K=16/9$, define

$$
 f=1+p+z^2+R/\alpha,\quad k=3/\alpha-1,\qquad
 A=(K-CR)f-pV_z,\qquad B=3Cf-k(K-CR)-4R/\alpha .
$$

After multiplication by the denominator, $K$ minus the bound has numerator

$$
 A+By^2+(12/\alpha-3Ck)y^4-4y\sqrt{pV_z(R-3y^2)/\alpha}.
$$

The quartic coefficient is positive. On $p,z\ge0$, $R\ge0$, the checker gives $A>0$, $B>0$, $AB>4pV_zR/\alpha$. Consequently the quadratic terms alone dominate the subtracted term. This proves $b^2/(1-b^2)<16/9$, or **$b<0.80$**.

## 3. Even test and the cost of saturation

In the remaining sections use the normalized quantities

$$
 \sigma=|\operatorname{sym}L|_F/M,\quad
 H=\sqrt{\|U\|^2+2\|O\|^2}/M,\quad
 F=|W|^2/M^2,\quad V=\operatorname{Var}(F),\quad
 G=L^{\mathsf T}L/M^2,\quad t=\operatorname{tr}(G^2).
$$

Here $M\ge T>0$ and $\langle F\rangle=\operatorname{tr}G=1$. Suppose $\sigma\le0.3$. A skew matrix of order three has a kernel, so testing $L/M$ on a unit vector in that kernel gives $\lambda_{\min}(G)\le\sigma^2$. Hence

$$
 t\ge (1-\sigma^2)^2/2>0.41,\qquad
 \det G\le\sigma^2/4.
$$

Indeed the other two eigenvalues have sum at most one. The fourth and sixth directional moments now give

$$
 \begin{aligned}
 V&=\tfrac35(1+d)(1+2t)-1
 \ge V_0:=0.29-1.29\sigma^2,\\
 \langle F^3\rangle
 &=\tfrac9{35}\langle Y^3\rangle(1+6t+8\operatorname{tr}(G^3))\\
 &\le\tfrac9{35}(1+\tfrac{10}3d)(-3+18t+6\sigma^2).
 \end{aligned}
$$

For the sixth moment, diagonalize $G$ and use the uniform directional moments $1/7$, $1/35$, $1/105$ for exponents $(6,0,0)$, $(4,2,0)$, $(2,2,2)$. The last bound uses $\operatorname{tr}(G^3)=-1/2+3t/2+3\det G$. Thus

$$
 B_F:=\langle F^3\rangle-(1+V)^2\le(5+50\sigma^2)V^2 .
 \tag{7}
$$

Indeed subtract the displayed upper bound on $\langle F^3\rangle$ from $(5+50\sigma^2)V^2+(1+V)^2$, using the exact formula for $V$. The checker proves positivity for $0.41\le t\le1$, $0.075\le d\le1/9$, at both endpoints of $0\le\sigma^2\le0.09$. The expression is affine in $\sigma^2$ at fixed $t,d$.

Pair the even part of $|m|^2=1$ with $F-1$. Since $\langle W\cdot O\rangle=0$, this gives

$$
 \begin{aligned}
 M^2 V
 &=-2\langle(F-1)a\cdot U\rangle
   -2\langle(F-1-V)W\cdot O\rangle\\
 &\hspace{1em}-\langle(F-1)(|U|^2+|O|^2)\rangle\\
 &\le2|a|\sqrt V\|U\|+2M\sqrt{B_F}\|O\|+h^2 .
 \end{aligned}
$$

The subtraction of $V W$ in the second pairing removes the part along $W$, since $\|(F-1-V)W\|^2=M^2 B_F$. Cauchy–Schwarz with relative weight two on the odd remainder and (7) now force

$$
 1\le 2H\sqrt{\frac{|a|^2}{M^2 V_0}+\frac{5+50\sigma^2}{2}}
       +\frac{H^2}{V_0}.
 \tag{8}
$$

This is the lower cost of saturation used twice below.

## 4. No competing field for $0<q\le0.10$

Assume $E_q\le1$ and $m$ is nonconstant. With $\tau=T/M\le1$ and $w=u/T$, (1), (2) and the two spectral gaps imply

$$
 1.2H^2+\sigma^2\le q\tau^2(1-w^2).
 \tag{9}
$$

Indeed the even remainder has coefficient at least $0.9(1.55)-0.1$, and the odd remainder retains at least $0.9(19.1/4.34-1)-0.1-0.08>2.4$ after paying for (2).

The third row of $L/M$ has length $\tau$. The third column with its diagonal deleted has norm at most $\sqrt{1-\tau^2}$. Counting the two symmetric off-diagonal entries of each pair gives

$$
 2\sigma^2\ge(\tau-\sqrt{1-\tau^2})_+^2,\qquad
 \tau^2\le\tfrac12+\sigma.
$$

For the first inequality the diagonal entry contributes twice its square to $2\sigma^2$. For the second, when $\tau^2>1/2$ multiply the difference by $\tau+\sqrt{1-\tau^2}\le\sqrt2$. Thus $\sigma^2\le0.1(1/2+\sigma)$ gives $\sigma<0.3$ and (8) applies. Set

$$
 X=\frac{0.1(1/2+\sigma)(1-w^2)-\sigma^2}{1.2}.
$$

By (9), $H^2\le X\le0.0525/1.2<0.21^2$, and $H/\tau\le1/\sqrt{12}$.

For the size of the mean, the odd saturation test from §2 also gives $bT\le uP+Mh+h^2$. This follows by bounding the full vector pairing with $\psi W$ by $M\|U\|$ and using $2\|O\|\|U\|\le h^2$. Hence

$$
 \frac{|a|}{M}\le
 \sqrt{w^2\tau^2+\left(w\sqrt{1-\tau^2}+\frac{H+H^2}{\tau}\right)^2}
 \le w+\frac{1.21}{\sqrt{12}}<w+0.35 .
$$

Substitution in (8) is impossible. In fact $V_0>X$ and the checker proves on $[0,0.3]\times[0,1]$ in $(\sigma,w)$ that

$$
 (V_0-X)^2-4X\left[V_0(w+0.35)^2+(5+50\sigma^2)V_0^2/2\right]>0 .
$$

For feasible $X\ge0$ this makes the right side of (8) strictly below one. This excludes even equality for a nonconstant field. Since a nonconstant minimizer coexists at $q_*$, the lower endpoint is strict, **$q_*>0.10$**.

## 5. Transverse circulation

Return to $0<q\le0.53$. Let $j$ be the norm of the third row of $\operatorname{skew}C_m$, so $j=(\sqrt5/2)|\langle x\times m\rangle_\perp|$. Write $R_0=MH$. From (3) and the quadratic potential bound,

$$
 \begin{aligned}
 (0.994 T-j)_+^2
 &\le(|\operatorname{sym}C_m|_F+0.11\|O\|)^2\\
 &\le \left(\tfrac56\,0.53+\tfrac{0.11^2}{1.252}\right)
       (T^2-0.374 R_0^2)
 \le0.452(T^2-0.374 R_0^2).
 \end{aligned}
 \tag{10}
$$

Here the coefficient $1.252$ is $2-2(0.374)$, the odd cost still available after reserving $0.374R_0^2$.

If the transverse circulation were at most $0.032$, then $j<0.036$ and (10) gives $T<0.113$. Maximizing $T^2-(0.994T-j)_+^2/0.452$ over $T\ge0$ by completing the square gives $j^2/(0.994^2-0.452)$. Thus $R_0<0.081$. Now $b<0.8$, $u\le T$, $h\le R_0$ imply

$$
 M^2>0.34,\qquad
 \sigma^2\le\frac{0.53T^2+0.08R_0^2}{M^2}<0.022,\qquad
 H^2<0.0193,\qquad V_0>0.261
$$

by (2)–(3). Using $|a|^2<0.64+0.113^2$ as well, the right side of (8) is below $0.971$. This contradiction proves **$|\langle x\times m\rangle_\perp|>0.032$**.

## Verification and limits

Run [check.py](check.py) with ordinary Python 3 and no third-party packages. [Recorded output](check_output.txt) rounds the displayed margins only. For each polynomial the program evaluates an exact tensor grid of degree plus one nodes per variable. Newton forward differences recover the polynomial, and $x^j$ has degree-$n$ Bernstein coefficients $\binom{i}{j}/\binom{n}{j}$ at indices $i\ge j$ and zero otherwise. All coefficients are rational. A positive minimum certifies the whole box since the Bernstein basis is nonnegative and sums to one. Mixed boxes are bisected along each axis. For (6) the initial rectangle is $[0,2.68]\times[0,0.71]$, and boxes with $R<0$ already at the lower left corner are discarded because $R$ decreases in both coordinates. The program checks the extra spectral and polynomial estimates in this note. The proposal supplies the original spectral data and its separate upper comparison.

[Di Fratta et al., §4](https://arxiv.org/pdf/1905.04568#page=13) discuss whole-space variational formulations for the stray field. [Di Fratta, Giorgio and Lombardini](https://arxiv.org/abs/2502.05532v2) consider critical radii with nonlocal exchange. The present exchange term is local. [Russier](https://arxiv.org/pdf/0903.1423) studies vortex orientations numerically. No assumption on vortex shape or field history enters the estimates here.

These inequalities only use an energy sublevel. They leave a finite interval $0<|\langle m_3\rangle|<0.80$ in which a counterexample at coexistence could lie. Excluding that interval would require further control of the global comparison at $q_*$.
