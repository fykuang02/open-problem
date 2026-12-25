# Sharp consecutive Dirichlet eigenvalue ratios in dimensions four and five

**Result and scope.** This is a partial answer to [PC-3120](https://openrsi.foundation/openrsi-physics/commons/p/PC-003120/). For every nonempty bounded open $\Omega\subset\mathbb R^n$, $n\in\{4,5\}$, and every $m\ge1$, the ratio $\lambda_{m+1}/\lambda_m$ is at most the ratio of the first two Dirichlet eigenvalues on the $n$-ball. The inequality is strict for connected domains and $m\ge2$. The [four-dimensional proof](appendix4.md) uses a quaternionic multiplier. The [five-dimensional proof](appendix5.md) also needs an estimate in a thin boundary layer for high harmonic degrees. Each dimension has its own interval certificate. To develop the method we first give a self-contained proof of the previously announced three-dimensional inequality
$$
 \frac{\lambda_{m+1}(\Omega)}{\lambda_m(\Omega)}
 \ \le\ \frac{\beta^2}{\pi^2},
 \qquad \beta=j_{3/2,1}=4.49340945\ldots.
 \tag{1}
$$
The proof works without boundary smoothness or connectedness. The question in dimensions $n\ge6$ remains open here.

[Song and Zhang](https://arxiv.org/abs/2610.31088) establish the $m=4$ bound in all dimensions. [Huang, Song, Zhou and Zou](https://arxiv.org/pdf/2611.40467) establish every $m$ in two dimensions. The proof below takes from the latter work the strategy of compressing a radial multiplier, isolating a real component, and using an extra quadratic form on its complement. [Badalov, aiXiv:2612.06107](https://aixiv.online/abs/2612.06107), reports the three-dimensional result with a Pauli compression and a radial interval certificate. We found that announcement during the final literature check. We include the three-dimensional derivation for exposition and claim progress in dimensions four and five. The finite verifications use only rational arithmetic and cover continuous intervals. No numerical eigenvalues of $\Omega$ are needed.

## 1. Finding a trial spinor

Set $A=\pi^2$, $B=\beta^2$, $\delta=B-A$. Dilate so that $\lambda_m=A$. Let $E$ be the real span of the first $m$ orthonormal real Dirichlet eigenfunctions, extended by zero into $\mathbb R^3$. For a real or complex vector field put
$$
 q_z(U)=\int_{\mathbb R^3}(|\nabla U|^2-z|U|^2).
$$
All norms and real inner products on $\mathbb C^2$ are Euclidean, using the real part of the Hermitian product. In particular $q_A\le0$ on fields whose four real coordinates belong to $E$.

Write $\sigma_1,\sigma_2,\sigma_3$ for the Hermitian Pauli matrices, in the convention
$$
 S(\omega)=\sigma\cdot\omega=
 \begin{pmatrix}\omega_3&\omega_1-i\omega_2\\
 \omega_1+i\omega_2&-\omega_3\end{pmatrix}.
$$
Then $S(\omega)^2=I$ on the unit sphere. For center $b$ write $r=|x-b|$, $\omega=(x-b)/r$. We will use $F_b(x)=h(r)S(\omega)$, with a real $C^1$ profile satisfying $h(r)=1$ for $r\ge1$, $h(r)>0$ for $r>0$ and $h(r)=O(r)$ at zero. Set $F_b(b)=0$. These are bounded Lipschitz multipliers.

**Compression lemma.** There exist $b$ and a nonzero $U\in E\otimes_{\mathbb R}\mathbb C^2$ such that $F_bU$ is complex orthogonal to $E\otimes_{\mathbb R}\mathbb C^2$.

Indeed the Hermitian compression $M(b)$ of multiplication by $F_b$ on this complex $2m$-space is continuous in $b$. Uniformly for unit $\xi$,
$$
 M(R\xi)\longrightarrow I_m\otimes[-S(\xi)]\qquad(R\to\infty)
$$
in operator norm by boundedness of $\Omega$. Suppose $M$ is everywhere invertible. Over the closed ball of large radius its positive eigenspaces form a continuous bundle of rank $m$, since the positive spectral projections are continuous and the limiting matrix has $m$ positive eigenvalues. This bundle is trivial. For instance one can transport a frame radially from the origin in finitely many equal steps, projecting onto each new space. Uniform continuity keeps consecutive projections at norm distance less than one, so the frames remain independent. The same projection argument identifies the bundle on the large sphere with $m$ copies of the negative eigenline of $S(\xi)$.

In polar angles $\theta,\varphi$, a unit negative eigenvector away from the south pole is $(-e^{-i\varphi}\sin(\theta/2),\cos(\theta/2))$. Multiplying it by $e^{i\varphi}$ gives a frame extending over the south pole. The determinant transition for $m$ copies winds $m$ times on the equator. A global frame would express it as a quotient of two nonvanishing determinants extending over disks, of winding zero. This contradiction proves the lemma.

Translate $b$ to zero. Choose a unit vector $e$ in $\mathbb C^2$ viewed as $\mathbb R^4$, parallel over the reals to
$$
 \int_{|x|<1}\frac{\sin(\pi r)}r\,U(x)\,dx
$$
if the vector is nonzero, and arbitrary otherwise. Decompose $U=u e+v$ over the reals with $v\perp_{\mathbb R}e$. All components of $v$ belong to $E$ and its ball integral against $\sin(\pi r)/r$ vanishes. It suffices to prove
$$
 q_A(U)-q_B(F_0U)+\tau q_A(v)\ge0,\qquad \tau=19/25.
 \tag{2}
$$
Then $q_B(F_0U)\le0$. The multiplier preserves the Dirichlet form domain by smooth approximation and Lipschitz multiplication, and $F_0U\ne0$. The compression lemma and min–max yield (1).

## 2. Profile and angular identity

Write $j_1(z)=(\sin z-z\cos z)/z^2$ for the spherical Bessel function. On $0<r<1$ let $h(r)$ be the positive constant multiple of $rj_1(\beta r)/\sin(\pi r)$ for which $h(1)=1$ by continuity. Both zeros there are simple. With $f(r)=\sin(\pi r)$ the equations for $f$ and $hf$ give
$$
 h''+2(f'/f)h'+(\delta-2/r^2)h=0.
 \tag{3}
$$
The quotient is analytic up to $r=1$, so (3) implies $h'(1)=0$. Extend by one. Put $a=1-h^2$. Below we verify $0\le a\le1$ and $a=O((1-r)^2)$ at $1$.

Use radial unknown $Y=rU$ and likewise $Y_v=rv$. Integration over $r$ now uses $dr$ and radial kinetic energy is $\int |\partial_rY|^2\,dr$ after also integrating over angles. This identity follows by integration by parts on the entire half-line. Let $\Lambda=-\Delta_{\mathbb S^2}$ and $K=-i\sigma\cdot(\omega\times\nabla_{\mathbb S^2})$. The Pauli multiplication law $(\sigma\cdot x)(\sigma\cdot y)=(x\cdot y)I+i\sigma\cdot(x\times y)$ gives
$$
 S\Lambda S=\Lambda+2I+2K,\qquad K^2+K=\Lambda.
 \tag{4}
$$
For the first identity apply the sphere product rule, using $\Delta_{\mathbb S^2}S=-2S$. For the second, the rotation operators $L=-i\omega\times\nabla_{\mathbb S^2}$ have $[L_i,L_j]=i\sum_k\varepsilon_{ijk}L_k$ and $\sum L_i^2=\Lambda$. Thus $K$ is self-adjoint and preserves harmonic degrees.

Write $Y$ temporarily for its part of degree $k$, $L_k=k(k+1)$, and use angular norms and real inner products. Expanding $|(hY)'|^2$ and integrating its mixed term gives the term $hh''|Y|^2$ in the form difference. There is no jump term at $1$. Equations (3) and (4) show that the degree-$k$ part of $q_A(U)-q_B(F_0U)$ is
$$
\begin{aligned}
&\int_0^1\left\{a|Y'|^2+
   [a(L_k/r^2-A)+a'f'/f]|Y|^2
   -\frac{2h^2}{r^2}\langle Y,KY\rangle\right\}\,dr\\
&+\int_1^\infty\left\{(\delta-2/r^2)|Y|^2
   -\frac2{r^2}\langle Y,KY\rangle\right\}\,dr .
\end{aligned}
\tag{5}
$$
The extra term in (2) adds $\tau\int_0^\infty(|Y_v'|^2+(L_k/r^2-A)|Y_v|^2)\,dr$. These formulas may first be derived on smooth compactly supported fields. The radial identity and angular expansion pass to $H^1$ by density, or by convergence of the angular truncations in $H^1$. The term $a'f'/f$ is bounded at both ends, and the angular terms are form-continuous by (4). The mean constraint only enters the degree-zero estimate.

## 3. Splitting the angular form

For $k\ge1$, let $X$ be the real space of degree-$k$ harmonics times $e$. Then $KX\perp X$ since $\operatorname{Re}(e^*(-i\sigma_j)e)=0$ for each $j$. From (4), $K/\sqrt{L_k}$ is an isometry on $X$ onto $KX$. In these two copies of $X$ the operator is
$$
 \begin{pmatrix}0&\sqrt{L_k}\\ \sqrt{L_k}&-1\end{pmatrix}.
$$
On their orthogonal complement its largest possible eigenvalue is $k$. Consequently if $c_0>0$ and $c_1\ge\max\{2k,4L_k/c_0-2\}$ then
$$
 2\langle Y,KY\rangle\le c_0 |Y-Y_v|^2+c_1|Y_v|^2.
 \tag{6}
$$
This follows by the two-dimensional determinant test, leaving the complementary subspace bounded separately. Choose
$$
 (c_0,c_1)=
 \begin{cases}
 (2k,2k),&k=1,2,\\
 (53/10,\ 4L_k/(53/10)-2),&k\ge3.
 \end{cases}
$$
For $k\ge3$ the second cost is at least $2k$ because $2k\ge53/10$.

Substitute (6) into (5). This leaves scalar radial inequalities for coefficients $y$ of $Y-Y_v$ and $Y_v$. Write $(\eta,c)=(0,c_0)$ and $(\tau,c_1)$ respectively. Increasing $k$ past three with the same $y$ can only increase these lower bounds. Indeed the increment per unit $L_k$ is $a/r^2$ for the first field and
$$
 (a+\tau-4h^2/(53/10))/r^2
$$
for the second, also outside with $h=1,a=0$. Both are nonnegative since $\tau(53/10)>4$. It remains to verify degrees one, two and three.

## 4. Interior, interface and exterior

For $k=1,2,3$ put $d_1=6/5$, $d_2=d_3=1$, and write $d=d_k$. Test the positive profile $g=r^{k+1}\exp(-dr^2)$. Completing the square in the interior lower bound gives
$$
\begin{aligned}
 &\int_0^1 (a+\eta)g^2|(y/g)'|^2\,dr
 +\int_0^1 W|y|^2\,dr
 +\eta(k+1-2d)|y(1)|^2,\\
 W={}&(a+\eta)[2d(2k+3)-4d^2r^2-A]\\
 &+a'\left(\pi\cot(\pi r)-\frac{k+1}r+2dr\right)-c\,h^2/r^2 .
\end{aligned}
\tag{7}
$$
This follows from $-g''/g+L_k/r^2=2d(2k+3)-4d^2r^2$. The lower boundary term vanishes since $y(0)=0$ and $|y(r)|^2/r\le\int_0^r|y'|^2$. Section 6 verifies $W>0$ in every row, including the one-sided limits.

The exterior expression is
$$
 \int_1^\infty\left\{\eta|y'|^2+
 [\delta-\eta A+(\eta L_k-2-c)/r^2]|y|^2\right\}\,dr .
$$
Put $t=(2d-k-1)_+$. In all six cases
$$
 \delta-\eta A+\min(0,\eta L_k-2-c)>\eta t^2.
 \tag{8}
$$
Thus completing the square with $y'+ty$ outside gives at least $\eta t|y(1)|^2$. This covers the potentially negative boundary term in (7), which occurs only in degree one for $v$.

## 5. The mean constraint in degree zero

Here $K=0$. The interior term in (5) is $\int_0^1 af^2|(y/f)'|^2\,dr\ge0$ by the same square completion, with vanishing boundary term because $a=O((1-r)^2)$ at one. The exterior term remains nonnegative even after subtracting $\tau A|Y_v|^2$ because $\delta-2-\tau A>0$.

For a radial real component $w=y/r$ of $v$ in the ball, orthogonality to $f/r$ removes most of the constant component. In $L^2((0,1),r^2dr)$ the squared overlap of the normalized constant and the normalized $f/r$ is $6/A$. Hence the squared norm of $w$ minus its weighted mean is at least $(6/A)\|w\|^2$. The first positive radial Neumann eigenvalue is $B$, by solving the radial equation with derivative zero at one. The Neumann variational principle gives
$$
 \int_0^1 (|y'|^2-A|y|^2)\,dr
 = |y(1)|^2+\int_0^1 (|w'|^2-A|w|^2)r^2\,dr
 \ \ge\ |y(1)|^2+(6B/A-A)\|w\|^2\ge0 .
$$
The last sign follows from the brackets below. This finishes (2) subject to the scalar verification.

## 6. Reproducible interval proof

The source [check.py](check.py) and its [output](output.txt) are part of the proof. Run `python -B -I check.py` with standard Python 3. Each enclosure operation rounds outward to multiples of $10^{-30}$ using integer division. Every comparison is exact. Here is the derivation of the quantities checked.

The script brackets $\pi$ between $3.14159265358979323846$ and $3.14159265358979323847$, and $\beta$ between $4.49340945790906417530$ and $4.49340945790906417532$. It checks the sine and $\sin x-x\cos x$ signs with degree-60 Taylor polynomials and error $5^{61}/61!$. The latter function increases up to $\pi$ and decreases from there to $3\pi/2$, so the first positive zero is isolated. The brackets prove (8) and both degree-zero signs.

Set $s=r^2$, $u=1-s$, and define
$$
 P(u)=\frac{2\sin(\pi r)}{\pi r u},\qquad
 Q(u)=-\frac{2}{3\cos\beta}\frac{3j_1(\beta r)}{\beta r u}.
$$
Both functions have removable singularities and value one at $u=0$. Then $h=rQ/P$. In the rest of this section primes on $P,Q$ denote $u$-derivatives. If $p$ denotes either function and $(n,Z)$ equals $(3,A)$ or $(5,B)$ respectively, $F=up$ satisfies
$$
 4(1-u)F''-2nF'+ZF=0 .
$$
This is the regular radial Helmholtz equation in dimension $n$. Equating coefficients of $p=\sum_{j\ge0}p_ju^j$ gives $p_0=1$, $p_1=n/4$ and for $j\ge1$
$$
 p_{j+1}=\frac{(j+1)(4j+2n)p_j-Zp_{j-1}}{4(j+1)(j+2)}.
$$

For $\ell\ge0$ the absolute coefficient of $s^\ell$ in $up$ is at most $4\cdot21^\ell/(2\ell+1)!$. Indeed the unnormalized dimension-five series has the extra factor $3/(2\ell+3)\le1$ relative to the sine quotient, $B<21$, and $2/(3|\cos\beta|)=2\sqrt{1+B}/3<4$. Expanding $(1-u)^\ell$ and bounding its binomial coefficients by $2^\ell$ proves, for $j\ge23$,
$$
 |p_j|\le4\sum_{\ell\ge j+1}\frac{42^\ell}{(2\ell+1)!}
 \le \frac{8\cdot42^{j+1}}{(2j+3)!}.
$$
For $p$, $p'$ and $X_p=(p'-np/4)/u$, omission of all coefficients $p_j$ with $j\ge23$ therefore costs at most
$$
 \frac{16(j+2)42^{j+1}}{(2j+3)!}\quad\text{at }j=23
$$
uniformly on $[0,1]$, by the ratio bound $1/2$ for successive majorants including the factor $j+2$. The constant term of the numerator of $X_p$ cancels exactly.

Define
$$
 V=\frac{Q}{P^3}\,[PQ-2s(PX_Q-QX_P)].
$$
Direct differentiation gives $da/du=uV$ since $a=1-s(Q/P)^2$. The script proves $P,Q,V>0$, and thus $a\ge0$ and $a=O(u^2)$ since $a(0)=0$ in the $u$ coordinate. Now (7) becomes the regular expression
$$
 W=(a+\eta)[2d(2k+3)-4d^2s-A]
  +2V\{u[k+2s(P'/P-d)]+2s\}-c(Q/P)^2 .
$$
Horner interval evaluation with the stated tails on 1,024 equal closed cells of $[0,1]$ proves that this is positive for all six choices. The smallest reported interior lower bound exceeds $0.16$. This concludes the three-dimensional proof.

## 7. Strictness for connected domains

This argument applies in all three dimensions treated here, with the corresponding ground-state profile and constants from each proof. If $\lambda_{m+1}=B$ after scaling, the compression gives $q_B(F_0U)\ge0$ by min–max. Since $q_A(U),q_A(v)\le0$, all the inequalities in (2) or its counterpart (9) must be equalities, including $q_A(U)=0$. In each positive harmonic degree the strictly positive interior $W$ forces the entire field to vanish inside the ball. In the high-degree estimates the nonnegative derivative terms or exterior terms used for absorption leave these $W$ terms intact. The exterior contributions likewise force vanishing outside, by their strictly positive potential or strictly positive residual after square completion. In degree zero the exterior is also strict. The remaining interior ground-state form $\int af^2|(y/f)'|^2$ forces each coefficient to be a constant multiple of $f$, since $a>0$ for $r<1$. Thus at least one real coordinate of $U$ has one sign and is nonzero on $\Omega$. Since $U$ belongs componentwise to $E$ and $q_A(U)=0$, that coordinate is an eigenfunction with eigenvalue $A$. On a connected domain a one-sign eigenfunction must belong to the simple first eigenvalue, by positivity of the ground state and orthogonality. This contradicts $A=\lambda_m$ for $m\ge2$.
