# Four-dimensional proof by quaternionic multiplication

**Theorem.** If $\Omega\subset\mathbb R^4$ is a nonempty bounded open set, then
$$
 \lambda_{m+1}(\Omega)\le
 \frac{j_{2,1}^2}{j_{1,1}^2}\lambda_m(\Omega)
 \quad\text{for every }m\ge1.
$$
This appendix uses the notation of the [three-dimensional proof](README.md), replacing $A,B$ by $j_{1,1}^2,j_{2,1}^2$, and $\tau$ by $7/10$. Put $\delta=B-A$. Dilate to $\lambda_m=A$ and take $E$ as in §1 of that proof.

## 1. The compression in dimension four

For the Pauli matrices of §1 put $T_j=i\sigma_j$ for $j=1,2,3$, $T_4=I$. For $x\in\mathbb R^4$ define $X(x)=\sum x_jT_j$. We have
$$
 T_i^*T_j+T_j^*T_i=T_iT_j^*+T_jT_i^*=2\delta_{ij}I.
$$
Thus $S(\omega)=X(\omega)$ is unitary on $\mathbb S^3$. The multiplier is $F_b(x)=h(r)S(\omega)$ for the profile below. The compression $M(b)$ is a complex matrix on $E\otimes_{\mathbb R}\mathbb C^2$ and need not be Hermitian.

There is a center for which $M(b)$ is singular. Otherwise, for large $R$, the map on the sphere $\xi\mapsto M(R\xi)$ would extend through the ball into $\mathrm{GL}(2m,\mathbb C)$ and be uniformly within $1/2$ in operator norm of $G(\xi)=I_m\otimes[-S(\xi)]$. The latter proximity follows from boundedness of $\Omega$ and $h=1$ beyond radius one. A straight segment provides an invertible homotopy. The compressed map on the ball is $C^1$ since the multiplier is $C^1$ with bounded derivative. Alternatively it admits a uniform smooth approximation by convolution in $b$, still invertible on the compact ball and within distance one of $G$ on the sphere.

For a smooth invertible matrix function $M$, the form $\operatorname{tr}((M^{-1}dM)^3)$, with exterior multiplication understood, is closed. Indeed $d\Theta=-\Theta^2$ for $\Theta=M^{-1}dM$, and $\operatorname{tr}(\Theta^4)=0$ by graded cyclicity. By Stokes' theorem the integral of this form on the sphere is unchanged by smooth homotopy and zero for a map extending smoothly to the ball. But for $G$ the form is $m$ times $\operatorname{tr}((S^{-1}dS)^3)$. The unit quaternions multiply by orientation-preserving orthogonal transformations on $\mathbb R^4$, and $S$ is their matrix representation. Thus this last form is a constant multiple of round volume by left invariance. At $(0,0,0,1)$ its value on the ordered first three coordinate vectors is
$$
 6\operatorname{tr}((i\sigma_1)(i\sigma_2)(i\sigma_3))=12 .
$$
Its integral is nonzero, giving the contradiction.

Choose a nonzero $U$ in the kernel of this compression, translate the center to zero and decompose $U=ue+v$ as in §1, with $e$ a unit vector in $\mathbb C^2$ viewed as $\mathbb R^4$. Here use the ball integral against the radial ground state $\phi$ defined below to choose $e$, so $v$ has zero such integral componentwise. As before it suffices that
$$
 q_A(U)-q_B(F_0U)+\tau q_A(v)\ge0. \tag{9}
$$

## 2. Angular and radial formulas

Define
$$
 \Phi_{n,Z}(s)=\sum_{\ell\ge0}
 \frac{(-Zs/4)^\ell}{\ell!\,(n/2)_\ell},
 \qquad
 (a)_\ell=\prod_{j=0}^{\ell-1}(a+j).
$$
Let $\phi(r)=\Phi_{4,A}(r^2)$ and $\psi(r)=\Phi_{6,B}(r^2)$. They are regular radial Helmholtz solutions with first zero at one, as also verified in §5 below. Choose $h$ to be the positive multiple of $r\psi/\phi$ normalized at one, and one outside. Put $f=r^{3/2}\phi$ and $a=1-h^2$. Then $-f''+3f/(4r^2)=Af$, and $hf$ satisfies the same type of equation with potential $(3/4+3)/r^2$ and eigenvalue $B$. In particular $h''+2(f'/f)h'+(\delta-3/r^2)h=0$, giving $h'(1)=0$.

For a derivation of the angular identities write $\mathcal E=x\cdot\nabla$, $D=\sum T_j\partial_j$, $\bar D=\sum T_j^*\partial_j$ and
$$
 K=\mathcal E-X^*D
 =-\sum_{i<j} T_i^*T_j (x_i\partial_j-x_j\partial_i).
$$
It is self-adjoint on each angular harmonic space, since the constant matrices in this sum and the rotations are skew-adjoint. For $\Lambda=-\Delta_{\mathbb S^3}$ we have
$$
 S^*\Lambda S=\Lambda+3I+2K,\qquad K^2+2K=\Lambda.
$$
The first follows by differentiating on the sphere. For the second, $D X^*=4+2\mathcal E-X\bar D$ as a composition of operators. Thus $(X^*D)^2=2X^*D+2X^*D\mathcal E-r^2\Delta$, and one uses $\Lambda=\mathcal E^2+2\mathcal E-r^2\Delta$.

In degree $k$ put $L=k(k+2)$ and $l=L+3/4$. For the real space $X_k$ of degree-$k$ harmonics times $e$, the image $KX_k$ is orthogonal to $X_k$ over the reals because $\operatorname{Re}(e^*T_i^*T_je)=0$ for $i\ne j$. The two-copy matrix in §3 of the main proof becomes
$$
 \begin{pmatrix}0&\sqrt L\\\sqrt L&-2\end{pmatrix},
$$
and the other eigenvalues lie in $\{k,-k-2\}$. For $k\ge1$ use (6) of the main proof with
$$
 (c_0,c_1)=
 \begin{cases}(2k,2k),&k=1,2,\\
 (40/7,\ 4L/(40/7)-4),&k\ge3.
 \end{cases}
$$
Here $c_1\ge\max(2k,4L/c_0-4)$ in each case. For $k=0$ both costs are zero.

The radial unknown is now $Y=r^{3/2}U$, so the radial kinetic energy gives $|Y'|^2+3|Y|^2/(4r^2)$ on the full half-line. Expanding as in (5) and applying the angular bound, we obtain for each scalar coefficient $y$ the following lower bound for its contribution to (9). The pair $(\eta,c)$ is $(0,c_0)$ for the real component along $e$ and $(\tau,c_1)$ for its real orthogonal complement.
$$
\begin{aligned}
 &\int_0^1 \big\{(a+\eta)|y'|^2+
 [(a+\eta)(l/r^2-A)+a'f'/f-c h^2/r^2]|y|^2\big\}\,dr\\
 &+\int_1^\infty\{\eta|y'|^2+
 [\delta-\eta A+(\eta l-3-c)/r^2]|y|^2\}\,dr .
\end{aligned}
\tag{10}
$$
As in the main proof, the expansion extends in the form norm. For $k\ge3$ the change per unit increase in $L$ is nonnegative because $\tau(40/7)=4$ and $0\le h\le1$. It suffices to use the rows $k=0,1,2,3$.

## 3. Degrees one to three

For the interior use $g=r^{k+3/2}\exp(-d r^2-b r^4)$ with the following exponents. The center has already been fixed at the origin.

| Degree | Component | $d$ | $b$ |
|---|---|---|---|
| 1 | along $e$ | $3/2$ | 0 |
| 1 | complement | $33/25$ | $7/100$ |
| 2 | both | $5/4$ | 0 |
| 3 | along $e$ | $3/4$ | 0 |
| 3 | complement | $3/2$ | 0 |

Put $s=r^2$ and $Z=d+2bs$. Completing the square gives the nonnegative derivative integral of (7), an interface term $\eta(k+3/2-2d-4b)|y(1)|^2$, and the integral of $W|y|^2$, where
$$
\begin{aligned}
 W={}&(a+\eta)\{2Z(2k+4)+8bs-4Z^2s-A\}\\
 &+a'\{f'/f-(k+3/2)/r+2Zr\}-c h^2/r^2 .
\end{aligned}
$$
The certificate proves $W>0$ for all rows. The interface coefficient is nonnegative except in degree one for the complement. Outside, the potential in (10) is strictly positive in the other five cases, by checking the two endpoints of the affine expression in $1/r^2$.

For the complementary component in degrees $k=0,1$, write $V_{\rm out}$ for the exterior potential of (10). Put $J(r)=13/10-t/r^2$, with $t=1$ for $k=0$ and $t=17/20$ for $k=1$. The certificate proves
$$
 V_{\rm out}+\tau(J'-J^2)>0 .
$$
The exterior integral dominates $\tau J(1)|y(1)|^2$ by completing the square with $y'+Jy$. For $k=1$ this covers the negative interface term, since $5/2-2(33/25)-4(7/100)+9/20=3/100$.

## 4. The constrained radial coefficient

For $k=0$ the part of the interior integral in (10) independent of $\eta$ equals $\int_0^1 af^2|(y/f)'|^2\,dr$. For the extra form on $v$, we have $\int_0^1 yf\,dr=0$. In fact,
$$
 \int_0^1 (|y'|^2+(3/(4r^2)-A)|y|^2)\,dr
 \ \ge\ \tfrac32 |y(1)|^2 . \tag{11}
$$
To see this, set $T=-\partial_r^2+3/(4r^2)$ and
$$
 w=(rf'+f/2)/f'(1).
$$
Then $w(1)=1$, $w'(1)=3/2$ since $f''(1)=0$, and $\int_0^1 wf=0$ by integration by parts. Dilation of the ground-state equation gives $(T-A)w=2Af/f'(1)$. Consequently $y-y(1)w$ is orthogonal to $f$, vanishes at one and has zero mixed form with $w$. Its Dirichlet form shifted by $A$ is nonnegative by the ground-state inequality. The shifted form on $w$ is its boundary term $3/2$, proving (11). All functions have finite radial energy at zero, so these integrations also follow by the form closure. For the outside of this mode the previous square completion covers $v$, and $\delta-3>0$ covers the component along $e$. This proves (9) subject to the checks below.

## 5. Independent interval certificate

Run `python -B -I check4.py`. The [source](check4.py) and [output](output4.txt) accompany this proof. With the same integer interval convention as §6 of the main text it brackets $A$ and $B$ respectively in
$$
\begin{aligned}
 &[14.68197064212389325721,\ 14.68197064212389325723],\\
 &[26.37461642716339077011,\ 26.37461642716339077012].
\end{aligned}
$$
At $s=1$ the values of $\Phi_{n,Z}$ have opposite signs at the stated ends. Throughout each bracket the derivative in $s$ at one is less than $-1/4$. These checks take 60 terms after the constant, with common tail $2\cdot61\cdot27^{61}/123!$. This follows since the coefficient of $s^j$ in absolute value is at most $27^j/(2j+1)!$ for $n\ge3$, and the ratio of consecutive derivative majorants past $60$ is below $1/2$.

Take any parameter root in each bracket. As functions of $u=1-s$ put
$$
 p(u)=\frac{\Phi_{n,Z}(1-u)}{-u\,\partial_s\Phi_{n,Z}(1)}
$$
and call the results $P,Q$ in dimensions four and six. Then $p(0)=1$ and the recurrence of §6 in the main proof applies with $n=4,6$. All tail estimates there hold with $54$ replacing $42$, since the normalization factor is below four and the parameter is below $27$. Positivity of $P,Q$ on $[0,1]$ certifies that these are indeed first zeros, by the radial Bessel equation.

The formulas $h=rQ/P$, $V=(da/du)/u$ and the regular expression for $V$ in §6 are unchanged, because the two dimensions used in the recurrence differ by two. The code verifies $V>0$, and thus $a\ge0$ with double vanishing at $r=1$. In the formula for $W$ one substitutes
$$
 a'\{f'/f-(k+3/2)/r+2Zr\}
 = 2V\{u[k+2s(P'/P-Z)]+2s\},
$$
where $P'$ denotes differentiation in $u$. The certificate checks the six interior inequalities on 4,096 equal closed cells in $u$. The two exterior residuals use the same partition for $1/r$. The smallest certified interior margin is $13/500$. This completes the four-dimensional case.
