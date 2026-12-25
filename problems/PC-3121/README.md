# A strict local ball inequality for the Dirichlet excitation sum in every dimension above two

**Result.** A local theorem for [PC-3121](https://openrsi.foundation/openrsi-physics/commons/p/PC-003121/). Fix any integer $n\ge3$. Let
$$
 S(\Omega)=\frac{\lambda_2+\cdots+\lambda_{n+1}}{\lambda_1}.
$$
There exist $\epsilon_n,c_n>0$ such that for every real $f$ on the unit sphere with mean and first harmonics zero and $\|f\|_{C^{3n+7}}<\epsilon_n$, the radial graph domain $\Omega_f=\{r\theta:0\le r<1+f(\theta)\}$ satisfies
$$
 S(B)-S(\Omega_f)\ \ge\ c_n\|f\|_{H^{-1/2}}^2 .
 \tag{1}
$$
In particular the ball is a strict local maximizer modulo translations and dilations in every dimension $n\ge3$. The proof below uses exact integer checks on the degree-two mode for $3\le n\le255$, and analytic estimates for every other case. It leaves the global question open.

### Context

[Tanaka, Hexagon 2612.02938v1](https://hexagonmath.org/pdf/2612.02938v1) reports global sharp bounds in dimensions two and three. The main new range addressed here is $n\ge4$. [Baur, arXiv:2610.13256](https://arxiv.org/pdf/2610.13256) studies local volume-normalized spectral sums. In this scale-invariant quotient the leading high-frequency terms cancel, so a weak negative-order norm is useful. See also the [eigenvalue ratio literature](https://doi.org/10.1137/0524091) and the [related consecutive-ratio problem](https://arxiv.org/abs/2610.31088). None of these bounds is used in the proof.

## 1. Shape coefficient

Use probability measure on the sphere and put $\nu=n/2-1$, $\alpha=j_{\nu,1}$ and $\beta=j_{\nu+1,1}$. Write $P_\ell$ for orthogonal projection onto spherical harmonics of degree $\ell$, and $L_\ell=\ell(\ell+n-2)$. At nonresonant degrees define
$$
 R_\ell(r;z)=\frac{r^{-\nu}J_{\nu+\ell}(zr)}{J_{\nu+\ell}(z)},\qquad
 D_\ell(z)=R_\ell'(1;z).
$$
The first two eigenspaces on the ball have angular degrees 0 and 1, eigenvalues $\alpha^2$ and $\beta^2$, and multiplicities 1 and $n$. This follows by separation of variables. The first radial roots increase with angular degree by the centrifugal term. The second positive zero of $J_\nu$ lies beyond $\beta$ by the derivative identity for $x^{-\nu}J_\nu(x)$ and Rolle's theorem. In particular $R_\ell$ exists at either argument except at its own resonant degree.

We first compute the coefficient of $t^2$ for a fixed finite harmonic sum $f$ and $\Omega_{tf}$. At one of the two clusters let $z$ be its positive wavenumber, $P$ its angular projector, $M=PfP$ (multiplication by $f$ compressed to $P$), and let $D$ act by $D_\ell(z)$ on the complement and by zero on $P$. A perturbed wavenumber divided by $z$ has first corrections $1+ta+t^2b$. In a first-order eigenspace $M Y=-aY$ the second coefficient $b$ is obtained by compressing
$$
 (1-(n-1)/2)a^2 I+\tfrac{n-1}{2}Pf^2 P+PfD fP
 \tag{2}
$$
to that eigenspace. This formula includes the splitting of the degree-one cluster.

Here is a direct justification. Normalize the regular radial solution $U$ at the resonant degree by $U(1)=0,\ U'(1)=1$. Thus $U''(1)=-(n-1)$. In the radial argument multiply $r$ throughout by $1+ta+t^2b$. Use $U Y$ as leading wave and add
$$
 t\left(U Z-\sum_{\ell\ \mathrm{nonresonant}} R_\ell P_\ell(fY)\right)
$$
with $Z$ in the resonant space. The boundary residual at order $t$ is $(a+M)Y$. At order $t^2$ its projection onto $P$ is
$$
 P\{[b+af-\tfrac{n-1}2(a+f)^2]Y-(a+f)D(fY)\}
 +(a+M)Z.
$$
Projection onto $\ker(a+M)$ gives (2). The remaining resonant component is canceled by choosing $Z$ on its orthogonal complement, then the nonresonant component by a finite sum of waves $t^2 R_\ell$. This construction yields quasimodes with $O(t^3)$ boundary residual in $C^2$, since the data are finite sums. Subtract the residual extended with a fixed smooth radial cutoff equal to one near the boundary. The resulting Dirichlet functions have $O(t^3)$ interior residual in $L^2$. For each common pair $(a,b)$ the leading basis is independent, hence the same residual bound holds uniformly on unit vectors in its span. The spectral theorem gives at least that multiplicity within $C|t|^3$ of the proposed eigenvalue, for large fixed $C$. Distinct pairs give disjoint intervals for small $t\ne0$, and continuity of the cluster size exhausts the eigenvalues.

Thus the coefficient of $t^2$ in the mean eigenvalue of a cluster, divided by $z^2$, is the normalized trace of
$$
 (4-n)M^2+(n-1)Pf^2P+2PfD fP.
$$
Both normalized linear traces vanish since $f$ has zero mean. The quadratic coefficient for $S(\Omega_{tf})/S(B)$ is diagonal in harmonic degree. Indeed the ball and the trace are rotation invariant. Differentiating this invariance along each rotation generator makes its square symmetric in the polarized bilinear form, hence also their sum, the sphere Laplacian, whose eigenvalues separate the degrees.

For $f=f_k=P_k f$, $k\ge2$, use the normalized degree-one basis $\sqrt n\,\theta_i$. The mean squared proportions of $\theta_i f_k$ after summing in $i$ are
$$
 w_-=\frac{k}{2k+n-2},\qquad w_+=\frac{k+n-2}{2k+n-2}
$$
in degrees $k-1,k+1$, respectively. For the solid harmonic $H=r^kf_k$, the lower component is $\partial_iH/(2k+n-2)$ on the sphere, by taking a Laplacian of $x_i H$. The sum of integrated squared derivatives is $(k^2+L_k)\|f_k\|_2^2$. This proves the proportions. The common $n-1$ terms cancel. The desired coefficient is
$$
 2\sum_{k\ge2} H_k\|f_k\|_2^2,\qquad
 H_k=w_- D^*_{k-1}(\beta)+w_+D_{k+1}(\beta)-D_k(\alpha),
 \tag{3}
$$
where $D^*_\ell=D_\ell$ except $D^*_1(\beta)=(4-n)/2$ from the $M^2$ term.

## 2. Uniform sign for every $k\ge3$

Let $y(r)=R_k(r;\alpha)$ and let $u$ be the positive radial part at degree 1 and energy $\beta^2$. The quadratic energy of a regular radial profile with value one at $r=1$ is
$$
 \mathcal E_{\ell,z}(y)=
  \int_0^1 (y'^2+(L_\ell/r^2-z^2)y^2) r^{n-1}\,dr.
$$
When $z^2$ is below the first eigenvalue of that degree, its minimum is $D_\ell(z)$ by integration by parts and positivity on zero-trace variations. Both $k-1$ and $k+1$ satisfy this at $z=\beta$. Using the same competitor $y$ for both and the identity $w_- L_{k-1}+w_+ L_{k+1}=L_k+n-1$ gives
$$
 H_k\le \int_0^1 ((n-1)/r^2-\delta)y^2 r^{n-1}\,dr,
 \qquad\delta=\beta^2-\alpha^2.
$$
Define $I_f=\int f^2 r^{n-3}dr/\int f^2 r^{n-1}dr$ on $(0,1)$. The degree-one ground state used as a radial degree-zero trial gives $\delta>(n-1)I_u$, strictly by nonproportionality at zero. Moreover $y/u$ is increasing, since
$$
 [r^{n-1}(u y'-yu')]'=
 r^{n-1}[(L_k-L_1)/r^2+\delta]uy>0
$$
and the Wronskian expression starts at zero. The covariance of the increasing function $(y/u)^2$ with the decreasing function $r^{-2}$ under weight $u^2r^{n-1}$ is nonpositive, giving $I_y\le I_u$. Finally $y\ge r^k$ by applying the radial equation to $y/r^k$: the derivative of $r^{2k+n-1}(y/r^k)'$ is $-\alpha^2 r^{2k+n-1}y/r^k<0$. Therefore
$$
 H_k\le -\frac{\delta-(n-1)I_u}{2k+n}.
 \tag{4}
$$

## 3. The exceptional quadratic harmonics

The Bessel recurrence gives $D_2(\alpha)=\alpha^2/n-n$ and $D_3(\beta)=\beta^2/(n+2)-n-1$. Consequently
$$
 H_2=\frac4{n+2}+\frac{n\beta^2}{(n+2)^2}-\frac{\alpha^2}{n}.
$$
Put $N=n/2,\ q=(N-1/2)(N-3/2)$, $A=\alpha^2$. We require
$$
 \delta < (2/N+1/N^2)A-4-4/N.
 \tag{5}
$$

For $N\ge128$ use the $L^2(dr)$-normalized degree-zero ground state after conjugating the radial equation by $r^{(n-1)/2}$. Its energy is $A=T+qI$ where $T=\int|\psi'|^2$ and $I=\int\psi^2/r^2$. A trial at degree one gives $\delta\le (2N-1)I$. In $x=1-r$, integration against $x\partial_x\psi$ gives $2T=2q\int(1-r)\psi^2/r^3\ge q(I-1)$. Boundary terms vanish by the zero at $x=0$ and the behavior $O(r^{(n-1)/2})$ at $r=0$. It follows that $I\le1+2(A-q)/(3q)$.

Also $A-q\ge\pi^{2/3}q^{2/3}$. Indeed $q(r^{-2}-1)\ge2qx$. Insert a Neumann cut at $h=(\pi^2/(8q))^{1/3}<1$. On $[0,h]$ use the Dirichlet–Neumann lower bound $\pi^2/(4h^2)$, and on $[h,1]$ use the potential lower bound $2qh$. These values coincide. Since $q\ge0.98N^2$ and $N\ge128$, this gives $A-q>10N$. The right side of (5) minus our upper bound on $\delta$ is
$$
 -\frac{3(8N^2+6N-1)}{4N^2}
 +\frac{4N^2-12N-9}{3N^2(2N-3)}(A-q)
 >
 \frac{16N^3-372N^2-180N-27}{12N^2(2N-3)}>0 .
$$

For $3\le n\le255$ the accompanying [integer certificate](check.py) proves $-H_2>1/100$. Run `python -B -I check.py` with assertions enabled, using only the standard library. The test encloses the first squared zero for dimensions 3 through 257 between consecutive multiples of $2^{-50}$. To verify the algorithm, the normalized Bessel series starts with 1 and its unsigned terms at squared argument $z$ have successive ratios $z/(2j(n+2j-2))$, $j\ge1$. The script uses a dyadically scaled integer for the argument, and outward rounding at precision $2^{-600}$ for all terms and sums. Once the ratios fall below one, the magnitude of the next term bounds the tail of the preceding sum. It returns a sign only when certified. The initial scan at integer arguments cannot miss a zero. Consecutive positive zeros have separation at least $\pi$, by the Dirichlet interval inequality on $\sqrt x J_\nu(x)$ between zeros, using its equation with potential $(\nu^2-1/4)/x^2\ge0$. The same estimate from zero to the first zero also applies. Bisection and outward substitution in $-H_2$ finish the check. [Output](output.txt) and [log](log.md).

## 4. A neighborhood rather than individual paths

The function $S(\Omega_f)$ is real analytic on a ball about zero in $W^{1,\infty}$ of the sphere. Here are details to specify the remainder norm. Pull back using $r\theta\mapsto r(1+\chi(r)f(\theta))\theta$ with $\chi=0$ near zero and $\chi=1$ near the boundary. This is bi-Lipschitz on a small ball. The Dirichlet form and mass form become bounded analytic maps $A_f,B_f:H^1_0(B)\to H^{-1}(B)$ by the uniformly convergent inverse-matrix series for the Jacobian and polynomial determinant formula. $A_f^{-1}B_f$ is compact and analytic. Integrate its resolvent around separate small circles enclosing the two isolated nonzero reference eigenvalues. Neumann series give analytic projections of constant finite ranks. The projection applied to a fixed basis gives an analytic frame by proximity to the identity on the original subspace. The matrices in those frames are invertible and their inverse traces are the cluster sums. Thus the remainder after quadratic order is $O_n(\|f\|_{W^{1,\infty}}^3)$. By smooth approximation in $C^1$, (3) and its upper bound on finite sums pass to the indicated regularity. For example use smooth heat regularization followed by spectral truncation.

Set $s=3n+7$. Sobolev embedding and spectral interpolation on the sphere give
$$
 \|f\|_{W^{1,\infty}}^3
 \le C_n \|f\|_{H^{n+2}}^3
 \le C_n \|f\|_{H^{-1/2}}^2\|f\|_{H^s}.
$$
Equations (3)–(5) supply a strictly negative quadratic upper bound by a constant times $-\|f\|_{H^{-1/2}}^2$. The remainder is absorbed for small $\|f\|_{C^s}$. This proves (1). Translation and dilation remove degrees one and zero by the implicit function theorem: the moment map at the ball has derivative given by the constant function and the coordinate functions under these changes. Taking moments needs only one derivative, and the resulting normalized graph remains small in $C^s$ by smooth coordinate change. This concludes the local assertion. The estimate does not control domains far from a ball or with large high derivatives. There is no official checking program for the problem.
