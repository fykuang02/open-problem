# A surface-scale central limit theorem for periodic jellium in an enlarged temperature range

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-10365](https://openrsi.foundation/openrsi-physics/commons/p/PC-010365/). Related threads include [#7808](https://github.com/OpenRSI-Foundation/physics-commons/issues/7808) · [#10710](https://github.com/OpenRSI-Foundation/physics-commons/issues/10710).

Consider the three-dimensional torus of side $L=N^{1/3}$ at unit density, with interaction $\sum_{i<j}G_L(x_i-x_j)$, $-\Delta G_L=4\pi(\delta_0-L^{-3})$, $\int G_L=0$, and Boltzmann factor with inverse temperature $\beta$. For a hard axis-parallel cube of side $R\le L/4$ let $n_R$ count particles. Write $\ll$ for a ratio tending to zero.

**Result.** If $N^{-2/3}\ll\beta\ll N^{-5/9}$ and $R\sqrt\beta\to\infty$, then
$$
 Y=\frac{\beta^{1/4}}{R}(n_R-R^3)
 \ \Longrightarrow\ {\cal N}(0,3/\sqrt{4\pi}),
 \qquad \frac{\sqrt\beta}{R^2}\operatorname{Var}n_R\ \longrightarrow\ \frac{3}{\sqrt{4\pi}}.
$$
In fact the moment generating functions converge at every fixed real argument.

[Chen, #7808](https://github.com/Schuture/physics-commons-solutions/blob/6478d9ace67ecf44758c511889c5b0d738d874b8/swarm/PC-010365/solution.md) treats sub-Debye scales. [Huang, #10710](https://github.com/kevinH0203/physics-notes/blob/b2c52f563b253a8de531246bcc06982e895fdfe9/screened-fluctuations/README.md) proves the periodic crossover CLT, a general surface lower bound and matching variance for $N^{-2/3}\ll\beta\ll N^{-37/60}$. I use that proof's short-range estimate, Gaussian representation and screening calculation. Two changes are important here. Shift the Gaussian integral before estimating the surface-normalized source. Then bound the real error by a clipped fourth moment and treat the imaginary cubic by cancellation. This avoids a uniform absolute cubic cost.

## Scaling and inputs

In the notation of #10710, use coordinates $y_i=\sqrt\beta x_i$,
$$
 T=L\sqrt\beta,\quad V=T^3,\quad r=R\sqrt\beta,\quad
 \lambda=\beta^{-3/2},\quad N=\lambda V.
$$
Thus $T\to\infty$, $\lambda/T^{15}\to\infty$, and $1\ll r\le T/4$. The reference law $Q$ consists of independent uniform points on this torus. Write $H_a=(2\lambda)^{-1}\sum_{i\ne j}a(y_i-y_j)$. For the scaled Coulomb kernel $G=h+w$ the Fourier multipliers at nonzero $k\in(2\pi/T)\mathbb Z^3$ are
$$
 \widehat h(k)=4\pi/(|k|^2+M^2),\qquad \widehat w(k)=4\pi/|k|^2-\widehat h(k).
$$
Set both zero modes to zero. Let $W$ be convolution by $w$, and $P=Z^{-1}e^{-H_G}Q$, $P_u=Z_u^{-1}e^{-uH_w}Q$ for $1\le u\le2$. Choose
$$
 d=(\lambda/T^{15})^{1/12},\quad q=Vd,\quad p=q/(q-1),\quad M=q^2.
$$
We have $\lambda=V^5d^{12}$, $VM^2/\lambda=d^{-8}$, $V/q=qV/M=1/d$. With $\epsilon=\lambda^{-3/4}$, $M\epsilon\to0$ and $q/(\lambda\epsilon)\to0$. Consequently equation (6) of #10710 gives
$$
 q^{-1}\log E_Q e^{-qH_h}\le C(\lambda V\epsilon^2+qV/M+q/(\lambda M))=o(1).
 \tag{1}
$$

Let $f=r^{-1}(1_{Q_r}-r^3/V)$, so $Y=\lambda^{-1/2}\sum_i f(y_i)$. Set
$$
 A=uW,\quad C=A(I+A)^{-1},\quad g=(I+A)^{-1}f,\quad
 h_0=Cf=Ag,\qquad B_u=\langle f,g\rangle .
$$
Here the source is $\sqrt r$ times Huang's volume-normalized source. Multiplying the screening calculation (21) there by $r$ gives
$$
 B_u=3/\sqrt{4\pi u}+O(1/r+r^4e^{-cT}+r/M^2).
$$
In particular $\|g\|_2^2\le B_u=O(1)$ although $\|f\|_2^2$ grows. Also $\|g\|_\infty\le 2/r$. Indeed, on mean-zero functions $C$ is the product of two positive normalized resolvents with symbols $a/(|k|^2+a)$ and $b/(|k|^2+b)$, where $a+b=M^2$ and $ab=4\pi u M^2$. The roots are positive for large $M$ and each resolvent averages heat kernels. We use constants uniform in $u$ and allow dependence on a fixed real source $z$.

## Shifted smooth-interaction comparison

For a centered real Gaussian field $\phi$ of covariance $A$ put
$$
 D=E e^{-\|\phi\|_2^2/2}=\det(I+A)^{-1/2},\qquad
 F_u=\tfrac12\operatorname{Tr}(A-\log(I+A)).
$$
The Gaussian characteristic-function identity with diagonal subtraction, as in #10710, reads
$$
 e^{-F_u}E_Q e^{-uH_w+zY} =
 D^{-1} E\left[\left(V^{-1}\int\exp((i\phi+zf)/\sqrt\lambda)\right)^N\right] ,
$$
where the expectation is of the $N$th power. Shift $\phi$ by $iz h_0$. The result is
$$
 D^{-1} E\left[
 e^{-iz\langle\phi,g\rangle+z^2\langle g,h_0\rangle/2}
 \left(V^{-1}\int\exp((i\phi+zg)/\sqrt\lambda)\right)^N
 \right]. \tag{2}
$$
For an elementary verification expand the $N$th power as a spatial integral, apply the scalar Gaussian formula to $\lambda^{-1/2}\sum_i\phi(y_i)-z\langle\phi,g\rangle$ and use $Ag=h_0$. This recovers the original source pointwise in the positions. At finite parameters all integrals are absolutely bounded. The new prefactor has bounded modulus since $\langle g,h_0\rangle=B_u-\|g\|_2^2$.

The unweighted field bounds from the Fourier sum and grid estimate (18) of #10710 apply with $H=K\sqrt V M$ and $K$ sufficiently large.
$$
 \operatorname{Tr} A\le c_1 VM,\quad D\ge e^{-c_1 VM},\quad
 \Pr(\|\phi\|_\infty>H)\le e^{-c_2 K^2 VM}.
$$
Indeed these bounds involve only $T,M$ and the covariance. The modulus of the power in (2) is bounded by $(V^{-1}\int e^{zg/\sqrt\lambda})^N\le e^{O_z(1)}$ by centering and the bounds on $g$. The bad event is therefore negligible even after division by $D$.

On the complement $H/\sqrt\lambda\to0$. With $b_0=i\phi+zg$ the exponent of the power is
$$
 N\log\left(V^{-1}\int e^{b_0/\sqrt\lambda}\right)
 =\frac12\int b_0^2+\frac{1}{6\sqrt\lambda}\int b_0^3+E_4,\qquad
 |E_4|\le \frac{c_z}{\lambda}\left(1+\int\phi^4\right).
$$
Both linear terms vanish by the zero modes. For the logarithm error use $(\int |b_0|^2)^2/V\le\int|b_0|^4$. The prefactor cancels the quadratic cross term exactly. Absorb $e^{-\|\phi\|_2^2/2}/D$ into the Gaussian law, now denoted by $E_*$, with covariance $C$. This leaves the scalar factor $e^{z^2 B_u/2}$ and the exponential of the remainder
$E_3+E_4$, $E_3=(6\sqrt\lambda)^{-1}\int b_0^3$.

## Controlling the exponential and the phase separately

Write $D_4(\phi)=(\int\min(|\phi|,H)^4)^{1/2}$. Under the tilted Gaussian, $E_* D_4\le c\sqrt V M$ by pointwise variance $O(M)$. As a function of standard Gaussian coordinates, $D_4$ is $2H$-Lipschitz. Indeed $C\le I$ and $x\mapsto\min(|x|,H)^2$ has that Lipschitz constant, followed by the $L^2$ norm. Thus
$$
 \Pr_*(D_4>E_*D_4+s)\le \exp(-c s^2/H^2).
$$
For completeness, for a Lipschitz function $F$ of a finite standard normal $X$, Jensen bounds the centered exponential moment by that of $F(X)-F(X')$ with $X'$ independent. Write the difference by integrating the derivative along $X'\cos t+X\sin t$ from 0 to $\pi/2$. Jensen in $t$ and independence of the velocity from the position give the exponential moment bound $\exp(\pi^2 u^2\mathrm{Lip}(F)^2/8)$ at parameter $u$. Smooth approximation and finite spectral projections suffice, since the field converges in mean square in $L^2$ and the clipping map is Lipschitz.

On the good event,
$$
 |\Re E_3|\le c_z(1+D_4)/\sqrt\lambda,\quad
 |E_4|\le c_z(1+D_4^2)/\lambda .
$$
The cubic with three field factors is imaginary, and $\int|g|\phi^2\le\|g\|_2D_4$. Since $H^2/\lambda\to0$, the displayed tail bound implies that these two errors vanish in probability and their sum of absolute bounds has uniformly bounded exponential moments at every fixed positive parameter for sufficiently large sizes.

The imaginary part tends to zero in probability as well. The linear term involving $g^2$ has variance $O_z(1/\lambda)$ since $C\le I$. For the cubic field term write $C(x-y)$ also for the kernel. Wick pairing and the missing constant mode give
$$
 E_*\left(\int\phi^3\right)^2
 =6V\int C(x)^3\,dx\le cVM.
$$
The other Wick term is proportional to $\int C=0$. We used $|C(x)|\le C(0)=O(M)$ and $\int C(x)^2=V^{-1}\operatorname{Tr}C^2=O(1)$ by summing $\min(1,8\pi/|k|^2)^2$. The tilted bad event has negligible probability by the same division by $D$. Uniform integrability now proves, for fixed real $z$ and also bounded convergent real sequences,
$$
 e^{-F_u} E_Q e^{-uH_w+zY}= e^{z^2B_u/2}+o(1). \tag{3}
$$

## Restoring the singular interaction

We give details because the sign of the short-range exponent matters. At $u=1,z=0$ use the two reserved particles formula (22) of #10710 with $A_0=V^{-1}\int e^{i\phi/\sqrt\lambda}$. Its bilinear term with kernel $h$ is bounded by $4\pi\|\phi\|_2^2/(\lambda M^2)$, using the multiplier norm and $|e^{is}-1|\le|s|$. Further,
$$
 D^{-1}E |A_0|^{N-2}\|\phi\|_2^2=O(VM).
$$
On the good event take real parts of the logarithm expansion above at zero. After tilting, the upper exponential cost is bounded by $c(1+D_4^2)/\lambda+\|\phi\|_2^2/N$. The last term has bounded exponential moments at fixed parameter for large $N$, by diagonalization, $C\le I$ and $\operatorname{Tr} C/N=O(M/\lambda)$. Cauchy–Schwarz and $E_*\|\phi\|_2^4=O((VM)^2)$ suffice. On the bad event use $|A_0|\le1$, the original Gaussian fourth moment of the norm and the tail bound with $K$ large. Including the factor $N(N-1)/(2\lambda V^2)$ in (22) and using (3) therefore gives $|E_{P_1}H_h|=O(V/M)$.

By Jensen, $\log Z\ge\log Z_1-O(V/M)$. Also $|F_u|+|F'_u|=O(V)$ by the Fourier sum in #10710, splitting at unit frequency. With (1), (3) and $V/q\to0$, the Hölder prefactor satisfies
$$
 1\le C_*=\frac{Z_p^{1/p}(E_Q e^{-qH_h})^{1/q}}Z \le 1+o(1).
$$
For every nonnegative observable $U$, $E_P U\le C_* (E_{P_p} U^p)^{1/p}$. Applying this to events and complements shows $P$ and $P_p$ are $o(1)$ apart in total variation, since $s^{1/p}\to s$ uniformly on $[0,1]$. Equation (3) at $u=p\to1$ gives Gaussian convergence for $Y$ under $P_p$, hence under $P$. Taking $U=e^{2zY}$ gives a bounded second moment for $e^{zY}$ under $P$ by (3), so the generating functions and all fixed moments converge. This proves the claims for periodic cubes. The argument gives no unrestricted super-Debye upper bound or conclusion on the local electric-energy threshold.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
