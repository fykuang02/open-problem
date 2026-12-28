# A monotone Ising sweep with scaled kink density below 0.5048

**Computer-assisted partial result for [Physics Commons PC-91006](https://github.com/OpenRSI-Foundation/physics-commons/issues/9005).** In the units of the problem, the following bounds hold for the thermodynamic-limit optimum:

$$
\boxed{\displaystyle
\frac12\le\liminf_{T\to\infty}T D(T)
\le\limsup_{T\to\infty}T D(T)
\le \frac{51931860921675078282817}{102900000000000000000000}<0.5048.}
$$

The upper bound comes from one explicit rational function of $\cot(\pi s)$. It reduces the certified excess over $1/2$ by more than 60% relative to the $0.51235$ benchmark. The existence of a sweep attaining $1/2$ remains open.

## 1. Waveform and prior results

Let $s=t/T$, $y=\cot(\pi s)$ and

$$
V(y)=y\left(a+b y^2-\frac{c}{1+d y^2}-\frac{e}{1+f y^2}\right),
\qquad (a,b,c,d,e,f)=(2.3808,0.001,0.8684,0.00745,0.6218,0.1618).
$$

The decimals are exact. Use
$$
v(s)=\pi V(y),\qquad g_T(Ts)=1+\operatorname{clip}(v(s)/T,-1,1)
$$
with the continuous endpoint values $2,0$. Since $V'(y)\ge a-c-e+3by^2>0$, this is a nonincreasing absolutely continuous field for each $T$. It uses only the global transverse field.

[Zhang and Cui's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9005) and [pinned proof, §§2–11](https://github.com/DelicateNorman/ising-kink-threshold/blob/b1a4f508ad58e64f311582eabd690ffbaeb8c188/proof.tex) give the lower bound, the sampling method, a single rational correction to a cubic, and the $0.51235$ upper bound. We use that framework, including the Bloch residual and three rotations. We add a second rational correction and factor out $\pi$ to make the sample equations rational. A fixed-point residual certificate covers 1200 samples. Separate one-sided bounds for the third rotation on two spectral ranges reduce the tail estimate. The numerical search for parameters plays no role in the certificate.

[Soga, #9880](https://github.com/OpenRSI-Foundation/physics-commons/issues/9880) establishes uniqueness and asymptotic laws for the detuning if saturation holds. In particular its singularity at zero would be $\log(1/s)/(\pi s)$. Our fixed waveform has a cubic pole and cannot realize that behavior. This is a new upper estimate, with no claim of solving the inverse problem. The mode formulation follows the question and is consistent with [Dziarmaga](https://arxiv.org/abs/cond-mat/0509490) at $2J=1$. [Wu, Nanduri and Rabitz](https://arxiv.org/abs/1409.1622) optimize controls for finite chains. [Jindal and Jain](https://arxiv.org/abs/2605.05106) study kink correlations in nonlinear quenches.

## 2. From the lattice to a sampling formula

For Pauli matrices $X,Y,Z$ the evolution is $i\dot\psi_k=[(g-\cos k)Z+\sin k\,X]\psi_k$. Start in the lower eigenstate and let $p_T(k)$ denote the final upper probability. The quantity minimized over admissible sweeps is $d_T(g)=\pi^{-1}\int_0^\pi p_T(k)\,dk$.

Define $\chi(s)=\exp(2i\int_{1/2}^s v(u)\,du)$ on the open interval. Let
$$
i\partial_s U=x
\begin{pmatrix}0&\chi\\ \bar\chi&0\end{pmatrix} U,
\qquad U(0,x)=I,\qquad A(x)=U_{22}(1,x).
$$
At $k=x/T$ with fixed $x>0$, removing the diagonal term $T(g_T(Ts)-1)Z$ introduces the same phase with $v$ clipped to $[-T,T]$. These phases converge in $L^1$ by domination. The remaining diagonal coefficient $T(1-\cos k)$ tends to zero, and $T\sin k\to x$. As the initial lower and final upper projectors tend to $e_2 e_2^\dagger$, continuity of the integral equation gives $p_T(x/T)\to|A(x)|^2$.

For completeness, the following estimates exclude mass escaping to larger momenta. For the Hamiltonian $\delta Z+xX$ in scaled time, let $h=\sqrt{x^2+\delta^2}$ and $\theta$ the polar angle of $(x,0,\delta)$. Diagonalizing by this angle leaves a perpendicular term of magnitude $|\theta'|/2$. Set
$$
q_1=\frac{\theta'}{2h}=\frac{-x\delta'}{2h^3}.
$$
A second rotation by the signed angle $\arctan q_1$ diagonalizes the resulting vector. Dropping the new perpendicular generator costs at most half the total variation of the angle in propagator norm by unitarity and the integral equation. The two changes of endpoint frames cost at most half the respective tilt angles. Thus a lower-to-upper amplitude is bounded by $(|q_1(\text{start})|+|q_1(\text{end})|+\operatorname{TV}q_1)/2$.

Apply this on $|v|<T$ with $x=T\sin k$, $\delta=v+T(1-\cos k)$. The constant segments add only eigenstate phases. Here $|v'|\le C(1+|v|)^{4/3}$ by the cubic growth and $y'=-\pi(1+y^2)$. The variation of $q_1$ is at most a uniform constant times its supremum because $q_1^2$ is rational in $y$ of bounded degree with positive denominator and $q_1>0$. For $0<k\le\pi/2$, $x\ge1$, one has $|v|\le|\delta|+x$ and $q_1=O(x^{-2/3})$. For $\pi/2\le k<\pi$ the gap parameter $h\ge T$ and $q_1=O(T^{-2/3})$. Thus the probabilities on the first half have integrable envelope $C(1+Tk)^{-4/3}$ in $Tk$, and the second half contributes $O(T^{-1/3})$ to $T d_T$.

The ordered integral series, conjugation by $Z$ and the norm derivative show that $A$ is entire, even, $A(0)=1$, $|A(x)|\le e^{|\operatorname{Im}x|}$. By the preceding bounds $A\in L^2(\mathbb R)$. Paley–Wiener gives $A(x)=\int_{-1}^1 F(u)e^{iux}\,du$. Plancherel and Fourier series Parseval now yield
$$
\lim_{T\to\infty} T d_T(g_T)
=\frac1\pi\int_0^\infty |A(x)|^2\,dx
=\int_{-1}^1|F(u)|^2\,du
=\frac12+\sum_{n\ge1}|A(n\pi)|^2 .
\tag{1}
$$
For general sweeps the lower bound of Zhang and Cui follows from subsequential weak-star compactness of the phases in the unit ball of $L^\infty$. At fixed real $x$ the interaction propagators are equicontinuous and their integral equations pass to the limit by uniform subsequential convergence and weak-star convergence. The limiting coefficient has modulus at most one. Fatou along a liminf sequence gives the integral in (1) as a lower bound. If finite, the same Fourier support argument gives at least $1/2$.

## 3. The first 1200 samples

Work in the original limiting Hamiltonian $vZ+xX$ on $[\epsilon,1-\epsilon]$. The removed diagonal phases agree at the two ends by antisymmetry of $v$, so the diagonal amplitudes are unchanged and converge to those of the interaction propagator as $\epsilon\downarrow0$. By symmetry and transpose of the ordered product, the full propagator is $XU_L^{\mathsf T}XU_L$ for the left-half propagator $U_L$. Its two diagonal entries are equal to $e_1^\dagger U_L Z U_L^\dagger e_1$ by the $SU(2)$ form of $U_L$.

Propagate $e_1$ backwards from the center. At $x=n\pi$ its Bloch vector satisfies
$$
r(0)=(0,0,1),\qquad
r'(y)=\frac{-2}{1+y^2}(n,0,V(y))\times r(y),\qquad
A(n\pi)=\lim_{y\to\infty}r_z(y).
\tag{2}
$$
Put $Y_0=500$ and $m=(n,0,V)$. The projection $m\cdot r/|m|$ at $Y_0$ differs from the limit by at most $2q_1(Y_0)$, where
$$
q_1=\frac{n(1+y^2)V'(y)}{2(n^2+V(y)^2)^{3/2}}.
$$
Indeed the extra frame tilt costs at most $\arctan q_1(Y_0)$ in this Bloch component, and the residual generator rotates by at most the variation of the tilt. The final tilt tends to zero. For $y\ge500$, $1\le n\le1200$, $by^3\le V\le1.01by^3$, $V'\ge3by^2$, $V''\le6by$ and $V^2/(n^2+V^2)>0.99$. The logarithmic derivative of the numerator is at most $4/y$, that of the denominator at least $3(0.99)3/(1.01y)>4/y$. Hence $q_1$ decreases. The code bounds $2q_1(Y_0)$ by $n(1+Y_0^2)(a+3bY_0^2+c+e)/(b^3Y_0^9)$.

### Integer residual certificate

The routine `step` uses the variable $z\in[0,1]$ on each positive step $y=y_0+Hz$. Put $N_0=(1+dy^2)(1+fy^2)$, $M_0=N_0V$ and $P=(1+y^2)N_0$. Then
$$
P r_z=Lr,\qquad Lr=-2H(nN_0,0,M_0)\times r .
$$
Here $r_z$ on the left denotes differentiation with respect to $z$. The degrees of $P,L$ are at most $6,7$, and $P(z)\ge P_0=P(0)>0$. Use common integer scaling $10^{15}(2^{18})^8$ for these coefficient arrays, with grid denominator $2^{18}$ for $y_0,H$. The step length is suggested by floating point. Only its exact positive grid increment and exact final landing at $500$ are needed.

For a vector polynomial $p(z)=\sum_{k=0}^{30}p_k z^k$ with integer components in units of $10^{-24}$, start with the current approximate state and form
$$
b_k=\sum_{j=0}^7 L_j p_{k-j}
-\sum_{j=1}^6 P_j(k+1-j)p_{k+1-j}.
$$
Coefficients outside the polynomial are zero. For $0\le k<30$ take componentwise floor division $p_{k+1}=\lfloor b_k/((k+1)P_0)\rfloor$. Thus for each such $k$ the residual $Lp-Pp'$ has coefficient of $\ell^1$ norm at most $3(k+1)P_0$ in these units. For $30\le k\le37$ its coefficient is exactly $b_k$. Orthogonality of the true propagation bounds the endpoint error by the integral of the residual norm divided by $P$, with no growth factor. The code adds
$$
10^{-24}\left(90+\sum_{k=30}^{37}
\left\lceil\frac{\|b_k\|_1}{(k+1)P_0}\right\rceil\right)
$$
per step and restarts at $\sum_k p_k$. Projection uses the integer floor of a square root in the denominator to bound the absolute value from above. Adding propagation and cutoff errors and rounding up in units of $10^{-10}$ before squaring gives
$$
\sum_{n=1}^{1200}|A(n\pi)|^2\le
\frac{362272974174031373}{10^{20}} .
\tag{3}
$$

## 4. A two-range tail bound

For the singular limiting profile let $x=n\pi$, $\delta=v$ and use the notation of §2. Continue the rotations, alternating transverse axes. The signed ratios, up to signs immaterial for the estimates, are
$$
q_2=\frac{q_1'}{2h(1+q_1^2)^{3/2}},\qquad
q_3=\frac{q_2'}{2h\sqrt{1+q_1^2}(1+q_2^2)^{3/2}} .
$$
Each rotation of angle $\arctan q_j$ multiplies the diagonal magnitude by $\sqrt{1+q_j^2}$ and introduces a perpendicular coefficient of half the angle derivative. All tilts vanish at the singular endpoints by the formulas below. The limiting initial lower and final upper lines are both $e_2$. Dropping the last perpendicular term gives $|A(n\pi)|\le\operatorname{TV}_{[0,1]}(q_3)/2=\operatorname{TV}_{[0,1/2]}(q_3)$ by symmetry.

Write
$$
\lambda=(b/n)^{2/3},\quad u=\sqrt\lambda\,y,\quad
\sigma=\frac{1}{2 b^{1/3}n^{2/3}},\quad
W=\frac{V(y)}n=u^3+\frac{\lambda u}b
\left(a-\frac{c\lambda}{\lambda+d u^2}-\frac{e\lambda}{\lambda+f u^2}\right).
$$
Let $R=u^2+\lambda$, $\mathcal D=1+W^2$, and define
$$
\mathcal L=R\mathcal D^{-1/2}\partial_u,\qquad
F_1=RW'/\mathcal D^{3/2},\qquad J=\mathcal L F_1,\qquad K=\mathcal L J .
$$
All three decay at infinity by the leading cubic of $W$. Here primes on functions of $u$ denote $u$ derivatives. With $\eta=\sigma^2$ and $H_\alpha=(1+\eta F_1^2)^{-\alpha}$, substitution of $(2h)^{-1}\partial_s=-\sigma\mathcal L$ gives
$$
q_1=\sigma F_1,\qquad q_2=-\eta J H_{3/2},\qquad
q_3=\sigma^3(K H_2-3\eta F_1 J^2 H_3)(1+q_2^2)^{-3/2}.
\tag{4}
$$

For $n>1200$ one has $\eta\le1/500$ and $0<\lambda\le1/11000$. In the shorter range $1200<n\le2800$ one also has $\lambda\ge1/20000$. The following estimates hold on $0\le u<\infty$:

| Function | Range for $n>1200$ | Variation bound | Improved range for $1200<n\le2800$ | Improved variation |
|---|---|---:|---|---:|
| $F_1$ | $[0,2]$ | 4 | same | 4 |
| $J$ | $[-2,2]$ | 8 | same | 8 |
| $K$ | $[-8,9/4]$ | 25 | $[-11/2,3/2]$ | 17 |

### Polynomial verification of the table

Write $W=M/N$ with $N=b(\lambda+d u^2)(\lambda+f u^2)$, and use any common positive scaling of $M,N$. Set
$$
\begin{aligned}
D&=M^2+N^2,\qquad C=RN(M'N-MN'),\\
B_1&=2C'D-3CD',\qquad G=RN B_1,\\
B_2&=G'D-3GD',\qquad P_3=RN B_2,\qquad
B_3=2P_3'D-9P_3D'.
\end{aligned}
$$
Then $F_1=C/D^{3/2}$, $J=G/(2D^3)$ and $K=P_3/(2D^{9/2})$. The derivative signs are those of $B_1,B_2,B_3$. In ascending powers of $u$, skipping zeros, their coefficient signs are
$$
+^{12}-^3,\quad +^{19}-^3+^3,\quad +^{25}-^3+^3-^3 .
$$
The numerator $P_3$ has signs $+^{22}-^3+^3$. The superscripts indicate repetition. The checker establishes these signs by substituting $\lambda=z/[11000(1+z)]$ and checking all nonzero coefficients for each power of $u$ after clearing denominators. We need $0<\lambda<1/11000$, so $z>0$ suffices.

By Descartes' rule the functions have at most one, two and three positive critical points. Since $F_1\ge0$, $J(0)=0$, and all three vanish at infinity, the first two variation estimates follow. The derivative of $K$ starts positive and ends negative, and $K(0)\ge0$. Thus at most two local maxima and one local minimum occur in the interior. For range $[-l,m]$ the variation is at most $4m+2l$, giving the last row.

The size checks use nonnegative coefficients of transformed polynomials. On the whole range check $4D^3-C^2$, $16D^6-G^2$, $256D^9-P_3^2$, and $9D^4 Z-2P_3$, with $Z=N$ for $u\le1$ and $Z=M$ for $u\ge1$. In the shorter range check $121D^9-P_3^2$ and $3D^4 Z-P_3$. The latter one-sided checks use $Z\le\sqrt D$. For the shorter range substitute $\lambda=(11+20z)/[220000(1+z)]$. The $u$ intervals have boundaries
$$
0,\ .5,\ .7,\ .8,\ .9,\ 1,\ 1.1,\ 1.2,\ 1.4,\ 1.6,\ 2,\ \infty .
$$
For a finite interval $[l,r]$ substitute $u=(l+rw)/(1+w)$, and on the last use $u=2+w/10$. Clear denominators and check all coefficients in $z,w$ exactly. These transformations cover the closed ranges by continuity.

### From variation to the sum

Use $\operatorname{TV}(AB)\le\|A\|_\infty\operatorname{TV} B+\|B\|_\infty\operatorname{TV} A$. The table gives $\operatorname{TV}H_\alpha\le16\alpha\eta$, $\|q_2\|_\infty\le2\eta$, $\operatorname{TV}q_2\le\eta(8+48\eta)$ and $\operatorname{TV}(F_1J^2)\le80$. In (4), the excess of the bound on $\operatorname{TV}(q_3/\sigma^3)$ over $\operatorname{TV}K$ is at most
$$
256\eta+3\eta(80+384\eta)+(8+24\eta)6\eta^2(8+48\eta)<1 .
$$
The last term uses the variation of $(1+q_2^2)^{-3/2}$. Thus the amplitude is bounded by $18\sigma^3$ through $2800$ and $26\sigma^3$ subsequently. Since $\sigma^6=1/(64 b^2 n^4)$, comparing each decreasing tail with its integral gives
$$
\sum_{n>1200}|A(n\pi)|^2\le
\frac{10^6}{192}\left(\frac{18^2}{1200^3}
+\frac{26^2-18^2}{2800^3}\right)
=\frac{1117}{1053696}.
$$
Combining this with (1) and (3) proves the result.

## Reproduction

Run `python -B -I -X utf8 check.py` in this directory, with assertions enabled. The [standard-library certificate](check.py) checks the polynomial inequalities and 750105 steps of the sample propagation in the [recorded run](check_output.txt). This can take several minutes. Floating point only suggests grid increments. The [research log](log.md) records the parameter search and checks. This argument certifies the stated upper bound for the explicit field. It does not determine the infimum over all waveforms.
