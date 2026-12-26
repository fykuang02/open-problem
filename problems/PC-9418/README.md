# PC-9418 | Sound nonlinearity and an obstruction to rapid elimination of Toda charges

I compute two ingredients of the crossover separately. In the three-field Euler closure, the normalized sound self-coupling at the Toda equation of state has a strict sign at **every** temperature and admissible pressure. This coefficient survives small perturbations. In the actual Hamiltonian dynamics, a corrected cubic Toda charge forces a positive amount of projected sound-current spectral weight into a shrinking frequency band. The guaranteed bandwidth is $O(g)$ for an added $g e^{-2r}$ and $O(g^2)$ for an added $-g r e^{-r}$. The distinction comes from an exact determinant, with a classification of first-order cancellation for single-bond perturbations.

The spectral statements are upper bounds on the frequency window needed to capture a fixed amount of weight. The dynamics can be slower. I do not derive irreversible collision rates, prove removal of all other charges, or infer KPZ asymptotics from a three-field calculation.

## 1. Three-field acoustic normalization

Set the particle mass and Boltzmann constant to one. Write $y=e^{-r}$ and
$$
U(r)=Z(y)+r-1,\quad Z(y)=y+gV(y),\quad
f(r)=-U'(r)=y Z'(y)-1 .
$$
Take $T>0$, $P>-1$, and the product pressure ensemble with density proportional to
$\exp[-(p^2/2+U(r)+Pr)/T]$. The examples below use $g\ge0$ near zero. More generally assume a smooth perturbation with finite indicated moments, vanishing integration-by-parts boundary terms and continuity of the thermodynamic derivatives used below.

Write $\ell=\langle r\rangle$, $e=\langle p^2/2+U\rangle$ at rest and let $s$ be entropy per particle. In local Gibbs states of mean momentum $u$ and total energy per particle $\mathcal E$, the mean currents of stretch, momentum and energy are
$$
j=(-u,P(\ell,\mathcal E-u^2/2),uP(\ell,\mathcal E-u^2/2)).
$$
Indeed $\langle f\rangle=P$ by integration by parts. At rest $c^2=-P_\ell+P P_e=-(\partial_\ell P)_s$, by $de=T\,ds-P\,d\ell$. The characteristic velocities of the full three-variable flux are $0,\pm c$, also away from rest (use internal energy as a primitive variable). For $\sigma=\pm1$, take right and left sound eigenvectors
$$
v_\sigma=\sqrt{T/2}(-1/(\sigma c),1,P/(\sigma c))^T,
\quad w_\sigma=(P_\ell/(\sigma c),1,P_e/(\sigma c))/\sqrt{2T}.
$$
These obey $w_\sigma v_\sigma=1$. The single-site covariance $S$ satisfies $S w_\sigma^T=v_\sigma$. In fact the $(r,e)$ covariance block times $(P_\ell,P_e)^T$ equals the covariances with $f$, by differentiation in the two Gibbs multipliers, and these are $(-T,TP)^T$ by parts. The momentum variance is $T$. This also gives $c^2>0$ by positive definiteness.

Define the quadratic coefficient by the half-Hessian convention of nonlinear fluctuating hydrodynamics. Differentiating the eigenvalue equation along $v_\sigma$ gives
$$
G^\sigma_{\sigma\sigma}=\tfrac12 w_\sigma D^2j[v_\sigma,v_\sigma]
=\tfrac12 D_{v_\sigma}(\sigma c)
=-\frac{\sqrt{T/2}}{2c}(\partial_\ell c)_s .
$$
Both sound vectors are oriented with positive momentum component. Reversing the sign of a normal coordinate reverses its coefficient.

## 2. A strict inequality on the entire Toda state space

At $g=0$ let $x=(1+P)/T>0$. The random variable $y$ is gamma distributed with shape $x$ and scale $T$. The partition integral in $r$ is $e^{1/T} T^x\Gamma(x)$. The constant shift cancels in the entropy. Consequently, with digamma $\psi$,
$$
\ell=-\log T-\psi(x),\qquad e=T/2+xT+\ell-1,\qquad
s=\tfrac12\log T+\log\Gamma(x)-x\psi(x)+x+\mathrm{const}.
$$

Write $h=2(x\psi'(x)-1)$ and $d=h+\psi'(x)$. Along each isentrope, $(\log T)'=h$, $\ell'=-d$ and $P'=T(1+xh)$, where the prime now means $d/dx$. Along fixed $\ell$, $(\log T)'=-\psi'(x)$, hence $P_e=h/d$. We obtain
$$
c^2=\frac{T(1+xh)}{d},\qquad
G^\sigma_{\sigma\sigma}=
\frac{\sqrt{T/2}}{4d}\left(h+\frac{h+xh'}{1+xh}-\frac{d'}d\right)
>\frac{\sqrt{T/2}}8 P_e>0 .
$$

For the inequality let $a(t)=t/(1-e^{-t})$. From $\psi'(x)=\sum_{k\ge0}(x+k)^{-2}=\int_0^\infty a(t)e^{-xt}\,dt$ (the series follows by twice differentiating Euler's limit for $\log\Gamma$), integration by parts gives
$h=2\int_0^\infty a'(t)e^{-xt}\,dt$.
Here $1/2<a'(t)<1$ for $t>0$. The lower inequality reduces to $\sinh t>t$ and the upper to $e^{-t}>1-t$. Thus $h>1/x$, $h'<0$ and $d'<0$. Also
$$
h+xh'=2\int_0^\infty(1-xt)a'(t)e^{-xt}\,dt
\ge -2/(x\exp(1)) .
$$
Indeed one can discard the positive part and use $a'<1$. The negative part has integral bounded in magnitude by $2/(x\exp(1))$ after the substitution $u=xt$. Hence $(h+xh')/(1+xh)>-h/2$ and the displayed strict sign follows.

At fixed $T,P$ the strict sign and $P_e>0$ persist for sufficiently small $g\ge0$ in both examples. This holds uniformly on compact subsets of $T>0,\ P>-1$ by dominated differentiation of the Gibbs integrals. For $V=y^2$ the extra factor suppresses the large-$y$ tail. For $V=y\log y$ its negative part is bounded. At zero, integrals of powers of $\log y$ against $y^{x-1}$ converge locally uniformly in $x>0$. The covariance block is nonsingular, allowing changes of thermodynamic coordinates.

This is the coupling **after restricting** to Gibbs fields. It is not a coupling of the individual modes of integrable generalized hydrodynamics.

## 3. A corrected cubic charge and its exact defect

Use a ring of $N\ge4$ stretches and momenta with dynamical equations
$\dot r_i=p_{i+1}-p_i$, $\dot p_i=f_{i-1}-f_i$. The total stretch is conserved and the ensemble averages over its possible values, so the Gibbs variables are independent across sites. The flow preserves this ensemble by conservation and zero phase-space divergence. Write $(A,B)=N^{-1}\operatorname{Cov}(A,B)$ for real observables. Take
$$
Q_g=\sum_i\left[\frac{p_i^3}{3}+(p_i+p_{i+1})Z_i\right]
-(T+2\langle Z\rangle)\sum_i p_i .
$$
At zero perturbation this is the cubic Toda integral with its linear momentum part removed. For every $g$ it is orthogonal to total momentum by the Gaussian fourth moment, and to stretch and energy by parity. More explicitly its summands regroup into $p_i^3/3-Tp_i$ and $p_i(\bar Z_i+\bar Z_{i-1})$, where a bar denotes centering. Thus
$$
A_g=\|Q_g\|^2=\tfrac23T^3+2T\operatorname{Var} Z .
$$

With $L$ the Hamiltonian generator, $\dot Z_i=-(f_i+1)(p_{i+1}-p_i)$ cancels the momentum-square terms after summation. Hence
$$
LQ_g=\sum_i (Z_i f_{i-1}-Z_{i-1} f_i),\qquad
B_g=\|LQ_g\|^2=2\big(\operatorname{Var} Z\,\operatorname{Var} f-\operatorname{Cov}(Z,f)^2\big).
$$
The sum is unchanged by centering each factor. Distinct bond pairs then have zero covariance as at least one site occurs only once. This proves the identity at finite size.

Write $\Delta_g(a,b)$ for the determinant of the two-variable covariance under the perturbed one-site distribution. The formula is a squared area of centered functions, so adding multiples of one column to the other leaves the determinant unchanged. Since $f-Z=g(yV'-V)-1$, we find
$$
B_g=2g^2\Delta_g(Z,yV'-V).
$$
The order-$g^2$ coefficient vanishes exactly when $yV'-V=\alpha y+\gamma$ on $y>0$, since the unperturbed density is strictly positive and $\operatorname{Var}_0 y>0$. The solutions are $V=\alpha y\log y+\lambda y-\gamma$. For this family $B_g=2g^4\alpha^4\Delta_g(y,y\log y)$ exactly. The $\alpha=0$ case just rescales the exponential plus a constant. This classifies the defect of this particular charge, without excluding further corrections.

In particular,
$$
\begin{array}{c|c}
V & B_g \\\hline
y^2 & 2g^2\Delta_g(y,y^2)\\
y\log y & 2g^4\Delta_g(y,y\log y)
\end{array}
$$
Both determinants have strictly positive finite limits by non-affinity and moment convergence. The second perturbation is tangent to changing the exponent of the Toda potential, as $\partial_a y^a|_{a=1}=y\log y$. For both examples $Q_g$ is genuinely nonconserved at positive $g$.

## 4. The sound current cannot lose this component quickly

Take the microscopic site energy $p_i^2/2+U_i$. The continuity equations give the total currents $\sum_i(-p_{i+1},f_i,p_{i+1}f_i)$. Form their $w_\sigma$ combination and project orthogonally off the span of total stretch, momentum and energy in the covariance inner product. Call the result $J_\sigma$. All projection terms have zero overlap with $Q_g$. The only contributing part is the energy current. Writing $w_e=P_e/(\sigma c\sqrt{2T})$, one obtains
$$
M_g=(J_\sigma,Q_g)=w_e T\operatorname{Cov}(Z,f)
=w_e T^2(1+P).
$$
Here $\operatorname{Cov}(Z,f)=-T\langle\partial_r Z\rangle=T(1+P)$. The overlap is nonzero for small $g$ at every fixed admissible state by Section 2. Removing just total momentum already gives the norm bound
$$
\|J_\sigma\|^2\le W_g=\operatorname{Var}(f)\left(\frac1{2T}+w_e^2 T\right).
$$

Let $\nu_g$ denote the frequency measure of $J_\sigma$ under the full dynamics with the covariance normalization above. For any $\Omega>0$, Cauchy–Schwarz on the low and high spectral projections of $iL$ gives
$$
|M_g|\le\sqrt{A_g\,\nu_g([-\Omega,\Omega])}+\sqrt{W_gB_g}/\Omega .
$$
Indeed the squared high-frequency norm of $Q_g$ is at most $B_g/\Omega^2$. Thus for the two examples at $g>0$, with $\Omega_g=2\sqrt{W_gB_g}/|M_g|$,
$$
\nu_g([-\Omega_g,\Omega_g])\ge M_g^2/(4A_g).
$$
This is a positive floor independent of volume and bounded away from zero as $g\downarrow0$. It persists for any weak bulk limit at each fixed $g$ by the closed-set inequality. Equivalently, a damped integrated correlation has the variational bound
$$
\int\frac{\eta}{\eta^2+\omega^2}\,d\nu_g(\omega)\ \ge\
\frac{M_g^2}{\eta A_g+B_g/\eta}.
$$
Apply Cauchy–Schwarz to $J_\sigma,Q_g$ with reciprocal spectral weights. At $\eta=\sqrt{B_g/A_g}$ this is $M_g^2/(2\sqrt{A_gB_g})$, of order $g^{-1}$ and $g^{-2}$ respectively.

A direct time-domain statement avoids assigning a relaxation time from a spectral peak. The overlap changes by at most $|t|\sqrt{W_gB_g}$ by integrating $\dot Q_g$. Hence at least half its initial magnitude persists for $|t|\le1/\Omega_g$. Any elimination scheme requiring loss of this overlap has to accommodate these times even though the restricted sound nonlinearity is already order one in $g$. No decay law beyond that interval, absence of additional exact charges, noise covariance, or late sound and heat scaling function is assumed or established.

## Sources and reproducibility

- [Doyon et al.](https://arxiv.org/pdf/2311.03438) discuss generalized hydrodynamics. [Spohn](https://arxiv.org/pdf/1305.6412) develops three-field fluctuating hydrodynamics and warns about integrable examples.
- [Lepri, Livi and Politi](https://arxiv.org/pdf/2004.06678) discuss the distinct transport regimes close to integrability. [Vanovac et al., Sec. III](https://arxiv.org/pdf/2603.11712) give the Toda integrals and analyze weak breaking. The determinant and projection calculations above use the specified single-bond perturbations.

Run `python -I check.py` with NumPy and SciPy. It checks the coupling by independently differentiating the isentrope numerically, enumerates all 81 configurations of a three-value product law on four bonds to check both defect orders, and verifies the Gibbs overlap by quadrature. See the [output](check_output.txt) and [work log](log.md).
