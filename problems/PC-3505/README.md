# Screening can stabilize mixed polar and nematic order while its strings gain tension

Consider a constant-density two-moment model with self-advection and active stress. I find an exact linear screening boundary for the mixed state. The increase in active stress upon polar ordering can be **overcome** by the polar contribution to orientational diffusion. A finite wave number can also preempt the long-wave instability. Independently, I obtain the large-separation static cost per length of an isolated neutral half-defect pair near the mixed transition. It turns on with power $3/2$ at ordinary onset and power $1$ on a tricritical path. The change in screening stability need not eliminate that cost.

This is a partial result for deterministic equations. The stability conclusion is local in initial data. The cost refers to the ordering functional, which need not decrease in the active dynamics.

## Specified closure

In a plane write $P=\langle e^{i\theta}\rangle$ and $Z=\langle e^{2i\theta}\rangle$, with

$$
 Q=\frac12\begin{pmatrix}\Re Z&\Im Z\\\Im Z&-\Re Z\end{pmatrix}.
$$

We work near small moments, for instance $2(|P|+|Z|)<1$. A positive one-angle density realizing the moments is $(1+2\Re(Pe^{-i\theta}+Ze^{-2i\theta}))/(2\pi)$. No closure for remote large amplitudes is required for the local dynamics. Let

$$
 V=\frac a2|P|^2+\frac b4|P|^4+\frac{\beta}4(|Z|^2-q_0^2)^2
       -\frac g2\Re(\bar Z P^2),\qquad
 F=\int\left(\frac{D_p}2|\nabla P|^2+\frac{D_q}2|\nabla Z|^2+V\right)d^2x .
$$

All $b,\beta,g,D_p,D_q$ are positive, $0<q_0<1/2$. Vary the alignments independently through $a=a_0-K_p$ and $\beta q_0^2=K_q-K_{q0}>0$, at fixed background conditions. The dynamics use unit mobility for each real component,

$$
 \begin{aligned}
 (\partial_t+(\mathbf u+v\mathbf P)\cdot\nabla)P
   &=D_p\Delta P-(a+b|P|^2)P+g Z\bar P+i\Omega P,\\
 (\partial_t+(\mathbf u+v\mathbf P)\cdot\nabla)Z
   &=D_q\Delta Z-\beta(|Z|^2-q_0^2)Z+(g/2)P^2+2i\Omega Z,\\
 (\Gamma-\eta\Delta)\mathbf u+\nabla\pi&=-\zeta\nabla\cdot Q,\qquad
 \nabla\cdot\mathbf u=0,\qquad
 \Omega=(\partial_x u_y-\partial_y u_x)/2 .
 \end{aligned}
$$

Here $\mathbf P=(\Re P,\Im P)$, $v,\eta,\Gamma,\zeta>0$ are fixed except when varying substrate friction $\Gamma$. Screening length is $\sqrt{\eta/\Gamma}$. The two moments have common advective transport. We omit flow alignment, density fluctuations, stochastic forcing and passive stress in the fluid equation. This is a phenomenological constant-density limit with an implicit density constraint or reservoir. No particle-level derivation is assumed.

## Mixed branch and a local diagnostic

Let $u=|P|^2$ in the scalar formulas below. At fixed $u$, minimize over $Z$ by locking its phase to twice that of $P$ and taking amplitude $q(u)\ge q_0$ satisfying

$$
 2\beta q(u)(q(u)^2-q_0^2)=g u.
$$

Let $f(u)=V(\sqrt u,q(u))$. Then

$$
 2f'(u)=a+bu-gq(u),\qquad q'(u)=\frac{g}{2\beta(3q(u)^2-q_0^2)} .
$$

Suppose $b\ge b_c=g^2/(4\beta q_0^2)$, so $f''(u)>0$ for $u>0$. Put $\tau=g q_0-a$. At $\tau\le0$ only nematic order minimizes $V$. At small $\tau>0$ there is precisely one mixed minimizing orbit $P=p e^{i\omega}, Z=q e^{2i\omega}$ with $p>0$, $q=q(p^2)$ and $f'(p^2)=0$. Holding $q_0,g,b,\beta$ fixed,

$$
 \tau=(b-b_c)p^2+d p^4+O(p^6),\qquad
 d=f'''(0)=\frac{3g^3}{32\beta^2 q_0^5}.
$$

Both moments are simultaneous in each cell. In a uniform state the spatial products $P(x)\overline{P(x+r)}$ and $Z(x)\overline{Z(x+r)}$ are $p^2,q^2$, with local invariant $\Re(\bar ZP^2)=qp^2$. These values persist after averaging over the common angle. There is also a response test. Compensating a change in $K_q$ with $K_p$ to hold $p$ fixed gives

$$
 (\partial q/\partial K_q)_p=\frac{q}{\beta(3q^2-q_0^2)}>0.
$$

The finite zero-polar limit $q_0$ and this response exclude a second harmonic specified solely by $P$. They do not require inferring simultaneous order from two separate time averages.

## Stability at every wave number

Use the uniform state $(p,q)$ oriented along $x$. Define

$$
 A=2gq,\quad B=\frac{g p^2}{2q},\quad L=A+B,\quad
 S=\frac{\zeta q}{2},\quad C=(D_p-D_q)B,\quad U=D_q L+C.
$$

The friction above which every nonconstant Fourier mode decays on the plane is

$$
 \Gamma_c=\frac{S(D_p t_*+L)}{D_qD_p t_*+U}-\eta t_*,
 \qquad t_*=\frac{[\sqrt{S D_p\max(C,0)/\eta}-U]_+}{D_qD_p}.
$$

For $\Gamma<\Gamma_c$ some mode grows. The first instability is at finite squared wave number $t_*$ precisely when $C>0$ and $S D_p C>\eta U^2$.

To prove the formula, remove the common imaginary Doppler shift. Amplitude perturbations evolve independently of angles to first order, with matrix minus the radial Hessian minus $\operatorname{diag}(D_p,D_q)t$, $t=|k|^2$. This Hessian is positive by the positive $Z$ radial curvature and Schur complement $4p^2 f''(p^2)$. The amplitude modes can drive the angles. For phase perturbations $P=p e^{i\theta}$, $Z=q e^{2i\phi}$ with fixed amplitudes, the projected active force gives $\Omega=X\phi$ at linear order, with

$$
 X=\frac{S t\cos(2\alpha)}{\Gamma+\eta t},
$$

where $\alpha$ is the angle of $k$ to $x$. The angular matrix is

$$
 \begin{pmatrix}-D_p t-A&A+X\\B&-D_q t-B+X\end{pmatrix}.
$$

For $t>0$ its determinant first vanishes as $X$ increases at

$$
 X=t\frac{D_pD_q t+U}{D_p t+L}.
$$

There the second diagonal entry is negative by the zero determinant and positive off-diagonals, hence so is the trace. For any smaller $X$ both modes decay. The worst direction has $\cos(2\alpha)=1$. Thus the threshold is the supremum over $t>0$ of $S(D_p t+L)/(D_qD_p t+U)-\eta t$, whose derivative is $S D_p C/(D_qD_p t+U)^2-\eta$. This proves the assertion, including $t_*=0$ as a limiting mode. For example $q_0=0.2$, $p=0.1$, $g=0.1$, $\beta=D_q=1$, $b=0.2$, $D_p=4$, $\eta=0.02$, $\zeta=2$ give $\Gamma_c\simeq0.20076$ while a long-wave test gives only $0.17651$.

At fixed $\eta>0$, $t_*=0$ sufficiently near the mixed onset. On the pure nematic side with $\tau<0$, the polar modes are damped and the nematic angular equation alone gives $\Gamma_0=\zeta q_0/(2D_q)$. The mixed threshold satisfies

$$
 \frac{\Gamma_c}{\Gamma_0}=1+
 \frac{p^2}{4q_0^2}\left(\frac{g}{\beta q_0}-\frac{D_p-D_q}{D_q}\right)+O(p^4).
$$

Despite $q>q_0$, the mixed state can need **less** friction for stability. This happens for $D_p/D_q>1+g/(\beta q_0)$. The threshold shift is of order $\tau$ on an ordinary path and $\sqrt{\tau}$ at $b=b_c$ when the coefficient is nonzero.

### Persistence on a finite periodic box

For strict $\Gamma>\Gamma_c$, small smooth perturbations on any fixed two-dimensional torus converge to a nearby uniform mixed state. Here are details to distinguish spectral stability from persistence. In $H^s$ for integer $s\ge3$ parametrize the common angle by the phase of the spatial mean of $P$, and write the fields in that rotating frame as $(p,q)+w$. Thus the mean imaginary part of $w_P$ is zero. The frame equation subtracts the angular velocity times $(iP,2iZ)$, with angular velocity determined by the mean constraint, whose denominator stays near $p>0$. At fixed frame angle this removes precisely the neutral eigenvector on the zero mode, leaving the other eigenvalues there strictly damped.

Freeze the linear operator at the initial frame angle. Its semigroup on this slice decays as $M e^{-\mu t}$ in $H^s$, and maps $H^{s-1}$ to $H^s$ with bound $M(1+t^{-1/2})e^{-\mu t}$ for some $\mu>0$. Indeed finitely many modes have a gap, and on the rest the negative diagonal diffusion of order $|k|^2$ dominates bounded terms after the common drift. The elliptic velocity map gains one derivative and vorticity is order zero. Sobolev multiplication therefore bounds the remainder in $H^{s-1}$ by $M(\|w\|_{H^s}+|\Delta\omega|)\|w\|_{H^s}$, where $\Delta\omega$ is frame rotation since freezing, and $|\dot\omega|\le M\|w\|_{H^s}$. These locally Lipschitz bounds give local existence by contraction with the integrable smoothing kernel. In the bootstrap norm $N=\sup_{0\le t\le T}e^{\mu t/2}\|w(t)\|_{H^s}$, integration bounds $|\Delta\omega|\le 2MN/\mu$, and Duhamel gives $N\le M\|w(0)\|_{H^s}+M' N^2$. Small data close this bound by continuity for all times. The angle converges by integrability. The basin size need not be uniform in the box, in $p$ or near marginality.

## Static confinement with both amplitudes free

Remove two fixed unit disks at separation $R$ from the plane. Require $Z$ nonzero outside them with degrees $+1,-1$ around the two holes, corresponding to opposite half-defects. Require the locked state $(p,q)$ outside a compact set. Let $E_R$ be the infimum of $F$ after subtracting the uniform density $f(p^2)$, over continuous piecewise smooth finite-energy fields with these conditions. Define $\mathcal T$ as the analogous one-dimensional infimum for curves from $(p,q)$ to itself, constant outside a finite interval, with $Z$ nonzero and winding once. Then

$$
 \lim_{R\to\infty} E_R/R=\mathcal T .
$$

Indeed vertical slices between the holes (with centers on the horizontal axis) have unit winding in absolute value, by closure at infinity. Dropping horizontal gradients gives $(R-2)\mathcal T$. Conversely repeat a fixed near-minimizing curve along a long rectangle between the holes. Attach fixed end rectangles each containing a hole. At each end the boundary data trace the curve on the shared edge and are constant elsewhere. Extend to the annulus by keeping the data constant along rays from the hole center to the outer boundary. This costs a finite amount independent of separation and has the required opposite degrees, reversing the curve if necessary. Sending $R$ to infinity before the curve error to zero proves the limit.

For $p\downarrow0$ the tension has the sharp laws

$$
 \mathcal T\sim
 \begin{cases}
 \dfrac{2\sqrt{2D_p(b-b_c)}}3\,p^3,& b>b_c,\\[4pt]
 p^4\sqrt{D_p d/3}\displaystyle\int_{-1}^1(1-s^2)\sqrt{s^2+2}\,ds,& b=b_c .
 \end{cases}
$$

To see why angle escapes and amplitude relaxation do not spoil the prefactors, write a lifted path as $Z=Q_a e^{2i\phi}$ and $P=(r+ij)e^{i\phi}$ with real $r,j$. The winding forces $r$ from $p$ to $-p$. A drop to $Q_a\le q_0/2$ costs a positive amount uniformly as $p\to0$. On $[q_0/2,3q_0/4]$ one has $a>gQ_a$ for small $p$, so the minimum at fixed $Q_a$ is at $P=0$ and is separated from $f(p^2)$. Integrate the geometric mean bound from that potential gap and $D_q Q_a'^2/2$ across this interval.

For paths staying above $q_0/2$,

$$
 V-f(p^2)\ge f(r^2)-f(p^2)+(a+g Q_a)j^2/2,\qquad
 D_p|P'|^2+D_q|Z'|^2
 \ge \frac{D_p r'^2}{1+D_p j^2/(4D_q Q_a^2)} .
$$

The latter follows by retaining $D_p(r'-j\phi')^2+4D_q Q_a^2\phi'^2$ and minimizing over $\phi'$. On $|r|\le p$ the potential difference $W(r)=f(r^2)-f(p^2)$ tends uniformly to zero, so $(a+gQ_a)/2\ge W(r)D_p/(4D_q Q_a^2)$ for small $p$. The arithmetic-geometric mean inequality and the required crossing yield the lower bound below:

$$
 \int_{-p}^p\sqrt{2D_p W(r)}\,dr\ \le\ \mathcal T\ \le\
 \int_{-p}^p\sqrt{2\big[D_p+D_q(2r q'(r^2))^2\big] W(r)}\,dr .
$$

For the upper bound choose real $P=r$, $Q_a=q(r^2)$ and fixed director across the sign reversal. Parametrize for equal kinetic and excess potential densities, truncating the approach to the wells with arbitrarily small energy error (join the last small deviations linearly over unit intervals). Return to the original state via an arbitrarily slow locked rotation by $\pi$, with vanishing cost and the required winding.

The bounds differ by relative $O(p^2)$. Integrating $f''$ twice from its stationary minimum gives, uniformly on $|r|\le p$,

$$
 W(r)=(p^2-r^2)^2
 \begin{cases}
 (b-b_c)/4+O(p^2),& b>b_c,\\
 d(r^2+2p^2)/6+O(p^4),& b=b_c .
 \end{cases}
$$

This proves the constants. On the pure nematic side the same slice winding can be spread at arbitrarily small cost with $P=0$, giving zero tension. At nonzero small $p$ the tension stays positive even through the friction threshold. Thus two ways of losing persistent mixed order have different implications for the static string cost. The limit excludes screening by newly created defects and does not imply that a pair stays bound under active forcing.

## Comparison

[Venkatesh et al.](https://arxiv.org/abs/2506.05931) review coupled polar and nematic order. [Aprile et al.](https://arxiv.org/abs/2607.07656) study a dry single-field model. [Vafa and Doostmohammadi, Eqs. (1) and (6)](https://arxiv.org/pdf/2501.04769) discuss locking, tricriticality and a string-tension estimate. [Canevari et al.](https://arxiv.org/pdf/2208.01586) prove minimal connections in a different ferronematic scaling. [Dinelli, Dumoulin and Kruse](https://arxiv.org/pdf/2601.18307) find active strings and report facilitation of bend or splay by nematopolar coupling. The comparison here is an exact screening threshold allowing the opposite shift for unequal diffusivities, together with a relaxed two-amplitude cost in the ordered limits of large separation then small polarization. The control path and static cost are specified above. These exponents should not be assigned to other parametrizations or to moving active pairs without further analysis.

## Research record

[PC-3505](https://openrsi.foundation/openrsi-physics/commons/p/PC-003505/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy differentiates the four real field components, tests a finite-wave instability missed by the long-wave criterion and checks both signs of the screening shift. Quadrature compares upper and lower planar string actions to the ordinary and tricritical coefficients.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
