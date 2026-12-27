# PC-7157 · A necessary infrared wave-action deficit for a conditional acoustic closure

## Result and limitations

**Revised scope.** For nonconstant data this conditional closure requires a growing depletion of the exact spatially averaged wave action at frequencies below the fixed acoustic layer. Section 6A proves the matching signed logarithm directly from the kinetic equation under the stated hypotheses, localizes the required negative part and gives a test that would invalidate the hypotheses. I cannot rule out that the hypotheses are incompatible for nonconstant data.

Here is a conditional hydrodynamic limit for the **full nonlinear** four-phonon equation. Space is periodic and time is restricted to a fixed macroscopic interval. Assume existence of solutions with the usual entropy inequality and
$$
                0<m\le E=\omega f\le M<\infty                         \tag{1}
$$
uniformly in the scaling parameter. I also require the fast-time translation estimate (9) below on one specific scalar projection of the inverse energy. I obtain strong subsequential convergence of $E$ to a temperature, and a closed, generally nonlocal, equation obeyed by every such limit. No rate of relaxation to local equilibrium or convergence of the rescaled wave-action coefficient is assumed. In the closure an auxiliary potential is determined **uniquely** by the instantaneous profile, up to an irrelevant additive constant.

I have not proved (1) or (9) for the evolution from positive initial data, nor uniqueness of the temperature evolution. The existence of the auxiliary potential is proved for profiles generated in this limit. I do not prescribe a solution theory on arbitrary profiles. The theorem consequently leaves open unconditional convergence and the general spatial setting of the question.

The starting points are [Lukkarinen and Spohn, §§3–5](https://arxiv.org/pdf/0704.1607) and [Mellet and Merino-Aceituno, §§4–6](https://arxiv.org/pdf/1411.5246). In the latter linear limit even the mode that disappears from the answer affects its coefficient. Finite temperature variation makes this correction enter a *multiplicative* attenuation in the acoustic layer. See also [the oscillator-chain review](https://arxiv.org/pdf/2606.01358) and [the inhomogeneous analysis near nonsingular equilibria](https://arxiv.org/pdf/2610.34636). Stability with nonzero chemical potential and small orthogonal perturbations does not supply (1).

## 1. Equation, scaling and closure

Take unit-period space $x$, $k\in(-1/2,1/2]$ with measure $dk$, $\omega=|\sin\pi k|$, $v=\omega'$ and $c=\omega'(0+)=\pi$. Write $\alpha=5/3$, $\delta=\epsilon^{3/5}$. For spatial scale $\epsilon^{-1}$ use time scale $\epsilon^{-8/5}$. The rescaled equation is
$$
 \delta^{\alpha+1}\partial_t E+\delta^\alpha v\partial_x E=Q(E),\qquad
 Q(E)_0=\omega_0\int\prod_{i=0}^3 E_i\,\Delta(\omega/E)\,d\mu_0 . \tag{2}
$$
Here $\Delta u=u_0+u_1-u_2-u_3$. The measure $dk_0\,d\mu_0$ is the nontrivial resonance measure from conservation of lattice momentum and frequency, including the positive constant multiplying the collision operator. Exchange solutions contribute zero. Use solutions to (2) with $E(0,x,k)=T_0(x)$, (1) and
$$
 \int_0^L\int dx\,dk_0\,d\mu_0\ \prod_i E_i\,[\Delta(\omega/E)]^2\,dt
 \le C_L\delta^{\alpha+1}.
$$
For smooth positive bounded solutions the estimate follows by testing with $1/E$ and symmetrizing, since the corresponding entropy is $\int\log E$. The identities $\int Q\,dk=\int Q/\omega\,dk=0$ follow from the same symmetries. Only the collision moment is taken in the second identity.

Let $V=\omega^2\int d\mu_0$ and $\nu=\lim_{k\to0}V(k)/|k|^\alpha$. For the limit $T$ at a.e. time introduce
$$
 s(x)=\frac{\nu}{c}\int_0^x T(z)^2\,dz,\quad S=s(1),\quad U(s)=T(x(s)).
$$
The following equations are periodic in $s$ with period $S$. Select a periodic $H\in W^{1,8/3}$ and set, for $\sigma=\pm1,\ y>0$,
$$
 e_\sigma(s,y)=\int_0^\infty y^\alpha U(s-\sigma l)
 \exp\!\left[-y^\alpha l-\sigma y^{\alpha-1}
             (H(s)-H(s-\sigma l))\right]\,dl.                         \tag{3}
$$
Select $H$ by the requirement
$$
 \partial_x\int_0^\infty(e_+-e_-)(s(x),y)\,\frac{dy}{y}=0 .            \tag{4}
$$
Use candidates giving the stated bounds $m\le e_\sigma\le M$ with convergent currents in $L^1(dx)$. The spatial constant in (4) need not be specified. Then the **single equation** is
$$
 \partial_t T+\partial_x J[T]=0,\qquad
 J[T]\,(x)=c\int_0^\infty(e_+-e_-)(s(x),y)\,dy,\qquad T(0)=T_0 .         \tag{5}
$$
Convergence is strong in $L^2(dt\,dx\,dk)$ on finite time intervals along subsequences. Equation (5) holds distributionally with $J$ in $L^2(dt\,dx)$ and the initial condition in the weak formulation.

## 2. What the entropy bound gives

Use the following facts for the fixed linearized operator (see [Mellet and Merino-Aceituno, Propositions 5.2, 5.3 and Lemma 5.8](https://arxiv.org/pdf/1411.5246)).

* $V\asymp |k|^\alpha$ and $0<\nu<\infty$.
* The quadratic form $\int [\Delta(\omega h)]^2 dk_0\,d\mu_0$ controls squared distance in $L^2(V\,dk)$ to $\operatorname{span}(1,1/\omega)$.
* For each leg $i=1,2,3$ the positive integral map $g\mapsto\omega_0\int\omega_i g_i\,d\mu_0$ sandwiched between $V^{-1/2}$ on both sides is compact on $L^2(dk)$. This uses compactness for the two kernels separately, before their signed sum. See [Lukkarinen and Spohn, (2.6)–(2.9), Propositions 4.3 and 4.4](https://arxiv.org/pdf/0704.1607), taking the multiplier $\omega/\sqrt V=O(|k|^{1/6})$ in our notation. The incoming partner uses their $K_1$, each outgoing leg their $K_2$.

Project $h=1/E$ in this weighted space and write $h=a+b/\omega+r$. Both coefficients are bounded, and with all unmarked norms over macroscopic space and time we have
$$
 \|\sqrt V r\|_{L^2_{t,x,k}}\le C\delta^{4/3},\qquad
 \|b/\delta\|_{8/3}\le C .
$$
Indeed for $0<|k|<c_0|b|$ with $c_0$ small, $|r|\ge |b|/(2\omega)$, giving a cost at least $C|b|^{8/3}$. Clip $a$ to $[1/(2M),2/m]$ and add the discrepancy to $r$. This preserves the estimate. On any fixed annulus of $k$ away from zero, a need to clip implies either $|b|\ge c_1>0$ or a fixed lower bound on the weighted residual norm there. The exceptional set therefore has measure $O(\delta^{8/3})$.

Write $\theta=1/a$ after clipping and $B=b/\delta$. Then
$$
 \|E-\theta\|_{L^2_{t,x,k}}\le C\sqrt\delta,\qquad
 \left\|\frac{1}{\delta}\int_{|k|>R\delta} vE\,dk\right\|_2
 \le CR^{-1/3}\quad(R\ge1).                                           \tag{6}
$$
For the first inequality bound $|k|<\delta$ directly and use $|E-\theta|\le C(|r|+\delta |B|/\omega)$ outside. For the second, reflect $k$. The odd difference of $E$ is controlled by $C(|r(k)|+|r(-k)|)$, since both projected modes are even. Apply Cauchy–Schwarz with $V$. In particular $\bar E=\int E\,dk$ has bounded time derivative in $L^2_t H^{-1}_x$ by (2).

## 3. Passing through the nonlinear collision at fixed acoustic scale

On every fixed $0<p<y<q<\infty$ set $E_\sigma^\delta=E(t,x,\sigma\delta y)$. The following approximation holds in $L^1(dt\,dx\,dy)$:
$$
 \frac{Q(E)(\sigma\delta y)}{\delta^\alpha}
 =\nu y^\alpha\theta^2
       \left[\theta-\left(1+\frac{\theta B}{cy}\right)E_\sigma^\delta\right]+o(1).       \tag{7}
$$
The left side is also bounded in $L^2$ on the interval.

To see this, use $\Delta(\omega h)=\Delta(\omega r)$. In the expansion of the right side of (2) the three other legs of $\Delta(\omega r)$ are negligible, even with bounded nonlinear factors. In absolute value use the three positive maps from §2 on $|r|$. A compact operator localized on its output to $|k|<q\delta$ has operator norm $o(1)$, by uniformity on compact sets. Hence their $L^2(dk\,dt\,dx/V)$ norm there is $o(\delta^{4/3})$. Converting to $dy$ and dividing by $\delta^\alpha$ costs $O(\delta^{-(\alpha+1)/2})$, exactly the compensating power.

For the remaining term, the conditional average of $E_1E_2E_3$ under $d\mu_0/\int d\mu_0$ can be replaced by $\theta^3$ strongly in $L^2$ on this annulus. For clarity, let $P_i$ denote conditional averaging of a function of leg $i$. On two fixed comparable annuli $p\delta<|k_0|<q\delta$, $p'\delta<|k_i|<q'\delta$, the operator $P_i$ is bounded by the same compact sandwich with bounded extra multipliers since both frequencies are comparable. Thus $P_i$ of this second indicator tends to zero in the rescaled norm. For $|k_i|<p'\delta$ and $p'<p/2$, this comparison loses the factor $\omega_0/\omega_i$. Instead use the two bare kernels in [Eq. (40) of the same paper](https://arxiv.org/pdf/1411.5246). They have denominators
$$
 \sqrt{(\cos\pi k_0+\cos\pi k_i)^2\pm4\sin\pi k_0\sin\pi k_i}
$$
on $[0,1]$, with the real positive domain restriction. On equal edges they are bounded. On opposite edges the plus kernel is bounded by $C/\sqrt{|k_0 k_i|}$ in signed coordinates, with integral $O(1)$ on this region. For the minus kernel, with $u=|k_0|,z=|k_i|$, the radicand is $(\cos\pi u-\cos\pi z)^2-4\sin\pi u\sin\pi z$. It starts at $O(u^4)$ and has derivative $\le -c_2u$ up to $p'\delta$. Thus the integral is $O(u)$. Divide by $\int d\mu_0\asymp\delta^{-1/3}$.

Finally on $|k_i|>q'\delta$ the $b/\omega_i$ term costs at most $C|B|/q'$. The residual part is controlled by the compact sandwich again since $\omega_0/\omega_i$ is bounded. First send $\delta$ to zero and then $q'$ to infinity. This proves the replacement. The factor $r_0$ is bounded in the rescaled $L^2$, so the product error vanishes in $L^1$. These estimates give (7), including the asserted $L^2$ bound.

## 4. Two kinds of compactness

The field $\theta$ is strongly precompact. For $B$ I prove spatial compactness. A separate slowness condition (9) will be used to freeze the projection over fast time intervals.

Work with a smooth time cutoff supported in the interior and extend by zero. On $R<y<2R$ with normalized measure $dy/R$, for fixed large $R$ we have
$$
 E_\sigma^\delta=\theta-\theta^2 B/(cy)+O_{L^2}(R^{-4/3})+o_{\delta\to0}(1). \tag{8}
$$
The residual $r$ has norm $O(R^{-4/3})$ there. Expand the reciprocal in $b/\omega$ where this term is small, using a bounded Lipschitz extension of the reciprocal away from the positive interval. The error after removing $r$ is at most $C\min(|B/y|^2,|B/y|)$, bounded by $C|B/y|^{4/3}$. This gives (8) using the moment of $B$.

Let $\tau,n$ be Fourier variables in time and space and $D=|\delta\tau|+|n|$. The $y$ average $F_\sigma$ of the cut-off $E_\sigma^\delta$ satisfies
$$
 (\delta\partial_t+\sigma c\partial_x)F_\sigma=G_\sigma+\partial_x g_\sigma,
 \quad \|G_\sigma\|_2\le C_R,\quad\|g_\sigma\|_2\le C_R\delta^2
$$
by (7) and the velocity expansion. On $D>K$ and $|\delta\tau+\sigma cn|\ge c_3D$, Plancherel bounds its norm by $C_R(K^{-1}+\delta^2)$. The two signs cover the whole region if $c_3$ is small. Both averages are within $O(R^{-4/3})+o(1)$ of the same cut-off field $\theta-(\log 2)\theta^2 B/(cR)$. Thus as $\delta\to0$ followed by $K\to\infty$ the upper limit of the tail norm of $\theta$ is at most $C/R$. It vanishes since $R$ was arbitrary. Subtract $\theta$ and multiply by $R$ in the same comparison to bound the limiting tail norm of $\theta^2 B$ by $CR^{-1/3}$. This too vanishes.

Spatial tails of $\bar E$ are now small by (6) and every fixed spatial Fourier coefficient has bounded time derivative in $L^2$. Consequently $\bar E$ and $\theta$ converge strongly along a subsequence to the same $T$, including near endpoints by boundedness. The Fourier tail result for $\theta^2 B$ implies uniform spatial translation continuity in $L^2$ along the sequence. This passes to $B$ by division using (1), clipping, strong compactness of $\theta$ and the uniform $L^{8/3}$ bound for $B$.

**Additional slowness condition.** For every finite $A$ assume on each compact interior time interval
$$
  \int_{-A}^{A}\|B(t+\delta u,x)-B(t,x)\|_{L^2_{t,x}}^2\,du\longrightarrow0. \tag{9}
$$
This is a test on the coefficient of $1/\omega$ in the weighted projection of $1/E$, divided by $\delta$. It permits oscillations on time scales tending to zero but large compared to $\delta$. For example it holds if the unscaled projection coefficient has time derivative tending to zero in $L^1$ locally, by interpolation with the moment bound. The Fourier estimate already eliminates tails at arbitrarily high scaled frequency but cannot by itself exclude a concentration at fixed nonzero scaled frequency. **Without (9)** the strong temperature compactness and the acoustic approximation (7) still hold.

## 5. Freezing and identifying the acoustic layer

It is useful to retain the whole fast-time equation rather than drop a time derivative inside a product. Sample a time $t$ uniformly in a compact interior interval of positive length and translate the fields to $(t+\delta u,x)$ for all bounded fast times $u$. Along a further subsequence take a joint limit of the following random objects:

* $t$ and the slices $\theta(t,\cdot),B(t,\cdot)$ with the strong $L^2_x$ topology,
* their translates in strong $L^2_{\rm loc}(du\,dx)$,
* the translates of $E_\sigma^\delta$ in weak star on bounded subsets of $L^\infty(du\,dx\,dy)$ locally for $y>0$.

Here and below one may extend fields outside their time interval by bounded values, as only fixed fast windows enter the limit. To justify this extraction, the expected squared spatial Fourier tails of the slices go to zero uniformly along the subsequence, by §4. Selecting cutoffs for successive tail tolerances with summable exceptional probabilities gives tightness by finite-dimensional approximation. By (9) and strong temperature compactness the translates differ from the corresponding constant-in-$u$ slices by terms going to zero in mean square. Weak star on the indicated balls is compact metrizable by separability. Thus ordinary weak convergence of laws on a countable product of Polish spaces suffices, or one can use an almost sure Skorokhod representation there. In the limit the slices are $T(t,\cdot)$ and some $\mathcal B(\cdot)\in L^{8/3}_x$ (by lower semicontinuity), constant in $u$. The first identification follows also by testing the joint law of time and temperature against bounded continuous functions and using strong convergence. The second slice may at first depend on the sample beyond $t$.

By (7), the estimates on errors still hold in expectation on each compact fast window. Equation (2), in distributions in $u,x,y$, passes to
$$
 (\partial_u+\sigma c\partial_x)e_\sigma
  =\nu y^\alpha T^2\,[T-(1+d(x)/y)e_\sigma],\qquad
 d=T\mathcal B/c .                                                      \tag{10}
$$
Indeed the coefficients multiplying the weak star fields converge strongly in local $L^1$, and the equation can be tested first on a countable dense set. The limit satisfies (1) for all fast times in the essential sense.

For almost every $y$, (10) holds along characteristics by the change to translating coordinates. Time-average either sign over $[-A,A]$ at fixed $y$, and take a weak star limit as $A\to\infty$. The endpoint terms vanish and the average $w$ is periodic, absolutely continuous in $s$ and solves
$$
 \sigma \partial_s w=y^\alpha [U-(1+d/y)w] .
$$
In particular $m\le w\le M$. Integrating the logarithmic derivative gives
$\int_0^S d\,ds=y\int_0^S(U/w-1)\,ds$.
Letting $y\downarrow0$ forces $\int d\,ds=0$, so $d=\partial_s H$ for a periodic $H\in W^{1,8/3}$. For fixed $y>0$ the homogeneous evolution in (10) decays by exactly $\exp(-S y^\alpha)$ per full spatial traversal. Boundedness for *all* past times then forces the stationary solution (3), by variation of constants. In particular $e_\sigma$ is independent of $u$.

## 6. The singular conservation law and uniqueness of the closure

The integral of $E/\omega$ itself is infinite. Work instead with $\int Q/\omega=0$, divided by $\delta^\alpha$. For $|k|<p\delta$ its contribution has $L^2_{t,x}$ norm at most $Cp^{1/3}$. This follows by Cauchy–Schwarz directly on the resonance measure, using the entropy bound and $\int_{|k|<p\delta} V/\omega^2=O((p\delta)^{2/3})$.

For $|k|>R\delta$ use the fast equation. The spatial term is the derivative of a flux of norm $O(R^{-4/3})$ by the odd-part estimate used in (6), with weight $1/\omega$. The time term is
$$
 \partial_u\int_{|k|>R\delta}\frac{E-\bar E}{\omega}\,dk+
 \left(\int_{|k|>R\delta}\frac{dk}{\omega}\right)\partial_u\bar E .
$$
The quantity under the first derivative is bounded in $L^2_{t,x}$ by
$C(R^{-1}+R^{-4/3}+\sqrt\delta\,|\log\delta|)$
using §2. For the second term $\partial_u\bar E=-\delta\partial_x J_\delta$, where $J_\delta=\delta^{-1}\int vE\,dk$ is bounded in $L^2$. Thus the logarithm from the high-frequency integral is harmless. All these estimates transfer in mean to compact fast windows.

On $p<y<R$ pass to (10) in the scaled wave-action identity. The time part vanishes by stationarity and the remaining term is $\partial_x\int_p^R(e_+-e_-)\,dy/y$. For convergence at zero use (3). In the absence of the second term of the exponent the exponential average differs from the spatial $s$-mean of $U$ by $O(y^\alpha)$, by integrating its bounded periodic centered primitive. The extra exponential changes the answer by $O_H(y^{\alpha-1})$ uniformly for $y<1$. For convergence at infinity, the argument of (6) with an absolute value on the odd part gives in the limit
$$
 \left\|\int_R^\infty |e_+-e_-|\,dy\right\|_{L^2(\text{sample},x)}
 \le C R^{-1/3}.                                                       \tag{11}
$$
For example first restrict to finite bands and average over a unit $u$ interval, use weak lower semicontinuity of the mixed norm, then increase the band. These facts and the preceding error bounds show (4) almost surely by testing the identity, then taking $p\downarrow0,\ R\uparrow\infty$.

**Uniqueness.** For two candidates $H_1,H_2$ consider the difference of their currents in (4). This difference is continuous in $s$ even for bounded $U$. For each $y$ the solutions are continuous by their first-order equations. At zero the preceding uniform bound suffices. At large $y$ the change in either $e_\sigma$ is $O(y^{\alpha-1-5\alpha/8})=O(y^{-3/8})$. Indeed the potentials are $5/8$ Hölder, and on setting $z=l y^\alpha$ the exponent correction is bounded by $C y^{-3/8} z^{5/8}$. Thus the difference with measure $dy/y$ converges uniformly. At a maximum of $H_1-H_2$, unless it is constant, the integrand change in (3) is strictly negative after integration for $\sigma=+$ and strictly positive for $\sigma=-$, since $U$ is bounded below. At a minimum the signs reverse. This contradicts the spatial constancy of the current difference. Hence $H$ is unique up to a constant.

Consequently every limiting conditional distribution at fixed $t$ gives the same $e_\sigma$ and $J$. Measurability along the limiting trajectory can also be taken from conditional expectations. To identify the weak limit of $J_\delta$, use the translated fields averaged over $0<u<1$ in tests smooth in $t,x$. This makes an $o(1)$ change by translation of the test. Apply (6) and (11) at large $y$, boundedness at small $y$, and the fixed-band limit in between. This proves (5) on the interior. The uniform $L^2$ bound of $J_\delta$ allows extension to tests reaching time zero, with initial term $T_0$ in the exact energy equation.

**A variational selection of the potential.** In fact (4) has spatial constant zero. For each $y$, multiply (3) by $U(s)$ and integrate over the optical period. Translating $s$ by $l$ in one of the two integrals shows that $\int U(e_+-e_-)\,ds=0$. Passing through the action current cutoffs gives the assertion, since $U>0$. The same argument gives $\int U J\,ds=0$ for the energy flux.

There is a strictly convex characterization at fixed $U$, modulo additive constants. Write $\Delta_l H=H(s)-H(s-l)$ and define on periodic $W^{1,8/3}$
$$
 \Phi_U(H)=\int_0^\infty dy\int_0^\infty e^{-y^\alpha l}dl
 \int_0^S U(s)U(s-l)\,[\exp(-y^{\alpha-1}\Delta_l H)-1]\,ds .
$$
Use the indicated order. At large $y$, $z=y^\alpha l$ and the Hölder estimate in §6 bound the absolute contribution per $dy$ by $C_H y^{-\alpha-3/8}$. At small $y$ the quadratic remainder costs $O_H(y^{\alpha-2})$. The potentially singular linear part has a periodic coefficient
$\int U(s)U(s-l)\Delta_l H\,ds$
of mean zero in $l$ by interchanging the two points. Its primitive is bounded, so the linear contribution after $l$ integration costs only $O_H(y^{\alpha-1})$. These bounds hold also for the first variation in a fixed direction, locally uniformly along each line of potentials.

For a direction $G$, differentiate first between two $y$ cutoffs and translate $s$ in the term involving $G(s-l)$. At the selected potential the derivative is
$$
 D\Phi_U(H)[G]=-\int_0^S G(s)U(s)
       \int_0^\infty(e_+-e_-)(s,y)\,\frac{dy}{y}\,ds=0 .
$$
Strict convexity modulo constants follows from the positive weights and strict convexity of the exponential on every interval of $y$. Distinct potentials modulo constants have differing increments on a set of positive measure in $(s,l)$. Hence the selected potential is the unique minimizer modulo constants. This argument uses existence from the kinetic limit and does not establish attainment for arbitrary input profiles.

## 6A. Exact wave-action balance and a necessary infrared deficit

The [review of #8811](https://github.com/OpenRSI-Foundation/physics-commons/issues/8811) identified a consequence which the fixed-band derivation missed. Here I prove the matching deficit, localize it away from the very lowest modes and give a necessary dynamical estimate on the exact collision term. This is a compatibility requirement on sequences satisfying the hypotheses. I do **not** establish the existence of such a sequence for nonconstant initial data.

Write $\langle\cdot\rangle$ for spatial mean and $T_b=\langle T_0\rangle$. Set $a_\delta(t,k)=\langle E(t,\cdot,k)\rangle-T_b$. For a bounded nonnegative smooth time test $\varphi$ compactly supported in $(0,L)$ define
$$
 D_\delta(p)=\int_0^L\varphi(t)\int_{|k|<p\delta}
                 a_\delta(t,k)\,\frac{dk}{\omega(k)}\,dt,\qquad
 G(t)=\frac{\langle T^3\rangle}{\langle T^2\rangle}-T_b .
$$
Under the assumptions of the conditional limit, along the same subsequence as in Section 6,
$$
 \lim_{\delta\downarrow0}D_\delta(p)
  =-\frac{2}{c}\log(1/p)\int_0^L\varphi G\,dt+O_\varphi(1)
 \qquad (p\downarrow0).                                           \tag{A}
$$
Here $c=\pi$. The order of limits matters. The energy identity gives $\langle T\rangle=T_b$ a.e. and $G$ is nonnegative, strictly positive at every nonconstant time slice by strict positive covariance of $T$ and $T^2$ there.

**Exact finite-scale statement.** Average (2) over space first, so
$\delta^{8/3}\partial_t a_\delta=\langle Q\rangle$ and $a_\delta(0,k)=0$. Cauchy–Schwarz in time, space and the resonance measure, the entropy estimate and the bounded energy give
$$
 \sup_{0\le t\le L}\int_{|k|<h}|a_\delta(t,k)|\,\frac{dk}{\omega(k)}
 \le C_L\delta^{-4/3}
 \left(\int_{|k|<h}V/\omega^2\,dk\right)^{1/2}
 \le C_L(h/\delta^4)^{1/3}.                                    \tag{B}
$$
The time supremum can be taken on the integrated representative. Indeed $\omega^{-1}Q$ is the signed integral of $\prod E_i\,\Delta(\omega/E)$, and the measure of the cut resonance set is bounded by $C h^{2/3}$. Thus the subtracted spatial mean is absolutely integrable against the singular weight at each fixed $\delta$. Integrating the exact wave-action collision invariant proves $\int a_\delta\,dk/\omega=0$. This argument avoids subtracting two infinite totals. It does not require absolute convergence before spatial averaging of a streaming initial profile.

**Passage to the limit outside the lowest band.** For $R\ge1$ the part of this identity on $|k|>R\delta$, tested with $\varphi$, is bounded by
$$
 C_\varphi(R^{-1}+R^{-4/3}+\sqrt\delta\,|\log\delta|).
$$
Indeed replace $T_b$ there by the spatial mean of $\bar E=\int E\,dk$ using energy conservation. Subtract and add $\theta$ as in (6), integrate $\delta|B|/\omega^2$, apply weighted Cauchy–Schwarz to $r/\omega$, and use $\|\theta-\bar E\|_2=O(\sqrt\delta)$. On the fixed band $p\delta<|k|<R\delta$, Section 6 gives the limit
$$
 \frac1c\int\varphi(t)\int_p^R
   \left\langle e_+(s(x),y)+e_-(s(x),y)-2T_b\right\rangle
     \frac{dy}{y}\,dt .
$$
The mean is in physical $x$. The fixed-band passage follows by using the same translated tests as for the energy current, now with the sum of the signs and a bounded weight on this band. The tail estimate makes the limit Cauchy as $R\to\infty$.

On $0<y<1$, the $s$-mean of $U$ is $\langle T^3\rangle/\langle T^2\rangle$. Each sign in (3) differs from this mean by at most $C y^\alpha+C y^{\alpha-1}\operatorname{osc}H$. Indeed the uncorrected average has the bounded-primitive estimate of Section 6. The relative exponential change is at most a constant times $y^{\alpha-1}\operatorname{osc}H$ when this product is at most one. For a larger product use boundedness of the corrected and uncorrected solutions. Since $H'=T\mathcal B/c$ in optical coordinates, the oscillation is integrable in time by bounded $T$ and the projection moment estimate. Both error terms are integrable with $dy/y$. Combining the fixed band, the tail and the finite-scale identity proves (A).

**Where the negative weight must occur.** Denote positive and negative parts by $[z]_\pm=\max(\pm z,0)$. From (B) the region $|k|<\delta^4$ costs only $O_\varphi(1)$. Hence
$$
 \liminf_{\delta\downarrow0}\int\varphi\int_{\delta^4<|k|<p\delta}
       [a_\delta]_-\,\frac{dk}{\omega}\,dt
 \ \ge\ \frac2c\log(1/p)\int\varphi G\,dt-C_\varphi .             \tag{C}
$$
In particular, if $\int\varphi G>0$, for **each fixed** $p_0>0$ the negative-part mass in $\delta^4<|k|<p_0\delta$ tends to infinity. Apply (C) with any smaller $p$ and then let $p$ decrease. Since $a_\delta$ is bounded, a bounded logarithmic width of depleted frequencies is insufficient. For nonconstant $T_0$ a time test with positive integral exists since (5) gives a weak trace at zero and continuity of smooth spatial test averages.

**A collision-level diagnostic.** To distinguish this from an upward-relaxation approximation, put $P_j(t)=\langle\bar E(t,\cdot)^j\rangle$ and
$$
 F_\delta(t,k)=\langle Q(E)\rangle
       -V(k)\,[P_3(t)-P_2(t)\langle E(t,\cdot,k)\rangle].
$$
This is a computable residual on the full trajectory, including spatial covariance and all collision corrections. The scalar equation for $a_\delta$ has damping $VP_2/\delta^{8/3}$ and forcing $[V(P_3-T_bP_2)+F_\delta]/\delta^{8/3}$. The first forcing term is nonnegative by the same covariance argument. Integrating from zero and using $P_2\ge m^2$ gives
$$
 \int_0^L\varphi(t)[a_\delta(t,k)]_-dt\le
 \|\varphi\|_\infty\min\left(\frac{L}{\delta^{8/3}},\frac{1}{m^2V(k)}\right)
 \int_0^L[F_\delta(t,k)]_-dt .
$$
Thus the right side integrated with $dk/\omega$ on the band in (C) must also meet that lower bound. If the exact dynamics admits a uniform bound on this weighted negative forcing over $|k|<p_0\delta$, then (1), (9) and the entropy hypotheses **cannot** hold together for nonconstant data. A model that simply drops this forcing misses the necessary infrared layer. No such uniform bound follows from the fixed-annulus approximation (7), which cannot be integrated down to zero with this weight. The question of whether the full kinetic solution develops that deficit or fails the hypotheses is left open.

## 7. Nonlinear dissipation and the order of the closed equation

The cell gives more than a linear consistency check. For the limits above define
$$
 R_\sigma=U-(1+d/y)e_\sigma,\quad
 \mathcal P(t)=\sum_\sigma\int_0^S\!\int_0^\infty
       y^\alpha\frac{|R_\sigma|^2}{U e_\sigma}\,dy\,ds .
$$
Then $T\in L^2_t H^{4/5}_x$, $J\in L^2_t H^{1/5}_x$ and
$$
 \frac{d}{dt}\int\log T\,dx=c\mathcal P(t),\qquad
 \mathcal P(t)\ge c_4\|T-\langle T\rangle_x\|_{H^{4/5}_x}^2           \tag{12}
$$
with $c_4>0$ depending on the bounds and fixed normalization. The derivative is in distributions.

First, Cauchy–Schwarz on the collision integral gives
$\int |Q|^2/V\,dt\,dx\,dk\le C\delta^{\alpha+1}$
from the entropy estimate. Consequently the rescaled left side of (7) is bounded in $L^2(y^{-\alpha}dt\,dx\,dy)$ with a constant independent of the annulus, including on translated windows in mean. Pass by weak lower semicontinuity as in (11), and then exhaust the positive axis. This proves time integrability of $\mathcal P$, since the optical Jacobian and $T$ are bounded above and below. The sampling argument can use the entire interval in the limit by exhausting its interior, with the bounds on unnormalized integrals uniform.

At fixed time, (1) implies $|R_\sigma|\ge m|d|/(2y)$ when $0<y<m|d|/(4M)$. Integration shows $\int|d|^{\alpha+1}ds\le C\mathcal P$. For $y\ge2|d|$ expand $1/(1+d/y)$ once in the cell equation to bound $|e_\sigma-U+Ud/y|$ by $C(|R_\sigma|+|d/y|^2)$. Below that split use $C(1+|d|/y)$. Hence
$$
 \sum_\sigma\int\!\!\int
   \big[y^\alpha |e_\sigma-U+Ud/y|^2+
   y^{-\alpha}|\partial_s e_\sigma|^2\big]\,dy\,ds\le C\mathcal P,        \tag{13}
$$
using $\sigma\partial_s e_\sigma=y^\alpha R_\sigma$. Both power integrals converge because $1<\alpha<3$.

For a nonzero optical Fourier number $\xi$ minimize the two terms of (13) over the coefficient of $e_\sigma$. The resulting integrand is
$$
 \frac{y^\alpha\xi^2}{y^{2\alpha}+\xi^2}
 \left|\widehat U-\widehat{Ud}/y\right|^2 .
$$
Substitute $y=|\xi|^{1/\alpha}z$. The weighted Gram matrix of $1,1/z$ is strictly positive, giving control of $|\xi|^{8/5}|\widehat U|^2+|\xi|^{2/5}|\widehat{Ud}|^2$. The change of coordinate is uniformly bi-Lipschitz, proving the inequality in (12). Taking the difference of the two signs in (13) controls the odd part in Fourier space with weight $y^\alpha+\xi^2 y^{-\alpha}$. For $j=0,1$ integrate against $y^{-j}$ by Cauchy–Schwarz. The reciprocal-weight integral is a constant times $|\xi|^{(1-2j)/\alpha-1}$. Thus the energy and action currents converge under removal of both cutoffs in $H^{1/5}$ and $H^{4/5}$ respectively for almost every time, using (11) and the small-$y$ estimate for the mean terms. This proves the stated regularity of $J$.

To justify the identity, pair the energy law with $1/T$. The time chain rule follows by time smoothing in the triple $H^{4/5}\subset L^2\subset H^{-4/5}$, since $\partial_t T\in L^2_t H^{-4/5}$ and reciprocals of the time-smoothed temperatures stay bounded in $L^2_t H^{4/5}$ and converge weakly there. In optical coordinates this pairing gives $-c\int (1/U)\partial_s\int (e_+-e_-)\,dy\,ds$. The change of variables follows first with truncated currents and then by the Sobolev convergence just proved. Add the zero pairing of (4) with $-c d/U$, valid since $d/U=(Ud)/U^2\in H^{1/5}$ at this time by the one-dimensional Sobolev multiplication rule. Using common finite cutoffs, the sum becomes
$$
 -c\sum_\sigma\int\!\!\int y^\alpha R_\sigma (1+d/y)/U\,dy\,ds .
$$
For each $y$, $\int y^\alpha R_\sigma/e_\sigma\,ds=0$ by the periodic logarithmic derivative. Adding this zero term multiplied by $c$ gives the positive square in (12) as the cutoffs are removed. In particular a limit obeying the same bounds for all times approaches its constant mean exponentially in $L^2$, by conservation of the mean and quadratic comparison of the log-entropy deficit on $[m,M]$.

## 8. Check against linear theory

In the optical coordinate linearize the **cell equations** about $U=\bar T,\ d=0$. For a nonconstant Fourier perturbation $\vartheta$ with optical wavenumber $\xi$ the response is
$$
 \widehat e_\sigma=\frac{y^\alpha}{y^\alpha+\sigma i\xi}
          (\widehat\vartheta-\bar T\,\widehat d/y).
$$
Write $I_j(\xi)=\int_0^\infty y^{\alpha-j}/(y^{2\alpha}+\xi^2)\,dy$ for $j=0,1,2$. The wave-action constraint yields $\bar T\,\widehat d=\widehat\vartheta I_1/I_2$. The energy current is $-2ic\xi\widehat\vartheta (I_0-I_1^2/I_2)$. Cauchy–Schwarz is strict, and $\xi=cq/(\nu\bar T^2)$ for physical wavenumber $q$. This gives decay proportional to $\bar T^{-6/5}|q|^{8/5}$ with the wave-action subtraction. This consistency check uses the linearized equations only. No interchange of small-amplitude and hydrodynamic limits is needed for §§1–6.

The [script](check.py) also checks the two-sign coefficient of the logarithm for a prescribed optical profile. This tests the normalization, without simulating the exact infrared layer. It checks the optical propagation signs by an independent periodic transfer calculation, tests the effect of a nonzero mean attenuation correction, and compares direct quadrature with the linear elimination and temperature scaling. See the [fixed output](check_output.txt).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
