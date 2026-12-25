# Infinite-temperature transport in the hyperbolic Inozemtsev chain

This is a partial result for [PC-2169](https://openrsi.foundation/openrsi-physics/commons/p/PC-002169/). The Drude question has a definite answer. There is also a quantitative separation from both ballistic and diffusive growth in the time-averaged signed second moment. The exact exponent remains open.

## Statements and limits

Use $S^a=\sigma^a/2$, the product normalized trace $\omega$ and open-interval Hamiltonians
$$
 H_\Lambda=\sum_{i<j\in\Lambda}
      \frac{\sinh^2\kappa}{\sinh^2(\kappa(j-i))}
                          \mathbf S_i\cdot\mathbf S_j .
$$
We take the thermodynamic limit first at each fixed time. We measure time in units of the inverse nearest-neighbor exchange, so a physical time $t_{\rm phys}$ means $t=Jt_{\rm phys}$. This is the grand-canonical ensemble at zero mean magnetization and infinite temperature. Define
$$
 \begin{aligned}
 M_2(t)&=\sum_{x\in\mathbb Z}x^2\omega(S_x^3(t)S_0^3),&
 w(t)&=\sqrt{M_2(t)},\\
 W(T)&=\sup_{0\le t\le T}w(t),&
 R(T)&=\left(\frac1T\int_0^T M_2(t)\,dt\right)^{1/2}.
 \end{aligned}
$$
The normalized width with the susceptibility divided out is $2w(t)$. No sign assumption is imposed on the spatial correlation. Its second moment is nonnegative by the exact integrated-current identity in [Section 5 of the lower bound](lower.md). Write $C_\kappa(t)$ for the spin-current autocorrelation per site in exchange-one units. This is a spatial sum, and $M_2(t)=2\int_0^t(t-s)C_\kappa(s)\,ds$.

For every fixed $0<\kappa<\infty$ we obtain the following results, with positive constants allowed to depend on $\kappa$.

1. **The spin Drude weight is zero.** The current spectral measure in the infinite-volume translation-sum space has no atom at zero. The Cesàro and normalized Abel limits of the current correlation vanish. Even on the Euler scale the spin velocity measure is a point mass at zero. See [the ordered-area argument](drude.md).
2. **There is a strict power upper bound.** Put $D=\max(1,\kappa^{-2})$. For some absolute $0<\gamma<1/2$ and all $T>0$,
$$
  c (1+T/D)^{-(1-\gamma)/2}\ \le\ \frac{W(T)}{T}
             \le\ C(1+T/D)^{-\gamma} .
$$
The [cubic primitive](power.md) progressively cancels products of a current with spin spectators. The [uniform estimates](uniform.md) track the range dependence, and the [extension to spin profiles](profiles.md) proves the lower inequality and controls all momenta. The upper estimate for the integrated current itself holds at every sharp time. The lower inequality concerns the running maximum.
3. **A superdiffusive lower bound holds for the signed moment.** In terms of $R(T)$,
$$
 R(T)\asymp W(T),\qquad R(T)\ge cT^{3/5},\qquad
 \limsup_{T\to\infty}\frac{\log R(T)}{\log T}\ge\frac{3-\sqrt3}{2}.
$$
In particular the time-averaged signed moment grows at least as $T^{6/5}$. The Abel current integral $\int_0^\infty e^{-t/T} C_\kappa(t)\,dt$ is at least $c T^{1/5}$, entirely from nonzero frequencies. See [the two-end estimate](lower.md). No convergence of the ordinary infinite-time Green–Kubo integral is assumed.
4. **A statement at sharp times.** For all sufficiently large $t$, $w(t)\ge c\sqrt t$. Outside a set of asymptotic density zero, $w(t)\ge t^{3/5}/\log t$ for large $t$. There is a [uniform small-value estimate on arbitrary time intervals](sharp.md).
5. **The time scale of the loss of ballistic memory is $D$.** For every fixed $0<\theta<1$ the first time that $C_\kappa(t)$ falls to $\theta C_\kappa(0)$ is bounded above and below by positive constants times $D$, uniformly in $\kappa$. The same holds for the first and last crossings by $M_2(t)/t^2$. Every fixed interior quantile of absolute current frequency is of order $1/D$. This permits late revivals of the instantaneous correlation. See [the threshold and spectral bounds](uniform.md).
6. **The initial loss has an explicit asymptotic.** For $\kappa\downarrow0$, $t>0$ and $\kappa^2t\to0$ we obtain $C_\kappa(0)-C_\kappa(t)\sim\kappa H(\kappa t)$ with [an explicit function](onset.md). We give its [closed form and a limiting spectrum for the current derivative](spectrum.md). In particular,
$$
     C_\kappa(0)-C_\kappa(t)\sim\frac{\pi}{24}\kappa^2t
          \quad\text{when}\quad\kappa^{-1}\ll t\ll\kappa^{-2}.
$$
Here and in [the spectral asymptotic](slope.md) the scale inequalities denote strict separation in ratio. The calculation uses [the microscopic velocity operator](velocity.md), [its exact law](law.md) and [the propagation of two spin factors](area.md). At $t\to\infty$ and $\kappa^2t\to0$, including the inverse-square chain itself, the normalized spin structure factor at momentum $p/t$ tends to $\operatorname{sinc}(\pi p/2)$ for each fixed $p$. The velocities are uniformly distributed between $-\pi/2$ and $\pi/2$. We also prove the [finite-ring longest-wavelength formula](longest.md), Eq. (81) of Bulchandani and Ha, and give [the first correction to the small-parameter spin profile](profile_response.md) in a nested limit. The latter does not assume existence of a full crossover profile.

7. **Low spectral weight can coexist with broad support.** At positive $\kappa$, writing $\varepsilon(q)=\sum_{r\ge1}h_r(1-\cos rq)$ with $h_r$ the exchange coefficient, the uniform current spectrum contains the interval $[-2\varepsilon(\pi),2\varepsilon(\pi)]$ in its support. Every fixed open subinterval separated from zero carries spin spectral mass of order $q^2$ as $q\to0$. We derive [a selection rule for a spectral gap](projection.md) from operator-norm locality and [test it against two-magnon scattering waves](bands.md). The proofs concern support, without a conclusion about absolute continuity.

## An endpoint result at arbitrary momentum

The auxiliary calculation gives a separate prediction for the periodic inverse-square chain in the thermodynamic limit. Take an infinite-temperature product state with up-spin probability $p$ and measure connected longitudinal correlations. At fixed $q\in[0,2\pi]$ and time $t$ in unit exchange,
$$
     C^{zz}(q,t)=p(1-p)\operatorname{sinc}\!\left(q(2\pi-q)t/4\right).
$$
This is a spin-density correlation, distinct from the current correlation $C_\kappa$. We use a rational deformation to show that every finite-ring frequency moment is polynomial in ring size and mode number with two degree bounds. Reflection determines the highest-degree term up to its coefficient. Only tree graphs contribute to that coefficient at fixed mode number. See [the moment reduction](moments.md), [the joint degree bounds](all_q.md) and [the tree calculation at every filling](filling.md). An [independent proof](residues.md) uses residues at the roots of unity. For the [transverse correlation](transverse.md) at $0<p<1$, evolving the raising spin and pairing against the lowering spin gives a spectral measure of mass $1-p$. With $U\sim\mathrm{Beta}(2p,2-2p)$ the normalized law is that of $q(2\pi-q)(2U-1)/4$. The bias affects the state only.

## What changes in the symmetry

At the inverse-square endpoint the level-one kernel in nearest-pair normalization is $1/r$. Its per-site norm is finite and the corresponding vector is the current. At every fixed positive $\kappa$ the kernel $\tanh\kappa\coth(\kappa r)$ retains a constant tail. The variance of its finite-interval sum is then of order the square of the length. The proof goes beyond this norm observation. It shows that conservation of its macroscopic ordered spin area forces two independent draws from the spin velocity distribution to coincide. The mean velocity is zero. Keeping the same charge on a shorter range supplies a current overlap and a small derivative, which force low-frequency spectral weight even though the atom has disappeared.

These statements explain a change through the spatial realization of the Yangian. The proofs do not calculate the dressed thermal scattering phase. A normalized packet governed by a single scale with a controlled spatial second moment and exponent $1/z$ must have $1/z\ge(3-\sqrt3)/2$. The estimates are consistent with $1/z=2/3$ and do not establish that value. They leave open possible differences between the core and tails of the spin correlation.

## Nearest-neighbor specialization

The fixed-parameter operator arguments also apply to isotropic spin-half nearest-neighbor exchange by putting $h_1=1$, $h_r=0$ for $r>1$, and replacing $\coth(\kappa r)$ by one for $r>0$. In the three-site cancellation (D11) all three coefficients are then zero. The two-site identity in the cubic calculation follows either directly with the sign kernel or by taking the limit in that algebraic identity for fixed integer arguments. Exponential localization is immediate for the interaction. This gives the same fixed-parameter moment inequalities in that special case. See [the prior work comparison](sources.md) for results on the nearest-neighbor model.
