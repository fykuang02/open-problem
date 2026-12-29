# Velocity weakening at a fixed yield threshold from a rate-independent residual stress

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-10449](https://openrsi.foundation/openrsi-physics/commons/p/PC-010449/).

## A reset with no rate input

In dimensionless units the scalar stress has drift $v>0$ and variance rate $2D$. It yields at unit rate when $|x|>1$. At a yield with stress $Y$, put $\delta=|Y|-1$ and reset to

$$
 Z={\rm sign}(Y)\,r\exp(-3c\delta-b\delta^2),
 \qquad r=1/3,\quad b,c\ge0 .
$$

This always releases stress, without changing its sign. Larger overshoots can unload more thoroughly. Use only self-generated diffusion $D=\alpha\Gamma$ with $\Gamma$ the stationary yield frequency and

$$
 a_0=2/9,\qquad \alpha=a_0(1-r)\tanh(3).
$$

Along a local low-rate branch the stress strengthens for $c<c_*$ and weakens for $c>c_*$, with $4.485<c_*<4.486$ defined exactly below. At $c=c_*$ even $b=0$ gives a **finite negative** initial slope.

## Event closure with correlated resets

At fixed $D,v>0$ the process has a unique stationary law. For example, post-event states belong to a compact interval. Inter-event times have uniformly geometric tails by requiring a sufficiently large Brownian excursion outward followed by a clock ring, with no earlier rings on that trial. The embedded kernel minorizes a nonzero common measure by using the first clock ring at a time in $[1,2]$ with the pre-event position in $[2,3]$ and pushing its uniformly positive density through the reset. The event-chain stationary law and normalized mean cycle occupation then give the stationary process. Independence of consecutive event stresses is unnecessary.

Put $s=\sqrt D$, $a=D/v$. In the exterior the density solves $Dp''-vp'-p=0$. Since the hazard is constant there the event sign is positive with some probability $p_+$ and, conditional on sign $j=\pm1$,

$$
 Y=j(1+\ell_j U),\qquad
 \ell_j=s\sqrt{1+s^2/(4a^2)}+j s^2/(2a),\qquad U\sim{\rm Exp}(1).
$$

Stationarity applied to $\exp(-x/a)$, $x$ and $x^2$ yields

$$
 E(e^{-Y/a}-e^{-Z/a})=0,\qquad
 a E(Y-Z)=\alpha,\qquad
 \bar x=a\left(\frac{E(Y^2-Z^2)}{2\alpha}-1\right).
$$

The negative tail has scale $\ell_-<a$, justifying the tests by truncation. The first equality fixes $p_+$ uniquely by opposite signs. The second is equivalent to the closure since $\Gamma E(Y-Z)=v$. These equations never replace the random signed residual by an independent draw.

## First-order criterion

All event formulae have smooth extensions around $s=0$ near $a_0$. For negative small $s$ the integrands and their derivatives are dominated after the exponential weight by a polynomial times $e^{-U/2}$, using $b>0$ for boundedness of the quadratic-exponential residual. For $b=0,c>0$ restrict to the right side, where the residual is bounded and all right derivatives exist by the same domination. One can use a finite-order smooth extension of the averaged functions there.

To first order replace the two magnitudes by $H=1+s$ and $R=r-cs$, since $EU=1$. At deterministic magnitudes the exponential identity gives the sign mean $\tanh((H+R)/(2a))$ by subtraction of the two hyperbolic cosines. Thus define

$$
 a(H,R)(H-R)\tanh((H+R)/(2a(H,R)))=\alpha,\quad
 S(H,R)=a(H,R)\left(\frac{H^2-R^2}{2\alpha}-1\right).
$$

At $(1,r)$ the derivative of the closure in $a$ is $\alpha(1-w)/a_0>0$ with $w=6/\sinh 6$. This proves local solvability of the exact closure as well. Write $S_0=S(1,r)$, $d=1-r$, $g=1+r$. Differentiating gives

$$
 S_H=\frac{a_0}{\alpha}-S_0\frac{1/d+w/g}{1-w},\qquad
 S_R=-\frac{a_0 r}{\alpha}+S_0\frac{1/d-w/g}{1-w}.
$$

They are about $0.80493$ and $0.17945$, both positive. The crossover is $c_*=S_H/S_R$. The stress is $S_0+(S_H-cS_R)s+O(s^2)$ and $v=s^2/a(s)$, proving the sign claims including divergence of the derivative off the crossover.

## Finite derivative

At $c_*$ write the second-order stress coefficient in $s$ as $K(b)$. The $b$ term in the residual changes its magnitude by $-rb s^2 U^2$ through second order. After averaging, every smooth event moment is affected exactly as by changing $R$ by $-2rb s^2$, including the moment that determines the event sign. Implicit differentiation then gives

$$
 \bar x'(0+)=a_0[K(0)-2rb S_R].
$$

The script gives $-17<K(0)<-15$, so the initial derivative is finite and negative for every $b\ge0$. It checks the baseline and the $b=10000$ curvature change by truncated power series. For averages exact through order two, the rule $U=0,2$ with equal probabilities matches both required moments. At each order the new coefficient of $a(s)$ is determined by dividing the negative closure residual by $\alpha(1-w)/a_0$. This avoids finite differences at a singular parameter.

## Earlier results and references

Qingyun Qian [#6630](https://github.com/OpenRSI-Foundation/physics-commons/issues/6630) derived an event-moment closure with reset to zero and an activity-dependent threshold. I adapt the event calculation to a fixed threshold and correlated post-event stresses with an overshoot-dependent partial release.

[Wortel, Dauchot and van Hecke](https://arxiv.org/abs/1603.04828) pose the rheology question. See also [granular friction](https://arxiv.org/abs/1704.00740) and [nonmonotonic flow curves](https://arxiv.org/abs/2407.15436).

## Scope and reproduction

The branch is local and stationary. I do not claim its dynamical selection, a universal friction law, or microscopic verification of this residual-stress mechanism in grains. Second-order Taylor arithmetic with interval coefficients tests the finite slope and its sign. The reset law is a constitutive assumption. From this directory run `python -B -X utf8 check.py` using Python 3 with mpmath and compare with [check_output.txt](check_output.txt).
