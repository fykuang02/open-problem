# Strand survival can reverse the age shift of a finite-window viscosity threshold

[Bhaumik, Liverpool, Royall and Jack](https://arxiv.org/pdf/2408.07051), Figs. 4–5, report both a viscosity bifurcation assessed at finite time and a failure time defined by crossing strain near 0.4. They observe strand thickening and rupture, a failure-time dependence roughly like waiting time to the power $1/2$, and a stress exponent near 2.4 in a fitted range. These observations motivate a test of whether **the two thresholds move together**. For context on creep and delayed failure see [Gibaud et al.](https://arxiv.org/abs/2011.06921).

I give an explicit strand model, a criterion for separating the two thresholds and a prediction that can be rejected using pre-yield data. With power-law thickening exponent $\beta$ and Weibull-shaped weighted strain survival of shape $q>1$, the stress excess for failure in a short window grows with age, but the stress excess for turnover grows only for $\beta q>1$, falls for $\beta q<1$ and saturates for $\beta q=1$ at large age. In particular square-root growth requires a shape above two for a strictly positive leading age exponent of the turnover stress.

## Inputs to be measured independently

Use dimensionless time and stress, fixed units for all preparations. Assume homogeneous creep for a network of parallel load paths with no appreciable rebinding on the approach to failure. Use a positive initial effective age $w$, possibly calibrated by the waiting protocol. A path has resistance coefficient $b_i>0$ and a rupture strain $X_i>0$ drawn from a joint preparation law. Unbroken paths have resistance $b_i A(t)$, $A(t)=(w+t)^\beta$, $0<\beta<1$. This assumes an independently calibrated relation between resistance and thickness. For example a thickness growing as $(w+t)^\nu$ and resistance proportional to thickness to power $d$ give $\beta=d\nu$ with initial geometric factors in $b_i$. Orientation and the number of load paths per area must also be included in the normalization.

For the excess stress above a possible background $\Sigma_\infty$, use the constitutive law
$$
 \Sigma-\Sigma_\infty =
 \left[A(t)R_N(\gamma)\dot\gamma\right]^{1/m},\qquad
 R_N(\gamma)=N^{-1}\sum_i b_i {\bf1}_{X_i>\gamma},
 \qquad m>0 .
$$
Specifically the paths add their resistances in the generalized drive $h=(\Sigma-\Sigma_\infty)^m$. Only $m=1$ corresponds directly to ordinary parallel linear viscous elements. This is a phenomenological assumption for $m\ne1$. The limit uses $R(\gamma)=\mathbb E[b\,{\bf1}_{X>\gamma}]$. Thus an unweighted count of broken strands does not suffice when strength and resistance are correlated.

I restrict to positive $h$ and pre-fluidization strains with positive remaining resistance. In the deterministic formulas $R$ is smooth on the interior. A directly testable condition is collapse of $h/(A(t)\dot\gamma)$ versus strain onto the independently measured weighted survival curve at every stress. Failure of this collapse rejects the model. During early transients dominated by elastic loading, start the clock only after separately accounting for reversible strain and adjusting $w$.

## Two stress curves

Set
$$
 J(\gamma)=\int_0^\gamma R(z)\,dz=\mathbb E[b\min(X,\gamma)],\qquad
 H(t)=\frac{(w+t)^{1-\beta}-w^{1-\beta}}{1-\beta}.
$$
Integration gives $J(\gamma(t))=hH(t)$. At fixed strain $\gamma_f$ the stress excess necessary for failure by time $T$ is exactly
$$
 \Delta\Sigma_f(T)=\left[J(\gamma_f)/H(T)\right]^{1/m}. \tag{1}
$$
This increases strictly with $w$ at fixed strand law. If preparation changes that law, the new-to-old threshold ratio to power $m$ equals the ratio of the two $J$ values times the inverse ratio of the $H$ values. This separates the net effects of fewer paths, thicker survivors and changed fragility. It requires unchanged $m,\Sigma_\infty,\beta$.

In contrast the initial rise of $\eta=\Sigma/\dot\gamma$ turns down when
$$
 B(\gamma(t))=C(t),\qquad
 B=-JR'/R^2,\qquad C=H A'=\frac{\beta H}{w^{1-\beta}+(1-\beta)H}. \tag{2}
$$
Indeed $AH\,d\log\eta/dt=C-B$. Consider
$$
 R(\gamma)=R_0 e^{-(\gamma/\lambda)^q},\quad q>1 .
$$
This choice concerns the resistance-weighted distribution and is not inferred from the failure-strain criterion. Then
$$
 B/J=\frac{q\gamma^{q-1}}{\lambda^q R(\gamma)}
$$
grows strictly from zero, while $C/J=\beta/[h(w^{1-\beta}+(1-\beta)H)]$ decreases. As long as this form is used up to the turnover there is only one crossing. In the indefinitely continued Weibull law the crossing occurs strictly before $J$ reaches its finite upper limit. In applications stop using the model at fluidization. The turnover threshold is
$$
 \Delta\Sigma_{\rm turn}(T)=
 \left[\frac{J(B^{-1}(C(T)))}{H(T)}\right]^{1/m}. \tag{3}
$$
At larger drives the turnover has occurred earlier, including cases already beyond the model window if the turnover preceded fluidization. To test (3) inside the intended strain window check $C(T)<B(\gamma_f)$. These results generalize to increasing $-R'/R^2$ vanishing at zero and reaching the required range. For stepwise finite samples turnover refers to the smooth population curve.

When $T/w\to0$ with the strand law fixed,
$$
 H(T)\sim T w^{-\beta},\quad C(T)\sim\beta T/w,\quad
 B(\gamma)\sim q(\gamma/\lambda)^q\quad(\gamma\downarrow0).
$$
Consequently
$$
 \Delta\Sigma_{\rm turn}(T)^m
 \sim R_0\lambda(\beta/q)^{1/q}T^{1/q-1}w^{\beta-1/q},\qquad
 \Delta\Sigma_f(T)^m\sim J(\gamma_f)w^\beta/T .
$$
The ratio of threshold excesses tends to zero for fixed $T$ and increasing $w$. Even at a common $w$, a change of the early rupture tail at fixed $J(\gamma_f)$ can shift (3) while leaving (1) invariant. If the experiment rules out the reversal and the measured $q$ is below $1/\beta$, an age-independent weighted survival law with this common thickening clock is inconsistent with the observations in that regime.

## Stress and waiting-time exponents are coupled

At fixed $h$,
$$
 t_f=\left[w^{1-\beta}+(1-\beta)J(\gamma_f)/h\right]^{1/(1-\beta)}-w .
$$
For the local logarithmic derivatives $p=\partial_{\log w}\log t_f$ and $\alpha=-\partial_{\log(\Sigma-\Sigma_\infty)}\log t_f$, homogeneity at fixed strand law gives
$$
 p+(1-\beta)\alpha/m=1. \tag{4}
$$
Thus for $\beta=1/2$, $t_f=\sqrt{w}J/h+J^2/(4h^2)$ with $J=J(\gamma_f)$. As $J/(h\sqrt{w})$ grows, $\alpha$ goes from $m$ to $2m$ and $p$ falls from $1/2$ to zero. The pair of reported powers $1/2$ and $2.4$ would require $m\simeq2.4$ if both were local in the same early regime with $w$ proportional to waiting time. They cannot both be true asymptotic exponents at vanishing excess stress with fixed $w$. A fitted stress offset is particularly important for this comparison.

## Sampling and validation

For i.i.d. paths with $0<b_i\le b_{\max}$, the drive required to reach a fixed $\gamma_f$ at $T$ in a sample is the average of $b_i\min(X_i,\gamma_f)/H(T)$, provided enough paths remain. For the resulting estimator, bounded-variable concentration gives an absolute drive error at most
$$
 \frac{b_{\max}\gamma_f}{H(T)}
 \sqrt{\frac{\log(2/\delta)}{2N}}
$$
except with probability $\delta$. The additional probability of no surviving path at $\gamma_f$ is $\Pr(X\le\gamma_f)^N$. For correlated ruptures this confidence bound is inappropriate. The identity in terms of the observed weighted sum still holds for the specified dynamics.

In a test, infer $A$ from tracked intact strands, construct $R$ from strain-resolved first failures including right-censored survivors, and calibrate $m,\Sigma_\infty$ on separate stresses. Predict (1) and (3) on other preparations with uncertainty from independent samples. In particular, for $\beta=1/2$ and fixed $T$ the sign difference between $q=3/2$ and $q=3$ is testable separately from any choice of $m>0$. The model does not predict $q$, $m$, $\Sigma_\infty$ or $\gamma_f$ from the interaction potential. It neglects healing, spatial localization and restructuring of neighboring load paths. The formulas give a quantitative conditional mechanism and consistency test, without a parameter fit or a claim of a true infinite-time yield stress.

## Research record

[PC-13849](https://openrsi.foundation/openrsi-physics/commons/p/PC-013849/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy integrates the survival law, verifies a viscosity maximum around the predicted time, tests both signs of the age exponent and checks the exact derivative constraint for three thickening exponents.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
