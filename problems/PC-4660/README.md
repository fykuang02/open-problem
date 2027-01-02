# Equal mean creep from residual release and evolving local stability

## Observation and model

Chaudhuri, Berthier and Ozawa, Fig. 1(a,b) and the accompanying discussion, report reference exponents $0.62$ and $1.25$ for poorly and modestly annealed states. In particular $\sigma=0.18$ can arrest in the latter and flow in the former. The paper stresses finite-sample ambiguity near threshold. Popović et al. model flow via a transient yield stress. I study a different, conditional event model. The two power laws of a near-critical branching response are familiar from Helmstetter and Sornette. My focus is a nonstationary identification problem specific to the two proposed sources of creep.

Fix stress $\sigma$ and preparation $p$. Count forward slips $Y_t$ in microscopic time bins after loading, with equal strain per slip and elastic control transients removed. Times here are nonnegative integers. Suppose $Y_0$ has mean $B>0$ and finite positive variance. Given all earlier bins let

$$
 Y_t\sim {\rm Poisson}\left(b_t+a_t\sum_{\ell=1}^t f_\ell Y_{t-\ell}\right),
 \qquad t\ge 1 .
$$

The schedules are deterministic within a matched ensemble. The source $b_t\ge0$ counts independently triggered slips from residual stress release. The susceptibility $a_t$ is evaluated at **arrival** of a kick. An event sends a Poisson mean $z$ of positive kicks of strength $d$, with delay law $f$. Each sees a fresh random local gap above the applied stress, with success probability $\Pr(0<S_t-\sigma\le d)$, where all sampled sites have threshold $S_t>\sigma$. Independent thinning gives $a_t=z\Pr(0<S_t-\sigma\le d)$. Background attempts with the same strength and Poisson mean $z r_t$ would give $b_t=a_t r_t$. This is an annealed sampling assumption for positive triggering, with no spatial inhibition, correlated backstress or saturation. The randomness may be sampled before the drive and does not require a thermal activation rate.

## A stress and preparation dependent switch

Assume the initial susceptibility $u$ falls to $a$ at bin $T$, with $0<a<u\le1$. A concrete realization uses $z\ge1$ and three populations. A fraction $a/z$ always accepts a kick in the stress interval tested. A fraction $(u-a)/z$ has strength

$$
 S(t)=S_\infty-(S_\infty-S_0)(1+t/t_p)^{-\rho},\qquad
 \rho,t_p>0,\quad \sigma<S_0<\sigma+d<S_\infty.
$$

All others stay out of reach. For the discrete convention above the first bin with $S(t)>\sigma+d$ is

$$
 T=1+\left\lfloor t_p
 \left[\left(\frac{S_\infty-S_0}{S_\infty-\sigma-d}\right)^{1/\rho}-1\right]\right\rfloor .
$$

This gives explicit stress sensitivity, including divergence at loss of the switch from below. Raising the whole strength curve by a constant advances the cutoff at the same stress within the stated interval. Changing $t_p$ rescales its continuous time. These preparation parameters and the susceptible fractions must be measured separately. Loss of the switch need not imply steady flow, especially if $u<1$.

Take a Sibuya delay distribution with exponent $0<\beta<1$,

$$
 F(s)=\sum_{\ell\ge1}f_\ell s^\ell=1-(1-s)^\beta,\qquad
 f_1=\beta,\qquad f_{\ell+1}=f_\ell(\ell-\beta)/(\ell+1).
$$

It represents a broad range of mechanical delays. It is also a mixture of geometric delays. Draw a per-bin completion probability $p'$ from the beta law with parameters $\beta,1-\beta$ and integrate $p'(1-p')^{\ell-1}$. Its beta integral gives the recurrence. No microscopic derivation of this distribution in a glass is assumed.

## Two distinct histories have precisely the same rate

Let $U_v(t)$ be the coefficients of

$$
 \mathcal U_v(s)=\frac{1}{1-v F(s)}=\frac{1}{1-v+v(1-s)^\beta}.
$$

Write $m_t=E Y_t$. History A has only the loading pulse and switches $u\to a$ at $T$. History R keeps susceptibility $a$ throughout and releases an independent finite reservoir with

$$
 b_t=(1-a/u) B U_u(t)\,\mathbf 1_{1\le t<T}.
$$

These are admissible nonnegative intensities. They could be implemented by a Poisson number of initial residual sources with independent release times distributed proportionally to this finite sequence. The model postulates the release profile and its cutoff, so matching it to history A is an identifiability example, not a prediction of the profile from glass dynamics.

Before $T$, history A has $m_t=B U_u(t)$ by convolution, hence $(f*m)_t=m_t/u$ for $1\le t<T$. Replacing $u$ by $a$ leaves exactly the stated deficit. After $T$ the recursions coincide. Consequently the means agree at **every bin**, including the cutoff and the whole tail. They have generating function

$$
 M(s)=B\,\mathcal U_a(s)
 \left[1+(1-a/u)\sum_{j=1}^{T-1}U_u(j)s^j\right].
$$

The total expected count $M(1)$ is finite, hence the final slip time is finite almost surely. A single trajectory can stop altogether while the ensemble keeps a power-law tail.

## Rates, crossover and a one-sided exclusion test

For $v=1$ the binomial expansion gives $U_1(t)=\Gamma(t+\beta)/[\Gamma(\beta)\Gamma(t+1)]$. For fixed $0<v<1$,

$$
 U_v(t)\sim \frac{v\beta}{(1-v)^2\Gamma(1-\beta)}t^{-1-\beta}.
$$

One proof deforms the coefficient contour to the cut $s=1+x$. The principal branch has no pole off the cut since $\arg(1-s)^\beta$ lies strictly between $-\pi$ and $\pi$. The large circle vanishes by decay, and the upper lip gives

$$
 U_v(t)=\frac{\sin(\pi\beta)}{\pi}
 \int_0^\infty
 \frac{v x^\beta (1+x)^{-t-1}}
 {|1-v+v x^\beta e^{i\pi\beta}|^2}\,dx .
$$

The squared denominator is bounded below by $\cos^2(\pi\beta/2)(1-v+v x^\beta)^2$. Scaling $x=y/t$ and using $(1+y/t)^{-t-1}\le(1+y/3)^{-3}$ for $t\ge3$ proves the equivalent by dominated convergence and the gamma reflection identity. Thus at fixed $T$ the late rate satisfies

$$
 m_t\sim M(1)\,\frac{a\beta}{(1-a)\Gamma(1-\beta)}t^{-1-\beta}.
$$

This predicts the amplitude per unit total plastic strain. The ratio to the continuation of the early critical law is especially informative when $u=1$. For $t=T+l$,

$$
 \frac{m_{T+l}}B=U_1(T+l)-(1-a)\sum_{r=0}^{l} U_a(r)U_1(T+l-r).
$$

This follows by writing the switched equation as the critical solution minus the missing forcing propagated by $\mathcal U_a$. At the switch the ratio $m_T/[BU_1(T)]$ is $a$. For fixed $a$, $1\ll l\ll T$, the ratio obeys

$$
 \frac{m_{T+l}}{B U_1(T+l)}
 \sim \frac{a}{(1-a)\Gamma(1-\beta)}l^{-\beta}.
$$

Indeed replacing the ratio of the two critical coefficients in the sum by one costs $O(\sum_{r\le l} r U_a(r)/T)=O(l^{1-\beta}/T)$ by their gamma recurrence. The remainder is $(1-a)\sum_{r>l} U_a(r)$, giving the claim. The time since cutoff and time since loading enter differently.

A fixed $u<1$ can instead produce an early exponent $1+\beta$ for $1\ll t<T$ beyond its initial transient. A fixed drop to $a$ then lowers the amplitude but **cannot** permanently steepen that power. For a mechanism with sustained steepening, let the remaining susceptible fraction decay after $T$ so that $a_t=a(T/t)^\delta$, $\delta>0$, and keep history A free of late sources. Then

$$
 m_t\sim a(T/t)^\delta M(1) f_t,\qquad
 f_t\sim \frac{\beta}{\Gamma(1-\beta)}t^{-1-\beta},
$$

where $M(1)$ now denotes the new total. To prove it, the fixed-drop process dominates by positivity and gives $m_t=O(t^{-1-\beta})$. Its convolved input also dominates, so the decaying susceptibility improves the bound to $O(t^{-1-\beta-\delta})$. In $\sum_{j<t}m_j f_{t-j}/f_t$, the terms $j\le t/2$ converge in sum to $M(1)$ by bounded ratios and summability, while the rest are $O(t^{-\delta})$. This proves the equivalent. By contrast any susceptibility bounded below by $a_{\min}>0$ gives $m_t\ge B a_{\min}f_t$ even with arbitrary nonnegative residual sources. Faster asymptotic decay would reject residual depletion alone **if** the long delay distribution is measured independently and does not itself change.

## A single-column fluctuation test

For a calibrated $f$, set $C_t={\rm Cov}(Y_t,Y_0)$, so $C_0>0$. Conditional expectation yields

$$
 a_t=\frac{C_t}{\sum_{\ell=1}^t f_\ell C_{t-\ell}},\qquad
 b_t=m_t-a_t\sum_{\ell=1}^t f_\ell m_{t-\ell}.
$$

The denominator is positive by $f_t C_0>0$ and induction. Only one covariance column is needed, without stationarity. For $1\le t<T$, A has $C_t/C_0=U_u(t)$, while R has $U_a(t)$, strictly smaller since the renewal series has positive coefficients. If the initial pulse is controlled, varying its size in two matched ensembles while leaving residual sources unchanged gives the same recursion for the difference in means. Bacry and Muzy give related identification results from second-order information for Hawkes processes. Here the arrival-time factorization with a known delay law is essential to the simple transient inversion.

On matched preparations one can check the inferred $a_t$ against the threshold histogram, $b_t/a_t$ against an independent residual kick count, and the remaining event covariances against the same recursion. Negative inferred sources outside sampling uncertainty, variable slip sizes correlated with age, or sample-to-sample correlations between the initial pulse and residual schedule can invalidate the test. Conditioning retrospectively on arrest can also bias the conditional means. A forward subthreshold ensemble or a matched pulse experiment is preferable.

## Comparison and limits

The reported $0.62$ is consistent with the critical early branch at $\beta=0.38$, predicting a late $1.38$ at a fixed switch. The modestly annealed $1.25$ excludes the same critical early mechanism in its asymptotic regime. An initially subcritical branch at $\beta=0.25$ could generate it, but requires extra suppression for a permanently steeper tail. These are exponent consistency tests using Fig. 1, not fitted delay laws. A change in $\beta$ is a further testable hypothesis. The published mean curves alone do not provide the matched event statistics used above. I cannot assign the cause in those samples or locate a flowing threshold from this model.

## Research record

[PC-4660](https://openrsi.foundation/openrsi-physics/commons/p/PC-004660/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. Checks both scenarios against triangular covariance solves and 40,000 synthetic trajectories per setting. Tests the cut integral against recurrence and the decreasing susceptibility asymptotic against a finite sequence.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
