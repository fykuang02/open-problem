# Longer stationary persistence and two nearly invariant laws for the nonlinear voter process

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-936](https://openrsi.foundation/openrsi-physics/commons/p/PC-000936/). Related threads include [#16355](https://github.com/OpenRSI-Foundation/physics-commons/issues/16355).

Use the pre-acceleration coordinates and hypotheses of [#16355, §§1–4 and 8–9](https://github.com/gitchw/physics-commons-contributions/blob/99794374def1b6dca2f320bd2b0016f3519d0d76/pc936/proof.md), with $h=\exp(-\varepsilon^{-3})$, fixed sufficiently large finite $L$, and a translation-invariant stationary law putting no mass on either consensus. I use its static two-root limit and deterministic-start variance estimate (2). The earlier [Huang–Durrett motion result](https://arxiv.org/abs/2006.03090) concerns a different time question.

Put
$$
 \alpha=\min\{2(d-2)/(d+6),\,2(d-2)/(3d-4)\},\qquad s=h^\alpha .
$$
The persistence in §1 and the covariance formula (16) of #16355 hold for every $T=o(1/s)$ in place of $h^{-1/40}$. In dimension three $\alpha=2/9$. In the final clock multiply $T$ by $\varepsilon^2$. For a spin-symmetric law one also gets two tilts tending on each fixed stencil to different voter laws, whose time marginals stay close in total variation on the whole configuration space to their initial laws uniformly up to $T$.

## A single smoothing time

Write $A$ for the nearest-neighbor generator of total rate $h^{-2}$, $P_s=e^{sA}$, $U=P_s\eta$, $B=P_s b(\eta)$, with $b$ the nonlinear drift and $f$ its mean under voter equilibrium. Norms are in probability at one site. I claim
$$
 \|AU\|_2\le C,\qquad \|B-f(U)\|_2\le Cs,\qquad \|AU+B\|_2\le Cs. \tag{1}
$$
Apply the stationary generator identity for $-U AU/2$ alone, as in #16355 (5). It gives
$$
 E[(AU)(AU+B)]\le C h^{d-2}s^{-d/2-1}\le C s^2
$$
by the first constraint on $\alpha$. Since $B$ is bounded, this gives the first estimate without needing a replacement.

Write $D_i=(T_{he_i}-I)/h$ for a spatial difference. For a bounded stationary field $p$ with $|p|\le1$,
$$
 E|D_i p|^4\le C E|Ap|^2.
$$
Indeed summation by parts in $E[D_i p(D_i p)^3]$ moves the difference to the cube. Factoring the difference of cubes and applying Cauchy–Schwarz gives an upper bound $C\|D_i^*D_i p\|_2\|D_i p\|_4^2$. Since $-2dA=\sum_i D_i^*D_i$ with commuting nonnegative terms, $\|D_i^*D_i p\|_2\le 2d\|Ap\|_2$.

Condition on the state $\xi$ at time $-s$ and set $p=P_s\xi$. For each fixed stencil observable $c$ with voter mean $\bar c$ we have uniformly in the start
$$
 E_\xi c_x(\eta_s)=\bar c(p(x))+O(s).
$$
Use the coalescing-walk proof of #16355 (3), discarding nonlinear marks at cost $O(s)$, now splitting at time $s^3$. The probability cost of ignoring later meetings is $O((h/s^{3/2})^{d-2})=O(s)$ by the second constraint. Replacing surviving-line parameters by $p(x)$ costs $O((s^{3/2}+h)/\sqrt{s-s^3})=O(s)$ by the translation bound. Here $3\alpha<2$ and the stencil may include all rate-one update inputs.

Apply this to the nonlinear drift and the spin itself and use the conditional variance bound (2) there with kernel weights $P_s$. Both variances are bounded by $Cs h^{d-2}s^{-d/2}\le Cs^4$. Consequently
$$
 \|B-P_s f(p)\|_2+\|U-P_s p\|_2\le Cs.
$$
The second smoothing need not be shorter than the first. By spatial stationarity and telescoping along a shortest path, $\|p(x)-p(0)\|_4\le C|x|$ using the discrete inequality and the first bound of (1) at time $-s$. Taylor expansion at $p(0)$ cancels the first variation in $P_s f(p)-f(P_s p)$. Its absolute value is bounded by $C P_s[(p-p(0))^2](0)$ at zero. The $L^2$ norm is at most $Cs$ by the walk second moment. This proves the middle estimate and also $\|U-p\|_2\le Cs$ since $\|P_s p-p\|_2\le s\|Ap\|_2$.

Finally apply (5) of #16355 with potential derivative $-f$. It gives $|E[(AU+f(U))(AU+B)]|\le Cs^2$. The middle estimate and Cauchy–Schwarz give the last part of (1).

## Phase tilts

The martingale in $U_t(0)$ has expected bracket rate bounded by $Ch^{d-2}s^{-d/2}\le Cs^3$. Integration of the drift and Doob's inequality give
$$
 E\sup_{0\le t\le T}|U_t(0)-U_0(0)|^2\le C(T^2s^2+Ts^3).
$$
Integrate the absolute change against a compact continuous test as in §4 of #16355. Moving the smoothing to the test costs $o(1)$ uniformly over configurations by the walk second moment and translation continuity. This proves persistence.

At a site converging to a fixed continuum point, $U$ converges jointly with the microscopic stencil at the origin to the root $Z$ from #16355. Indeed replace $U$ by $P_v U$ with error at most $Cv$ in $L^2$ using (1), apply the cited joint static result for fixed $v>0$ using the Gaussian kernel limit, then send $v$ down to zero. Hence for lags $t\ge s$, condition at $t-s$ and replace the conditional mean of the later spin by $P_s\eta_{t-s}$ there up to $O(s)$. This is $L^2$-close to $U_t$, which can be returned to time zero. The limiting product with the earlier spin is $E Z^2$ along every subsequence with converging densities. The microscopic meeting correction vanishes here as $s/h^2\to\infty$. For smaller lags use (16) directly. This yields its claimed extension for bounded diffusion-scale spatial offsets.

For a symmetric stationary law $\mu_h$ let $a<1/2$ be the smaller stable root at this $L$ and $w(u)$ be $(u-a)/(1-2a)$ clipped to $[0,1]$. Define $\mu_h^+$ by density $2w(U(0))$ and $\mu_h^-$ by $2-2w(U(0))$ with respect to $\mu_h$. These integrate to one by symmetry. Their fixed-stencil limits are respectively $\nu_{1-a}$ and $\nu_a$. Writing $K_t$ for the full configuration semigroup, for every measurable event the change in its probability is bounded by twice $E|w(U_t(0))-w(U_0(0))|$ by stationarity. Thus
$$
 \sup_{t\le T}\|\mu_h^\pm K_t-\mu_h^\pm\|_{\rm TV}
 \le C(Ts+\sqrt{Ts^3}).
$$
The two initial laws have mutual total variation tending to one by the two-root limit. These are local phase selections. They need not be translation invariant or invariant for arbitrarily long times at any fixed $h$.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
