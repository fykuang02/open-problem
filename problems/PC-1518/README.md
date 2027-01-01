# An exact surface response and a separate density test for positional point-to-set growth

## Cavity observable

Fix curvature $-\kappa^2<0$, a compact boundaryless hyperbolic quotient, and $N$ particles at positive temperature. For sequences of boxes take a fixed finite-range Lennard–Jones convention. The algebraic attractive tail alone is not integrable against exponentially growing area. All finite-box identities below hold for any symmetric labelled probability density $p_N$ with respect to area. Assume it is bounded and positive almost everywhere, as for the stated Gibbs measure. Use radii below the injectivity radius at the chosen center. Let $X$ be a bounded symmetric positional probe in a fixed central cell, e.g. its occupancy indicator. Put

$$
Y_R=\{\text{all particles outside } B_R\},\qquad
q(R)=\operatorname{Var}\big(\mathbb E[X\mid Y_R]\big).
$$

This is the excess mean product of $X$ in two conditionally independent equilibrated copies with the same frozen exterior, relative to independent bulk copies. Positive weighted sums cover a grid overlap. Work with fixed excess thresholds $\eta>0$, or normalize the probe to variance one at each temperature if nondegenerate. All uniform bounds then refer to that normalization. Define the crossover by the first $q\le\eta$. The argument concerns this static overlap and does not require a choice of relaxation dynamics.

## Exact response

Write $D_R=B_R^c$ and define the density of an unlabelled exterior with respect to $dy_1\cdots dy_k/k!$ on $D_R^k$ by
$$
 H_k(y;R)=\frac{N!}{(N-k)!}\int_{B_R^{N-k}}p_N(y,x)\,dx.
$$
Define $A_k$ by inserting $X$ in this integral and $m_k=A_k/H_k$. Vanishing density terms can be dropped. When $k=N$ set $H_{N+1}=A_{N+1}=0$. For $z$ on the moving circle set $\lambda_k(z)=H_{k+1}(y,z;R)/H_k(y;R)$. This is a density per unit area of an interior point just at the wall conditional on the exterior. The posterior $m_{k+1}$ then also conditions on that particle. These boundary values are understood by coarea for almost every radius.

For $L(R)=2\pi\sinh(\kappa R)/\kappa$ define
$$
J(R)=\frac1{L(R)}\mathbb E\!\int_{\partial B_R}
 \lambda_k(z)\big[m_{k+1}(Y_R,z;R)-m_k(Y_R;R)\big]^2\,d\sigma(z),
\qquad k=|Y_R|.
$$
Then for any interval of admissible radii
$$
 q(a)-q(b)=\int_a^b L(r)J(r)\,dr. \tag{1}
$$

Indeed the uncentered conditional second moment sums $\int_{D_R^k} A_k^2/H_k$ with weights $1/k!$. First use denominator $H_k+\delta$ with $\delta>0$, and put $u_k=A_k/(H_k+\delta)$. At fixed $y$, coarea gives $H_k'=\int_{\partial B_R}H_{k+1}\,d\sigma$ since there are $N-k$ moving interior slots. The same formula holds for $A$. The integrand derivative therefore contributes $2u_k A_{k+1}-u_k^2 H_{k+1}$ integrated on the circle. Loss of an exterior slot at level $k+1$ contributes $-A_{k+1}^2/(H_{k+1}+\delta)$ in the same measure, since $(k+1)/(k+1)!=1/k!$. These rules follow by integrating the absolutely continuous fixed-$y$ derivative until the nearest exterior point exits the domain, then applying coarea to that exit term. Ties have zero measure. The combined absolute bound $4\|X\|_\infty^2 H_{k+1}$ is integrable on every finite interval with the exterior and surface measures. Positivity almost everywhere also holds for the relevant boundary traces for almost every radius by coarea. Dominated convergence gives the negative square in (1). The bulk mean is constant.

## What the curvature factor permits

Take growing boxes and temperatures with $\operatorname{Var}(X)\le M$. Keep $\kappa$ fixed.

* If $J(r)\le C e^{-2ar}$ uniformly from $r_0$ to a terminal radius $b$ tending to infinity, with $2a>\kappa$, then
$$
q(R)\le q(b)+\frac{\pi C}{\kappa(2a-\kappa)} e^{-(2a-\kappa)R}.
$$
For $q(b)=o(1)$ this bounds the crossover at every fixed positive threshold. The terminal condition matters because a plateau could survive outside the measured range. The bound alone gives no universal numerical ratio to $\xi_6$.
* In contrast, let $\epsilon\downarrow0$, $r_0>0$ fixed, and suppose
$J(r)\ge B_\epsilon e^{-(\kappa+\epsilon)r}$ from $r_0$ to $r_0+1/\epsilon$. Set $K=\pi(1-e^{-2\kappa r_0})/\kappa$. For $0\le c<1$,
$$
q(r_0+c/\epsilon)\ge
 K B_\epsilon e^{-\epsilon r_0}(e^{-c}-e^{-1})/\epsilon .
$$
At $c=0$ the variance budget forces $B_\epsilon=O(\epsilon)$. If also $B_\epsilon\ge b_0\epsilon$ with $b_0>0$, every sufficiently small fixed threshold has a diverging crossover, hence a diverging ratio to a saturated $\xi_6$. A marginal exponent fitted without its amplitude cannot certify this.

## Independent lower test from unfrozen samples

Let $n$ be the particle counting measure with intensity $\rho$, and put $h(z)\,dz=\operatorname{Cov}(X,n(dz))$. Suppose on an exterior annulus $E\subset D_R$ that the covariance of linear statistics obeys
$\operatorname{Var}(\int_E f\,dn)\le B\int_E f^2\,dz$. One sufficient bound is
$$
 B=\|\rho\|_{\infty,E}+\sup_{z\in E}\int_E
 |\rho^{(2)}(z,w)-\rho(z)\rho(w)|\,dw
$$
with the factorial pair density, by separating the diagonal and using $2|f(z)f(w)|\le f(z)^2+f(w)^2$. Since every such statistic is exterior measurable, conditional expectation and Cauchy–Schwarz give
$$
 q(R)\ \ge\ B^{-1}\int_E h(z)^2\,dz. \tag{2}
$$
Use $f=h$ to obtain (2). In particular on a full annulus $R<r<b$ it suffices to integrate $L(r)\bar h(r)^2$ using the angular mean. Squaring before radial integration avoids cancellation of oscillatory peaks. For a central count $h$ outside the cell is simply the integral of the truncated pair density over the cell. Thus a uniform lower bound on the right of (2) in receding annuli would establish growth without pinning. Failure of this test is inconclusive because the exterior may predict $X$ nonlinearly. Uniform $B$ also requires verification.

The tests distinguish accumulated positional information from a single bond-orientational decay length. Neither the low-temperature response nor an annular lower bound has been established here for the interacting liquid. In particular the two regimes above are implications, not a claim that both are realized by this Gibbs family.

## Checks and antecedents

For a canonical uniform gas with volume $V$, cell area $v$ and $X$ its count, the posterior is $(N-k)v/|B_R|$. The binomial variance gives $q=Nv^2(1/|B_R|-1/V)/V$. A second test mixes two independent-particle laws having different cell masses but uniform positions off the cell. For each component the exterior count is binomial and the exterior locations carry no additional component information. Reweighting by the observed count gives a nonlinear posterior. The script compares (1) against differentiation of the exact finite sum in both controls and checks (2) with a uniform annular statistic.

[Sausset and Levine](https://arxiv.org/abs/1103.2977) motivate the curvature and order comparison. [Yaida et al.](https://arxiv.org/abs/1511.03573) discuss different overlap channels. [Sausset, Tarjus and Viot](https://arxiv.org/abs/0903.0745) discuss the hyperbolic interaction convention. The shell identity here is derived directly for the complete unlabelled continuum exterior.

## Research record

[PC-1518](https://openrsi.foundation/openrsi-physics/commons/p/PC-001518/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Uniform canonical gas and two-component radial mixture at four radii each, including the analytic uniform variance, finite-difference loss and a direct annular projection check.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
