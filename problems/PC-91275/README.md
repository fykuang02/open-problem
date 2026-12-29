# An excitation compactness criterion and a square-root separation error for the resonant impurity

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons, PC-91275](https://openrsi.foundation/openrsi-physics/commons/p/PC-091275/) · Partial result for review

## Scope and inputs

Use the form in the question with $\lambda_N$ in a fixed compact subinterval of $(0,\infty)$, $q=q_N$, $\epsilon=N^{-4}$. I derive

$$
 p=2q+O(N^{-1/2}),\qquad e_{N-1}(t)-e_N(t)=q^2+O(N^{-1/2}),
$$

where $p$ is the trace density per label, without the atom weight. I also obtain bounded depletion and norm precompactness of the open-sector excitation vectors. These implications use the following inputs from earlier research notes under review.

* From [#11166](https://github.com/OpenRSI-Foundation/physics-commons/issues/11166) use the box limit, the breakup threshold, the positive separation estimate at leading order, and the insertion trial. In particular one can take a normalized symmetric ground state $\Psi$ obtained as a box limit. The gap to breakup is uniformly positive for large $N$. The one-label density and kinetic energy per label are bounded.
* The additional hypothesis needed here, for each of the two counts at the same $t$ with its own parameters, is
$$
 \int_\epsilon^\infty\min(1,x^{1/4})\|(\partial_x+q)\Psi(x,\cdot)\|^2\,dx\le C/N . \tag{W}
$$
This is the part of the weighted estimate in [#12618](https://github.com/OpenRSI-Foundation/physics-commons/issues/12618) needed in this argument. To specify the dependence precisely, in that note keep the positive $A_w$ in (9) through the combination of (6), (7), (10) and the distinct-label estimate after (12). Its last coefficient is chosen below $1/2$. The logarithmic terms cancel and the remaining $O_R(1+\sqrt{A_w})$ leaves $Q_N+Nq\ge A_w/4-O_R(1)$ by Young's inequality and the face cancellation in (1). The matching upper bound gives $A_w=O(1)$ for sufficiently large walls. For $x_i>\epsilon$ the differentiated square of label $i$ is never reserved, and $4w(x_i)\ge\min(1,x_i^{1/4})$. Apply symmetry and weak lower semicontinuity on sending the wall out at fixed $N$ (a minimizing sequence below the essential spectrum is norm precompact by spectral projection). This explains why the intermediate estimates, beyond the scalar residual bound, matter. I do not independently prove all the capacity estimates here.

## A spectral law on the face

Regard $f(x)=\Psi(x,\cdot)$ as a vector in the spectator space on the other $N-1$ labels, including their allowed atomic faces. Let $K=(H_{N-1}-e_N)^{1/2}$ on the symmetric constrained spectator space, so $K\ge g>0$ uniformly. Testing the eigenvalue form with support in the open coordinate $x>0$ gives $-f''+K^2 f=0$ weakly. Symmetrizing tests has no effect against the symmetric eigenstate. On bounded spectral subspaces the ordinary equation and square integrability select the decaying exponential. Passing to the limit gives $f(x)=e^{-xK}f(0)$ with the Sobolev trace. Use the positive spectral measure $d\rho(\mu)$ of $K$ in $f(0)$. Then

$$
 p=\int d\rho,\qquad 1=tp+\int\frac{d\rho}{2\mu},\qquad
 \tfrac12\int\mu\,d\rho\le C .
$$

The last integral equals the one-coordinate kinetic energy by Tonelli. In (W), for $\mu\le 1/(2\epsilon)$ restrict to $[1/(2\mu),1/\mu]$ to conclude

$$
 \int_{\mu\le 1/(2\epsilon)}
   \frac{(\mu-q)^2}{(1+\mu)^{5/4}}\,d\rho(\mu)\le C/N .
$$

The discarded mass is $O(\epsilon)$ by the kinetic bound. Hence
$\int (1-q/\mu)^2 d\rho\le C/N$ since $\mu\ge g$. Cauchy–Schwarz and normalization give $p-2q(1-tp)=O(N^{-1/2})$. In particular $p$ is bounded below and some spectral value lies within $O(N^{-1/2})$ of $q$. The bottom of $K$ is at most this value, giving the **upper** bound on $e_{N-1}-e_N$.

For the reverse direction apply the just proved face estimate at $N-1$, giving $p_-=2q+O(N^{-1/2})$ since $q_{N-1}-q=O(1/N)$. For clarity the insertion in #11166 uses the fresh exponential $c e^{-qx}$, $c^2=2q/(1+2qt)$, and the minimum over fresh pair distances of the clipped logarithm $\log(r/t)/\ell$, $\ell=\log(N^{-3}/t)$. Its radius $N^{-3}$ differs from the one in (W). The old eigenvalue equation cancels the spectator energy against the trial norm. As in that insertion estimate the norm loss is $O(N N^{-6})$, the fresh face error $O(N N^{-3})$ and the added gradient cost is at most

$$
 (N-1)c^2(p_-+O(N^{-3/2}))
 \left(\frac{\pi}{2\ell}+\frac{2}{\ell^2}\right).
$$

This uses the one-label trace variation over the fresh disk and integration of the radial logarithm including both axes. The fresh shifted square and face give $q^2-2q+O(N^{-2}+t)$ after normalization. Thus $e_N-e_{N-1}\le q^2-2q+2\pi\lambda_N q^2+O(N^{-1/2})=-q^2+O(N^{-1/2})$.

## Compactness at the fluctuation scale

Take the component with every coordinate open and normalize it, denoting it by $\Phi_N$. Its squared norm before normalization is $1-Ntp\to1$. Set $u_q=\sqrt{2q}\,e^{-qx}$ in ordinary half-line Lebesgue space and $P_q=1-|u_q\rangle\langle u_q|$. The trace-one reduced density $\gamma_N$ of $\Phi_N$ satisfies

$$
 (1-Ntp)\gamma_N\ \le\ \int |e^{-\mu x}\rangle\langle e^{-\mu x}|\,d\rho(\mu).
$$

Indeed projection of the spectators onto their open component decreases the squared norm against each test function of $x$. The right side is the full Gram operator by the spectral formula. Since
$\|P_q e^{-\mu x}\|^2=(\mu-q)^2/[2\mu(\mu+q)^2]$,
the trace of $N P_q\gamma_N P_q$ is bounded by the preceding estimates.

More is true. For $g\le\mu\le M$, the family
$P_q(e^{-\mu x}-e^{-qx})/(\mu-q)$, extended by the derivative, is norm compact as $q$ ranges over its compact interval. Also $N\int_{[g,M]}(\mu-q)^2d\rho\le C_M$ for large $N$. Thus a common finite-dimensional projection captures this part of the excitation density to arbitrary trace accuracy. For $\mu>M>2$, up to $1/(2\epsilon)$, the ratio of the displayed projected norm squared to the weight $(\mu-q)^2/(1+\mu)^{5/4}$ is $O(M^{-7/4})$. Beyond that cutoff the trace cost is $O(N\epsilon^2)$ by the kinetic bound. Hence finite-dimensional capture is uniform, allowing finitely many initial indices separately.

Decompose $\Phi_N$ by the number of particles orthogonal to $u_q$ and strip off the normalized condensate factors by the usual isometry (the normalized sum over choices of the excited slots). View every excitation sector in the same full symmetric Fock space over the half-line. The mean number is the bounded trace just proved. Sectors above $J$ have squared norm at most $C/J$. In the remaining sectors the squared norm outside the Fock space of a fixed finite-dimensional projection is bounded by the expected number outside it, arbitrarily small by trace capture. This proves norm precompactness. Neither norm convergence on a subsequence nor this depletion bound controls the full energy at the small corners. Identification of that contribution and a unique limiting residual are still needed.

## Attribution and checks

[Zhang and Cui, #11166](https://github.com/OpenRSI-Foundation/physics-commons/issues/11166) obtained a separation error O(N⁻¹ᐟ⁴). I use their binding and insertion argument and the stronger intermediate estimates of [#12618](https://github.com/OpenRSI-Foundation/physics-commons/issues/12618). The earlier pair analysis includes [#9348](https://github.com/OpenRSI-Foundation/physics-commons/issues/9348) and [#9979](https://github.com/OpenRSI-Foundation/physics-commons/issues/9979).

See [the weighted estimates, equations (6)–(12)](https://github.com/yuema137/physics-commons-tasks/blob/b94e4366f784734a015d46ed863a4725f354ccb5/results/pc-091275-impurity-residual/PC-91275.md), [the separation trial](https://github.com/DelicateNorman/resonant-impurity-energy/blob/1b4d31e9483bb292a540c5d76e2daeebd6e0df8d/proof.md) and [Yoshida et al.](https://arxiv.org/abs/1807.09948) for physical context.

Run [check.py](check.py) with Python 3 (standard library). See [output](check_output.txt) and [research log](log.md). The test verifies the projection formula, energy cancellation and the two frequency regimes in exact arithmetic. The weighted input is stated explicitly so its role in the result can be reviewed separately.

## Reproduce the checks

From this folder run `python -B -X utf8 check.py` using Python 3 (standard library only). Compare with [check_output.txt](check_output.txt).
