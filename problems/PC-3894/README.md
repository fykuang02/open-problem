# PC-3894 · A zero-mode-independent test for the range of total overlap fluctuations in two dimensions

## Observable on the prescribed line

[Guiselin, Berthier and Tarjus](https://arxiv.org/pdf/2105.08946) measure total fluctuations along a peak line. The fate of the *spatial* range at low temperature requires additional information. See also the [later equilibrium study](https://arxiv.org/abs/2507.03590). I give a structure-factor test with a precise finite-size correction. In two dimensions even a spatially uniform covariance offset of order inverse volume can produce a spurious low-temperature divergence of the uncorrected test.

Use the specified $T_0=0.03$ and total susceptibility peak, taking size to infinity at fixed mobile $T$ first. Choose a fixed physical cell size as length unit and divide a square periodic sample into $V=L^2$ cells with $L\ge3$. For the model's overlap $Q=N^{-1}\sum_{ij}w_{ij}$, where $w_{ij}$ is the mobile/reference matching weight, define

$$
q_x=(V/N)\sum_{i\text{ mobile in }x,j} w_{ij},
\qquad C_L(r)=V^{-1}\sum_x E[(q_x-EQ)(q_{x+r}-EQ)].
$$

Here $E$ includes both the thermal and reference distributions. Subtracting a separate conditional mean for each reference would lose part of the requested fluctuations. With $\widehat C_L(k)=S(k)$ the unnormalized Fourier transform, $S(k)=V^{-1}E|\sum_x(q_x-EQ)e^{-ikx}|^2$, hence $S(0)=V\operatorname{Var}Q$. Keep this physical zero mode when finding the peak.

For a locally limiting covariance $C$ I use the sign-insensitive range

$$
\ell^2=\frac{\sum_r |r|^2 |C(r)|^2}{\sum_r |C(r)|^2}.
$$

Assume a finite positive denominator and allow an infinite numerator. This convention avoids cancellations. It tracks a one-scale decay length $\lambda\to\infty$ when $C_T(r)=A_T f(r/\lambda)$ with a fixed nonzero continuous exponentially decaying profile. Indeed the ratio $\ell^2/\lambda^2$ tends by Riemann sums to $\int |x|^2 f^2/\int f^2$ for real $f$. If short-range fluctuations dominate and the long tail has vanishing residue, other length conventions can differ.

## A two-dimensional obstruction and correction

Put $p=2\pi/L$. Use all nearest-neighbor differences on the reciprocal grid, each edge once, and define

$$
D(S)=\frac1{Vp^2}\sum_k\sum_{j=1}^2|S(k+p e_j)-S(k)|^2,
$$

where the sum runs over every $k$ and both directions $j$. Set $a$ equal to the mean of the four neighbors of zero and replace only $S(0)$ by $a$, giving $S_c$. Write $C_c$ for its inverse transform and $B_c=V^{-1}\sum_k |S_c(k)|^2$. Then

$$
D(S)=D(S_c)+\frac{|S(0)-a|^2}{\pi^2},
\qquad
\frac{4}{\pi^2}\frac{\sum |r|^2|C_c|^2}{\sum |C_c|^2}
\le \frac{D(S_c)}{B_c}
\le \frac{\sum |r|^2|C_c|^2}{\sum |C_c|^2}.
$$

The ratios require $B_c>0$. The first identity follows by completing the square on four edges, since $Vp^2=4\pi^2$. In particular this replacement minimizes the numerator over all zero-mode assignments. Parseval gives $B_c=\sum |C_c|^2$ and

$$
D(S_c)=\sum_r d_L(r)^2 |C_c(r)|^2,\quad
d_L(r)^2=\sum_{j=1}^2 [2\sin(pr_j/2)/p]^2.
$$

The bounds follow from the sine chord inequalities in minimum-image coordinates. These identities need no sign hypothesis on $C_L$. Adding any constant to $C_L$ changes just $S(0)$, so the corrected diagnostic is exactly invariant.

For example $C_L(r)=1_{r=0}+b(T)/V$ is positive definite for $b\ge0$, realized by independent unit noises plus a common independent fluctuation. At each positive $T$ the limiting covariance is supported at the origin. The uncorrected $D$ equals $b(T)^2/\pi^2$ exactly and its uncorrected denominator tends to 1. Choosing $b(T)=1/T$ thus simulates divergent range. The corrected result is zero for every size. This illustrates a possible systematic error without asserting this offset occurs in the liquid.

## What convergence suffices

For fixed $T$, allow an arbitrary spatial constant $u_L$. Suppose $F_L=C_L-u_L$, extended by zero outside the centered square, converges to $C$ in ordinary $\ell^2$. Then

$$
B_c\to\sum|C|^2,\qquad
\liminf_L D(S_c)\ge\sum |r|^2|C|^2 .
$$

In fact the replacement applied to $\widehat F_L$ is the same as that applied to $S$. The change of the central Fourier coefficient is

$$
\delta_L=\sum_r F_L(r)g_L(r),\qquad
g_L(r)=\tfrac12(\cos pr_1+\cos pr_2)-1.
$$

Since $\|g_L\|_2\le 2L$, finite-support approximation to $C$ followed by ordinary norm convergence gives $\delta_L/L\to0$. Thus the change of inverse transform has norm $|\delta_L|/L=o(1)$. The liminf follows by restricting the nonnegative chord sum to any finite set, then exhausting the lattice. This already detects an infinite second moment at fixed $T$.

If $F_L\to C$ in the stronger norm squared $\sum(1+|r|^2)|F_L-C|^2$, then

$$
D(S_c)/B_c\longrightarrow\ell^2 .
$$

Indeed the uncorrected chord sum for $F_L$ converges to the numerator by weighted convergence and $d_L\le |r|$. Also $|g_L(r)|\le c |r|^2/L^2$ implies $\sum g_L^2/(1+|r|^2)=O(1)$ in dimension two. Now finite-support approximation in the weighted norm gives $\delta_L=o(1)$, so the subtracted square tends to zero. No uniformity in temperature is required for these iterated limits. Ordinary convergence alone cannot justify the upper bound on the limiting range inferred from a finite window.

## A local reconstruction with weaker hypotheses

There is also a real-space version which needs **only convergence at fixed separations** up to an unknown additive constant. It avoids requiring a bound on system-size correlations. Assume for each fixed lattice vector $r$ that
$$
 C_L(r)-u_L\longrightarrow C(r),\qquad 0<\|C\|_2<\infty ,
$$
with one and the same $u_L$ for all $r$. Even convergence of differences suffices when the limiting differences have a square-summable representative. Such a representative is unique because a nonzero constant on the infinite lattice is not square summable.

For integer $R\ge 2$ take $B_R=\{\|r\|_\infty\le R\}$ and the remote square annulus $A_R=\{R^2\le\|r\|_\infty\le 2R^2\}$. Use $L>4R^2$. From the finite covariance subtract its average on $A_R$, denoting the differences by $F_{L,R}$. Define $H_{L,R}$ as the RMS radius with weights $|F_{L,R}|^2$ restricted to $B_R$, setting it to zero for a zero denominator. Then
$$
 \lim_{R\to\infty}\lim_{L\to\infty}H_{L,R}=\ell
$$
in the extended nonnegative reals, ignoring any initial radii for which the inner limit fails. In particular this gives an equivalent low-temperature divergence test with the order $L$, then $R$, then $T\downarrow0$. No assertion is made about interchanging these limits.

For each fixed $R$, the differences converge to $C(r)-a_R$ with $a_R$ the annulus average of $C$. By Cauchy–Schwarz,
$$
 |a_R|\le |A_R|^{-1/2}\|C\,1_{A_R}\|_2=o(R^{-2}).
$$
Consequently the subtraction on $B_R$ changes the ordinary norm by at most $O(R)|a_R|$ and the norm after multiplication by $|r|$ by at most $O(R^2)|a_R|$. Both vanish. The denominator therefore has a strictly positive inner limit for all sufficiently large $R$. The unsubtracted weighted norm increases to the full one, possibly infinite. This proves the assertion. A fixed-multiple annulus would not give this weighted error estimate from ordinary square summability alone.

The test does not require measuring a tiny difference of two global susceptibilities. For a single sample form the spatial mean $X_r$ of $q_x q_{x+r}$ minus the same quantity averaged over separations in $A_R$. Its expectation is exactly $F_{L,R}(r)$, since all mean-subtraction terms are independent of separation after averaging over $x$. If $0\le q_x\le Q_{\max}$, then $|X_r|\le Q_{\max}^2$. A finite bound exists at each finite size for bounded matching weights. For $m$ independent samples including independent references at the prescribed common field, Hoeffding and a union bound give
$$
 \max_{r\in B_R}|\bar X_r-F_{L,R}(r)|\le
 Q_{\max}^2\sqrt{2\log(2|B_R|/\gamma)/m}=e
$$
with probability at least $1-\gamma$. For $j=0,1$ put $b_j=\||r|^j\bar X_r\|_{2,B_R}$ and $d_j=e(\sum_{B_R}|r|^{2j})^{1/2}$, with unit weights for $j=0$. On that event, if $b_0>d_0$,
$$
 \frac{(b_1-d_1)_+}{b_0+d_0}\le H_{L,R}\le
 \frac{b_1+d_1}{b_0-d_0}.
$$
The bound can be conservative. A peak field selected from the same sample needs a separate uniform-in-field analysis. These intervals cover the finite diagnostic only. Equilibration, the choice of peak and finite-size drift still require independent checks.

### A finite witness that a specified length is exceeded

In fact there is a one-sided certificate that does not use the remote annulus and does not require a tail constant. For any trial length $s\ge0$ choose an integer $R>s$ large enough that $\sum_{B_R} w_r>0$, $w_r=|r|^2-s^2$. Use the **limiting differences** $d_r=C(r)-C(0)$. Define
$$
 J_R(s)=\sum_{B_R} w_r d_r^2-
 \frac{(\sum_{B_R} w_r d_r)^2}{\sum_{B_R} w_r}
 =\min_{a\in\mathbb R}\sum_{B_R}w_r(d_r+a)^2 .
$$
Then $\ell>s$ if and only if $J_R(s)>0$ for some such finite $R$. In the forward use of the certificate all omitted weights are positive. Evaluating at $a=C(0)$ proves sufficiency. Conversely the minima increase with $R$ since new weights are positive. If all are nonpositive, their minimizing shifts stay in a compact set by the coercive quadratic on the first admissible square. Take a subsequence converging to $a_*$. On every fixed admissible square the quadratic at $a_*$ is nonpositive by monotonicity and continuity. Since $C(r)\to0$, any shift other than $a_*=C(0)$ gives a divergent positive contribution outside a fixed square, a contradiction. Thus the full weighted sum for $C$ is nonpositive and $\ell\le s$. This argument includes infinite second moments.

A strict certificate persists under sufficiently small errors on those finitely many differences. In particular, given intervals $d_r\in[l_r,u_r]$, minimize in $a$ the sum of the **minimum** of $w_r(d_r+a)^2$ on each interval. Use distance to the interval for positive weights and the farther endpoint for negative weights. The resulting continuous piecewise quadratic is minimized by checking its breakpoints and the interior minima on its pieces. It grows quadratically at infinity. Positivity certifies the claim for every compatible covariance. For sample differences against the origin the same concentration estimate above applies, but bounds on the drift from finite size to the limiting differences are still necessary.

## Checks and limits

Run **python check.py** with NumPy. It verifies the exact correction, Parseval and both inequalities. For a signed nearest-neighbor pair the corrected length reaches 0.333325 at side 256 versus the exact limit $1/3$, including a zero-mode offset of 50. Periodized Gaussians of widths 2, 4, 8 and 16 on that grid give lengths 1.9997, 3.9976, 7.9808 and 15.846. These are synthetic controls. The calculation concerns ensemble structure factors. Squared differences of noisy estimates require bias correction, for example products from independent reference ensembles at a common prescribed field.

The test needs nonzero-mode measurements or estimates of spatial tails along the peak. I have no bound proving the required convergence for the liquid and no thermodynamic verdict at zero temperature. In particular a finite susceptibility at each simulated temperature cannot supply these missing inputs.

## Research record

[PC-3894](https://openrsi.foundation/openrsi-physics/commons/p/PC-003894/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy checks the exact energy decomposition and range bounds on a signed covariance, a uniform offset and periodized Gaussians of four widths. It tests the annulus and the strict witness at four radii under three offsets.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
