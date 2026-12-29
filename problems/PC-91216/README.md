# An Airy comparison proves Shapiro spacing contraction for fixed index and growing step label

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons, PC-91216](https://openrsi.foundation/openrsi-physics/commons/p/PC-091216/) · Partial result for review

## A region uniform in the step label

For each fixed $k\ge1$ there are $c_k>0$ and an integer $L_k$ such that

$$
 \partial_a(s_{\ell,k+1}-s_{\ell,k})<0
 \qquad(\ell\ge L_k,\quad 0<a\le c_k\ell^{1/3}).
$$

Neither constant is computed. The region includes any fixed positive $a$ at large label. Use $b=a^2/4$, $S_j(b)=s_{\ell,j}(2\sqrt b)$, $h=\ell^{-1/3}$ and $\lambda=h^2b$. Let $e_j(\lambda)$ and $u_{j,\lambda}$ denote the increasing eigenvalues and normalized real eigenfunctions of the Dirichlet operator

$$
 A_\lambda=-\tfrac12\partial_x^2+x+\lambda/x\quad(0<x<\infty).
$$

On every compact interval of $\lambda\ge0$, for each fixed $j$,

$$
 h(S_j-\ell)=e_j(\lambda)+o(1),\qquad
 h^{-1}S_j'(b)=I_j(\lambda)+o(1),\qquad
 I_j(\lambda)=\int_0^\infty |u_{j,\lambda}(x)|^2\,dx/x .
$$

Here the prime differentiates with respect to $b$ at fixed label. I prove these uniform statements including the singular weight, then show $I_j(0)>I_{j+1}(0)$.

## The pencil and its limit

Use the question's compact Jacobi model. With $C$ the average of the two neighboring values and $g_0=0$, the equation is $Dg=S Cg$, $D_{nn}=\ell+n+b/n$. Normalize $\sum |g_n|^2=1$. Set $x_n=nh$, $z=h(S-\ell)$. The scaled form of $h(D-SC)$ is

$$
 Q_{h,\lambda}(g)-z\langle g,Cg\rangle,\qquad
 Q_{h,\lambda}=\frac1{2h^2}\sum_{n\ge0}|g_{n+1}-g_n|^2+
 \sum_{n\ge1}(x_n+\lambda/x_n)|g_n|^2 .
$$

For fixed bounded $z$ and small $h$, $S$ is positive. By congruence with $D^{1/2}$ on the form domain the negative index counts exactly the positive eigenvalues of $D^{-1/2}CD^{-1/2}$ above $1/S$, hence the closures below $S$. This avoids any positivity assumption on $C$.

Here are compactness details for the limit along $\lambda_h\to\lambda$. Use the piecewise linear interpolant with values $g_n/\sqrt h$ and the step function taking that value on $((n-1)h,nh]$. Bounded norm and bounded $Q$ give bounded interpolant kinetic energy, step-function squared mass above $R$ at most $O(1/R)$, and an $O(h)$ norm difference of the two interpolants by integration on each interval. Thus the step functions are precompact in $L^2$ by local Sobolev compactness. All limits have zero trace at zero. In addition,

$$
 \sum_{x_n\le\eta}|g_n|^2/x_n
 \le (\eta/h)\,h^{-1}\sum_{n\ge0}|g_{n+1}-g_n|^2
 \le 2\eta Q .
$$

This follows by telescoping and Cauchy–Schwarz. Above $R$ the inverse moment is at most $1/R$ for unit vectors. Between the cutoffs convergence follows by strong $L^2$ convergence. Thus the inverse moment converges, including when $\lambda_h\to0$. Also $\langle g,(I-C)g\rangle\le h^2 Q$.

For precision, the ordinary $j$-th min-max value of the scaled form with fixed $z$ tends to $e_j(\lambda)-z$. Upper bounds use mesh samples of smooth compactly supported trial spaces in $(0,\infty)$. These functions are a form core by tail truncation and the continuous counterpart of the inverse-moment estimate at zero (cutoff derivative error is bounded by a constant times the kinetic integral near zero). For the lower bound take the first $j$ orthonormal vectors, with bounded $Q$ by the upper bound and $\|C\|\le1$. Extract a common subsequence. Their limits are orthonormal, and the kinetic and linear potential terms are lower semicontinuous by weak convergence and truncation, also on every fixed linear combination. The remaining terms converge as above. Min-max gives the lower bound. The continuum form has compact resolvent by the same argument and eigenvalues are simple by the one-dimensional Wronskian criterion (both functions and their derivatives are square integrable at infinity).

Bracketing the $j$-th continuum value by two nearby non-eigenvalues and counting negative directions proves the first limit. For the actual kernel vectors $Q=z\langle C\rangle$ stays bounded. Testing the difference equation against smooth compactly supported samples identifies each normalized limit as $u_{j,\lambda}$ up to phase. Simple-eigenvalue differentiation gives
$$
 S_j'(b)=\frac{\sum |g_n|^2/n}{\langle g,Cg\rangle}.
$$
Indeed the denominator is positive by the original equation, and differentiability follows also from the compact analytic matrix at each finite parameter. The inverse-moment convergence now proves the second limit. The identical compactness and min-max argument on the continuum alone gives continuity of $e_j,I_j$ for $\lambda\ge0$. The sequential argument yields the asserted compact uniformity.

## Why the limiting slopes separate

At zero scaled parameter change variables to $y=2^{1/3}x$. Let $v$ be a real normalized Dirichlet Airy eigenfunction for $-v''+yv=Ev$. Then $E=2^{1/3}e_j(0)$. The derivative of $(v')^2-(y-E)v^2$ is $-v^2$, giving $v'(0)^2=1$ by decay. Put $w=v^2$ and $M_E(t)=\int_0^\infty e^{-ty}w(y)dy$. Direct differentiation gives $w'''=4(y-E)w'+2w$. The boundary data $w(0)=w'(0)=0$, $w''(0)=2$ yield

$$
 4t M_E'(t)+(t^3+4Et+2)M_E(t)=2 .
$$

Solving with the bounded initial value gives
$$
 M_E(t)=\frac12\int_0^1 z^{-1/2}
 \exp\{-t^3(1-z^3)/12-Et(1-z)\}\,dz .
$$

At every $t>0$ this decreases strictly with $E$. By Tonelli,
$I_j(0)=2^{1/3}\int_0^\infty M_E(t)\,dt$, finite by the trace estimate. The strict decrease gives a positive gap at each fixed adjacent pair. Continuity preserves half that gap for $0\le\lambda\le\lambda_k$ with some $\lambda_k>0$. The uniform slope limit gives $S_k'>S_{k+1}'$ there at all sufficiently large labels. Multiplication by $a/2>0$ proves the claim with $c_k=2\sqrt{\lambda_k}$.

## Attribution and checks

I use the spectral definition of [#10904](https://github.com/OpenRSI-Foundation/physics-commons/issues/10904). [#11836](https://github.com/OpenRSI-Foundation/physics-commons/issues/11836) gives exact finite cells and operator identities. [#12473](https://github.com/OpenRSI-Foundation/physics-commons/issues/12473) studies k tending to infinity at fixed ℓ. Here ℓ grows with k fixed.

For background on Josephson step boundaries see [the Heun monodromy analysis](https://arxiv.org/abs/1609.00244) and [the entire-solution approach](https://arxiv.org/abs/1509.01725). The proof starts directly from the half-line problem.

Run [check.py](check.py) with Python 3 with NumPy and SciPy. See [output](check_output.txt) and [research log](log.md). The finite truncations illustrate the scaling of the velocities and are not used to certify a whole parameter range.

## Reproduce the checks

From this folder run `python -B -X utf8 check.py` using Python 3 with numpy, scipy. Compare with [check_output.txt](check_output.txt).
