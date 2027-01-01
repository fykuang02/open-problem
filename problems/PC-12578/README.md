# Spectral restrictions on a continuous microphase onset in two-dimensional Active Model B+

**Partial result for PC-12578.** At fixed physical ultraviolet cutoff and nonzero current noise, I prove bounds on the stationary structure factor and its reciprocal that are uniform in system size, for arbitrary bounded activity. In particular, if the critical peak has radius bounded away from zero and width $1/\xi$, and occupies a fixed positive angular fraction, its height across that band is at most of order $\xi$. This excludes an isotropic Ornstein–Zernike pole and an Ising-power peak **on a nonshrinking ring**. A separate inequality forces an order-one difference of non-Gaussian feedback between a diverging peak and other wave numbers. No perturbative closure is imposed.

This addresses one possible continuous scenario. The [perturbative analysis](https://arxiv.org/abs/1809.10433) meets strong coupling, and the [functional flow](https://arxiv.org/abs/2508.12065) suggests first order within its approximation. [Stochastic droplet studies](https://doi.org/10.1103/8xvw-yyf8) motivate testing the structure factor. A droplet transition need not have critical density fluctuations on an entire ring. The result does not identify the actual order.

## Finite model and bounds

On a square torus of area $V=L^2$, fix the mean $m$, write $\phi=m+\psi$ and take the orthogonal Fourier projection $P$ onto $0<|k|\le\Lambda$, $k\in(2\pi/L)\mathbb Z^2$. All products are computed before projection. With $A=-\Delta$, mobility scaled to one and current noise covariance $2\Theta$ times the identity, the finite SDE is
$$
 d\psi=b(\psi)\,dt+\sqrt{2\Theta A}\,dW,
 \qquad b=-A[(a_0+b_0 A)\psi+N(\psi)],
$$
$$
 a_0=a+3um^2,\qquad b_0=K-\nu m,
$$
$$
 N=P\left[3um\psi^2+u\psi^3+\lambda|\nabla\psi|^2+
 \frac{\nu}{2}\Delta(\psi^2)\right]
 +\zeta A^{-1}P\nabla\cdot[(\Delta\psi)\nabla\psi].
$$
Here $W$ is standard Brownian motion in an orthonormal **real** basis of retained modes. Equivalently use $\psi_k=V^{-1/2}\int e^{-ikx}\psi(x)\,dx$ and sum over both signs. Write $S(k)=\mathbb E|\psi_k|^2$ in stationarity. The bounds, with finite constants independent of $L$, are
$$
 \sigma^2=V^{-1}\sum_k S(k)\le C,\qquad
 V^{-1}\sum_k |k|^2/S(k)\le C'. \tag{1}
$$
Parameters range in a compact set with $u,\Theta>0$, and $\Lambda$ is fixed. There is no small-activity assumption or sign restriction on $a_0,b_0$.

## 1. Removing the apparent infrared loss

Use the normalized spatial mean $\langle\cdot\rangle$ and normalized spatial norms. Put $X=\|\psi\|_4$ and $g=A^{-1}\psi$. The potentially singular current term in the drift of $\langle\psi g\rangle/2$ is handled by
$$
 \langle\nabla g\cdot\nabla\psi\,\Delta\psi\rangle
 =-\langle (\nabla\psi)^\top(\nabla^2g)\nabla\psi\rangle
 -\tfrac12\langle\psi |\nabla\psi|^2\rangle .
$$
This follows from integration by parts twice and $\Delta g=-\psi$. Its absolute value is at most $3\Lambda^2 X^3$, since $\|\nabla^2g\|_2=\|\psi\|_2$ with Frobenius matrix norm and $\|\nabla\psi\|_4^2\le2\Lambda^2 X^2$ by the trigonometric Bernstein inequality on each coordinate circle. For the $\nu$ term move $\Delta$ onto $\psi$ and use $\|\Delta\psi\|_2\le\Lambda^2 X$.

Thus for the generator $\mathcal L$, writing $d_\Lambda=\operatorname{rank}P$,
$$
 \mathcal L(\langle\psi g\rangle/2)
 \le\Theta d_\Lambda/V
 +(|a_0|+|b_0|\Lambda^2) X^2
 +[3u|m|+(2|\lambda|+|\nu|/2+3|\zeta|)\Lambda^2] X^3-u X^4
 \le C_0-u X^4/2 .
$$
The count per area is bounded uniformly for large $L$. At fixed $L$ this is a coercive Lyapunov estimate on a finite-dimensional space. Stopping at large norm proves nonexplosion, and tight time-averaged laws give existence. Applying the same estimate to powers of one plus the Lyapunov function gives all moments at fixed size since its diffusion quadratic variation rate is linear in that function up to a constant. For detail, the generator of the $r$-th power is bounded above by $C_{r,L}-c_{r,L}(1+\langle\psi g\rangle/2)^{r+1}$ by norm equivalence and the chain rule. Time averaging and lower semicontinuity give these moments. Full additive noise on the retained space gives uniqueness by ellipticity and irreducibility. The law therefore respects translations, so in the real sine-cosine basis each coordinate has variance $S(k)>0$ and different coordinates are uncorrelated. Integrating the original estimate proves the first part of (1).

## 2. Reciprocal spectrum

Take the stationary coordinate vector $Y$ and add an independent centered Gaussian of covariance $\tau I$ to obtain $Z$ with density $p_\tau$. Let
$I_\tau=\mathbb E\|A^{1/2}\nabla\log p_\tau(Z)\|^2$.
Stationarity, tested against the Gaussian smoothing of $\log p_\tau$, gives
$$
 \Theta I_\tau=\mathbb E[b(Y)\cdot\nabla\log p_\tau(Z)] .
$$
Indeed the second derivative term is $-\Theta I_\tau$ by integration by parts. For justification at fixed $\tau$, the density is bounded above and is bounded below by $c_\tau e^{-C_\tau |z|^2}$ using positive mass in a fixed ball. The conditional moments of $|Z-Y|$ given $Z=z$ grow at most polynomially in $|z|$, by splitting at a sufficiently large multiple of $1+|z|$ and bounding the Gaussian tail against this lower bound. Gaussian differentiation therefore gives polynomial growth through second derivatives of the logarithm, allowing smooth cutoffs to be removed by the finite moments.

Cauchy–Schwarz bounds $\sqrt{I_\tau}$ by $\|A^{-1/2}b(Y)\|_{L^2}/\Theta$ at this fixed volume. Thus one can replace $b(Y)$ by $b(Z)$ at cost $o(1)$ as $\tau\downarrow0$, since the drift is polynomial. After integration by parts,
$$
 \Theta\lim_{\tau\downarrow0}I_\tau
 =-\mathbb E\operatorname{div} b(Y)
 =\sum_k |k|^2\big(a_0+b_0 |k|^2+3u\sigma^2\big).
$$
In the trace, a derivative of any quadratic term requires a zero input momentum, which is absent. The cubic derivative contributes the zero Fourier coefficient of $3u\psi^2$ on every diagonal, in the spatial-mean convention. Finally $I_\tau\ge\sum_k |k|^2/(S(k)+\tau)$ by integrating each coordinate against its logarithmic derivative and using Cauchy–Schwarz. This proves (1).

## 3. Tests on the approach to a transition

For a band around radius $k_*$ of width $w$, strictly inside the cutoff and with $0<w\le k_*/2$, assume the peak covers at least $cV k_* w$ modes at height at least $H$. For example a fixed angular sector has this count for $Lw\to\infty$. Then
$$
 H\le C/(c k_*w).
$$
For a dip with at least that many modes at height at most $h$, the second bound in (1) gives $h\ge c k_*^3w/(4C')$ using $|k|\ge k_*/2$. These are bounds along sequences with $L$ much larger than the correlation scale, and also hold for limiting spectral densities by integration over bands (for the reciprocal bound apply Cauchy–Schwarz on each band before passing to limits).

For $k_*$ bounded below, $H\gtrsim\xi^{2-\eta_{\rm ring}}$, $w\asymp\xi^{-1}$ requires $\eta_{\rm ring}\ge1$. Even equality is excluded if a uniform $1/|\,|k|-k_*|$ lower tail persists on a fixed angular fraction over all dyadic bands from $1/\xi$ to fixed width, since each disjoint band consumes a positive amount of the variance in (1). More generally, if $k_*\asymp\xi^{-\alpha}$ with $0\le\alpha<1$, one needs $\eta_{\rm ring}\ge1-\alpha$. These exponents describe radial peak heights only.

There is also a test using the measured third and connected fourth moments. Define
$$
 e(k)=\frac{\Re\,\mathbb E(\overline{\psi_k} N_k)}{S(k)}-3u\sigma^2 .
$$
All three Wick pairings of the cubic term have been removed. Stationarity of $|\psi_k|^2$ and the reciprocal estimate before replacing its right side by a constant give
$$
 \Theta/S(k)=a_0+b_0 |k|^2+3u\sigma^2+e(k),\qquad
 \sum_k |k|^2e(k)\le0 .
$$
For $b_0\ge0$, a diverging peak at $p$ with $|p|\ge k_{\min}>0$ requires, at every mode $q$ with $0<|q|\le k_{\min}/2$,
$$
 e(q)-e(p)\ge \tfrac34 b_0 k_{\min}^2 + \Theta/S(q)-\Theta/S(p).
$$
In fact on at least half of these low modes $S(q)\le 2C/c_0$ where their count is at least $c_0 V$. Thus a positive separation is necessary even at $b_0=0$. For $b_0<0$ and a peak a fixed distance below cutoff, the same argument uses higher modes with $|q|>|p|$, replacing the first term by $|b_0|(|q|^2-|p|^2)$. This rules out a uniformly small or momentum-independent feedback in the indicated peak scenarios, even if the bare mass is adjusted.

None of these tests excludes angular narrowing, an integrable cusp, a vanishing characteristic wave number, or criticality in an observable other than the density. The constants need not stay bounded in a continuum ultraviolet limit. A steady population of finite droplets alone does not imply any of the excluded scaling laws.

## Research record

[PC-12578](https://openrsi.foundation/openrsi-physics/commons/p/PC-012578/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). In a 20-real-mode truncation, the script verifies the real drift trace by centered polynomial differentiation and the active-current identity by Fourier contraction. It checks saturation of the reciprocal identity in a stable Gaussian limit. These are algebra checks, not simulations of transition order.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
