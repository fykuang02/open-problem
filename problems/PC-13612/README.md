# Velocity resolution and exchange in a thermal RF line at resonance

**PC-13612 · Partial result within a binary kinetic model.** At unitarity a mobile thermal impurity samples a distribution of collision rates, even in the classical limit. In the model below this strictly narrows the line relative to averaging the forward amplitude first. The mobile-to-static ratio of normalized half-widths at equal reduced temperature is about 1.303 for distinguishable injection and 2.456 for ideal coherent exchange. The closest point to resonance in the warmest data has a ratio around 1.34 relative to the published static calculation. The distinction between that point and a 50% excess quoted across thermal spectra matters.

The data, comparison scales, ideal-polaron functional determinant approach (FDA) and scalar high-temperature collision prediction are from [J. Etrych, S. J. Morris, S. M. Fischer et al., Figs. 2, 3 and Apps. C–D](https://arxiv.org/pdf/2508.06493v2). This note retains the conditional velocity and spin-exchange amplitudes through the time evolution. The spectral inequality and error estimates below are exact under the specified closure. The reduction of the Bose gas to the closure is a physical approximation.

## 1. Binary approximation and normalization

Take equal masses $m$, a zero momentum RF flip, vanishing initial interactions, a dilute Maxwell gas, and the on-shell zero-range amplitude $f=-a/(1+ika)$. Assume statistically independent encounters, no collisional memory, no background collisions, and linear response. In particular we use a Markov forward-scattering approximation for the RF coherence. The relative wave number is $k=|\mathbf p-\mathbf p'|/(2\hbar)$.

To specify the exchange prescription, label two incoming momenta by 1 and 2. The two one-flip states have the down spin on 1 or on 2. For the overlap with an unscattered reference branch the unordered outgoing momenta have to match the incoming ones. The direct matrix element samples forward scattering and exchanging the spin labels samples scattering at angle $\pi$. Both give the same amplitude for an isotropic $s$ wave with a bosonic plus sign. Thus the projected two-state forward energy matrix per pair in volume $V$ is taken to be

$$
-\frac{2\pi\hbar^2 f(k)}{m_r V}
\begin{pmatrix}1&\zeta\\ \zeta&1\end{pmatrix},\qquad m_r=m/2 .
$$

Here $\zeta=1$ retains both paths and $\zeta=0$ is the distinguishable test-particle limit. Intermediate constant $\zeta$ is a sensitivity parameter. No microscopic law of partial decoherence is assumed. The amplitude already includes extinction into other outgoing momenta through its imaginary part. We do not add a second population loss rate. Summing over partners with independent Maxwell momenta gives a multiplication term on the flipped velocity and an integral term on the partner's velocity. A spatially uniform pulse excites and reads out the constant vector. At weak coupling $f\simeq-a$ it is an eigenvector with mean-field coefficient $\alpha=1+\zeta$, as required at both endpoints.

At resonance $f=i/k$. Use energy unit

$$
W=\frac{2\pi\hbar^2 n}{m_r}\left\langle\frac1k\right\rangle,\qquad
\left\langle\frac1k\right\rangle
=\sqrt{\frac{2}{\pi}}\frac{\hbar}{\sqrt{m_r k_B T}} .
$$

The latter follows by radial integration of the relative Maxwell law, valid also for a stationary scatterer with $m_r=m$. Use the paper's convention $k_n=(6\pi^2 n)^{1/3}$, $E_n=\hbar^2 k_n^2/(4m_r)$, with $m_r=m/2$ for experimental energies. Then

$$
\frac{W}{E_n}=\frac{8\sqrt{2/\pi}}{3\pi}\left(\frac{k_B T}{E_n}\right)^{-1/2}.
$$

At equal $T/T_c$, the static model has twice the mobile $k_B T/E_n$ since $T_c$ is set by the bath. This gives a factor $\sqrt{2}$ in normalized widths before resolving velocities. At half the static bath temperature the scale factor is one. Both comparisons are dimensionless, so any mapping of the calculated energies back to experimental frequency uses the experimental $E_n$.

## 2. A strict line-width bound

Write $x=|\mathbf p|/\sqrt{m k_B T}$ and $d\nu(x)=\sqrt{2/\pi}\,x^2 e^{-x^2/2}dx$. In time units $\hbar/W$ the radial coherence satisfies $\dot u=-Hu$ with $u(0)=1$ and

$$
H=D+\zeta C,\quad
(Cu)(x)=\sqrt\pi\int_0^\infty\frac{u(y)}{\max(x,y)}d\nu(y),\quad
D(x)=(C1)(x)=\sqrt\pi\,\frac{\operatorname{erf}(x/\sqrt2)}{x}.
$$

Indeed $1/k$ in mean units is $\sqrt\pi/|\mathbf x-\mathbf y|$, and its angular average gives the displayed kernel. $D$ acts by multiplication, $D(0)=\sqrt2$ and $\int D\,d\nu=1$. The kernel is positive as a quadratic form since $1/\max(x,y)$ is the integral of $\mathbf1_{x\le t}\mathbf1_{y\le t}$ against $dt/t^2$. Symmetry and $2|uv|\le |u|^2+|v|^2$ give $0\le C\le D$. Also

$$
D(x)\ge\frac{\sqrt\pi}{x+\int y\,d\nu(y)}
\ge\frac{1}{1+x},\qquad
B=\int D^{-1}d\nu\le 1+2\sqrt{2/\pi}.
$$

The positive operator $H$ is bounded and injective. For dimensionless energy $w$, omitting a common normalization, the injection profile is

$$
S(w)=\Re\langle1,(H-iw)^{-1}1\rangle
=\int\frac{\lambda}{\lambda^2+w^2}\,d\rho(\lambda)
$$

with $\rho$ the spectral measure of the unit vector $1$. At zero take the continuous limit, finite by inverse form order $S(0)\le B$. This profile is even and strictly decreasing for $w>0$. The half-width $h$ solves $S(h)=S(0)/2$. The first moment $\mu=1+\zeta$ is the scalar rate obtained by averaging the amplitude, whereas $H1=(1+\zeta)D$ is nonconstant. Strict Jensen gives $S(0)>1/\mu$ and pointwise $\lambda/(\lambda^2+\mu^2)\le 1/(2\mu)$. Consequently

$$
\boxed{h<1+\zeta\qquad (0\le\zeta\le1)} .
$$

This sign also applies if the weak-shift slope is used to calibrate the scalar rate with the same $\zeta$. A stationary impurity in this approximation has a single rate, with no exchange, so the mobile-to-static ratio is $\sqrt2 h$ at equal $T/T_c$ and $h$ at equal $k_BT/E_n$.

## 3. Computation and a posteriori check

For a piecewise constant trial $v$, let $r=1-(H-iw)v$. Then

$$
|S(w)-\Re\langle1,v\rangle|
\le \sqrt{B\int |r|^2/D\,d\nu}.
$$

For $w\ne0$ take the real part of the error equation against the error itself and use $H\ge D$, followed by weighted Cauchy–Schwarz. For $w=0$ take the limit using the same trial. This controls the observable even though there is no positive spectral gap.

On cells $[a,b)$ ending at $R=9$, evaluate $Cv(a)$ by prefix sums of $v\,d\nu$ and suffix sums of $v\,d\nu/y$. The primitives of these two measures for unit $v$ are $\operatorname{erf}(x/\sqrt2)-\sqrt{2/\pi}\,x e^{-x^2/2}$ and $-\sqrt{2/\pi} e^{-x^2/2}$. Kernel monotonicity gives

$$
|r(x)|\le |r(a+)|+[D(a)-D(b)](|v(a+)|+\zeta\|v\|_\infty).
$$

Use $D^{-1}\le1+b$ on the cell. Set $v=0$ outside. There $|r|\le 1+\zeta\sqrt\pi \|v\|_\infty/R$ and $\int_R^\infty(1+x)d\nu=\operatorname{erfc}(R/\sqrt2)+\sqrt{2/\pi}(R+R^2+2)e^{-R^2/2}$.

The accompanying Python check uses midpoint quadrature for a trial only, splitting $H=(1+\zeta/2)D+\zeta(C-D/2)$ for fixed-point iteration. The bound $0\le C\le D$ gives contraction factor at most $\zeta/(2+\zeta)$ in the $D$ norm, also for the positive midpoint rule with its own row sums. The final residual uses the continuous kernel. For each row, the signs of $S(h\pm0.002)-S(0)/2$ survive the estimated errors at the tabulated center. Calculations use double precision, without interval certification of roundoff.

| $\zeta$ | $h$ | $\sqrt{2}h$ | $h/(1+\zeta)$ |
|---:|---:|---:|---:|
|0|0.92132|1.30294|0.92132|
|0.10|1.00644|1.42332|0.91495|
|0.15|1.04866|1.48303|0.91188|
|0.18|1.07388|1.51870|0.91007|
|0.20|1.09065|1.54241|0.90887|
|0.50|1.33827|1.89260|0.89218|
|1|1.73653|2.45582|0.86826|

## 4. Comparison and boundaries

The paper quotes about 50% excess across the thermal comparisons. A factor 1.5 in the two kinetic models would require some intermediate exchange weight (a solution between 0.15 and 0.18 by continuity). Indeed $S(0)$ varies continuously since the inverse quadratic form uses $D^{-1/2}1$ and the bounded inverse of $I+\zeta D^{-1/2}CD^{-1/2}$. For $w>0$ use resolvent continuity. This exercise does not identify $\zeta$ experimentally.

For a local comparison I read the nearest plotted point to resonance in [Fig. 2, lower right panel](https://arxiv.org/pdf/2508.06493v2#page=3). In that panel's local PDF coordinates, $x=293$ marks unitarity and $y=259.320,41.758$ mark widths 0 and 1. The square at $(295.727,163.926)$ has $1/(k_na)\simeq0.033$ and width about $0.438$ with a plotted half-bar near $0.021$. Interpolating the nearby vertices of the solid and dotted curves gives about $0.328$ and $0.405$. Thus at this point the excess over the FDA is about 34% at the original temperature and 8% at the adjusted temperature. These are figure readings only. The check records the vertices and transformations.

With the nominal $k_BT/E_n\simeq4\times0.44$, the leading Maxwell values for static, mobile direct and fully coherent mobile widths in density units are respectively 0.361, 0.470 and 0.887. Both direct kinetic widths are somewhat above their near-resonant targets. The ratio 1.303 is close to the local figure ratio, but the adjusted-temperature ratio 0.921 lies below unity while the data lie above. Full coherent exchange is much too large at nominal density. In units calibrated by the weak slope, the model narrows the scalar prediction by roughly 8–13% at the endpoints. Compare the uncertain thermal slope $\alpha=1.1(4)$ of Appendix C and the near agreement with the scalar theory in Fig. 3 at resonance.

These comparisons use a resonant calculation against a nearby point, without pulse convolution or a fit of density and temperature. At $4T_c$ the phase-space density is still about 0.3. Finite fugacity, bath interactions, momentum redistribution involving the reference branch and correlated successive encounters can all matter. The kinetic closure has no controlled error estimate for these effects. It neither explains the observed weak-coupling coherence factor nor determines the repulsive shift near $T_c$. A treatment of that shift needs finite scattering length and the degenerate bath.

## Research record

[PC-13612](https://openrsi.foundation/openrsi-physics/commons/p/PC-013612/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. Python 3 with NumPy brackets half-widths at seven exchange weights using a weighted residual including the unbounded velocity tail. It reproduces the approximate figure reading. Ordinary double precision is used.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
