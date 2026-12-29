# Resolving the Sine-beta harmonics by finite-window contrasts

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-4065](https://openrsi.foundation/openrsi-physics/commons/p/PC-004065/) · Research extension · Pending independent assessment

[Qian and Yu, #4393](https://github.com/OpenRSI-Foundation/physics-commons/issues/4393) claim the all-orders pair expansion in the question. Here I take that expansion as input and derive two consequences. First, explicit frequency offsets of a finite-window variance isolate a chosen harmonic even when its spectral signature is hidden beneath many regular Taylor terms. Odd contrasts isolate the first sine correction. Second, I specify the nonanalytic terms of the thermodynamic structure factor, including logarithms at integer resonances. All statements below are conditional on the indicated real-space expansion. They do not independently resolve its infinite-hierarchy estimates.

For background see [Forrester, Jancovici and McAnally](https://arxiv.org/abs/cond-mat/0002060) on the structure function, [Qu and Valkó](https://arxiv.org/abs/2509.15446) and [Assiotis](https://arxiv.org/abs/2610.13484) on pair correlations. Frequencies here are cycles per mean spacing, not angular frequencies. Write $h=\rho^{(2)}(0,\cdot)-1$ at unit density. In the notation of #4393,
$$
 D_m=4m^2/\beta,\qquad
 C_m=\prod_{j=1}^m\left[\Gamma(1+2j/\beta)/\Gamma(1-2(j-1)/\beta)\right]^2
$$
using reciprocal gamma at poles. Let $c_{mk}$ be their real recurrence coefficients, $c_{m0}=1$. The input on $r>0$ through any fixed order $B$ is
$$
 h(r)=2\Re\sum_{m,k\ge0,\ 0<D_m+k<B}
 C_m c_{mk} i^k e^{2\pi i m r}(2\pi r)^{-D_m-k}+O_B(r^{-B}).
$$
Use even reflection for $r<0$.

## A finite-window observable

Take a real Schwartz taper $w$, compact support allowed, and put $A(t)=\int w(y+t)w(y)\,dy$. Define
$$
 V_T(q)=T^{-1}\mathbb E\left|\int w(x/T)e^{-2\pi i qx}(d\mu(x)-dx)\right|^2 .
$$
For a finite trigonometric sum $P(t)=\sum_j p_j e^{-2\pi i u_j t}$ with real $p_j$, vanishing to order at least integer $H\ge1$ at zero, measure $\sum_j p_j V_T(m+u_j/T)$. At a fixed **positive** harmonic $m$, for $B>1$ and $H>B+1$ the answer is
$$
 \sum_{\substack{k\ge0\\ D_m+k<B}}
 \frac{C_m c_{mk}\,i^k}{(2\pi)^{D_m+k}}
 T^{1-D_m-k}
 \int_\mathbb R A(t)P(t)\operatorname{sgn}(t)^k |t|^{-D_m-k}dt
 +O(T^{1-B}).
$$
The implied constant need not be uniform in $\beta$ or the contrast. For $P=(1-\cos(2\pi u t))^J$, $2J>B+1$, all odd terms vanish. The first integral is positive for nonzero $u$ and a nonnegative nonzero taper. For $P=-i\sin(2\pi u t)(1-\cos(2\pi u t))^J$ the even terms vanish and the first integral multiplied by $i$ is strictly positive if $w$ is nonnegative, nonzero, supported in $[0,1]$, and $0<u<1/2$. In particular, the first contrast extracts $C_m$ and the second extracts $C_m c_{m1}$ with no fitting of a smooth background, including when the corresponding spectral feature is logarithmic. A harmonic with $C_m=0$ gives decay to every prescribed order by choosing a sufficiently high-order contrast for that order.

**Proof.** Stationarity gives the constant self term $A(0)$ plus $\int A(r/T)e^{-2\pi i q r}h(r)\,dr$. This identity uses the variance of the complex statistic, i.e. squared modulus after centering. The contrast cancels the constant term. The bounded-separation region contributes $O(T^{-H})$ by local integrability, and the remainder costs $O(T^{1-B})$ after rescaling because $A(t)P(t)=O(|t|^H)$ at zero. Each retained tail term can be extended down to zero at cost $O(T^{-H})$, using the same zero of the contrast. At the resonant frequency the negative half-axis supplies $(-1)^k$ relative to the positive half-axis because of the conjugate harmonic. This gives the displayed integral. For a nonresonant term with exponent $z<B$ integrate by parts $\lceil B-z\rceil$ times in $t=r/T$ on each half-axis. The frequency difference is a nonzero integer times $T$, and derivatives of order $j$ at zero are bounded in magnitude by $O(|t|^{H-z-j})$ off zero. Boundary terms vanish and the last derivative is integrable. This gives $O(T^{1-B})$ including the prefactor $T^{1-z}$. The sum at each fixed order is finite.

## Singular terms of the infinite-volume structure factor

Define $S(q)=1+\widehat h(q)$ in the tempered sense, with phase $e^{-2\pi i q r}$. Near $q=m+u$, $m\ge1$, the following terms specify $S$ modulo a $C^j$ function, for any integer $j\ge0$. Retain the finitely many indices $k\ge0$ for which $z=D_m+k\le j+1$. Multiply each entry below by $C_m c_{mk}\operatorname{sgn}(u)^k |u|^{z-1}$ and sum:
$$
 \begin{cases}
 (-1)^k\,\Gamma(1-z)\sin(\pi D_m/2)/\pi,& D_m\notin\mathbb Z,\\[2mm]
 (-1)^{D_m/2}/(2(z-1)!),&D_m\text{ a positive even integer},\\[2mm]
 (-1)^{(D_m+1)/2}\log|u|/(\pi(z-1)!),&D_m\text{ odd integer}.
 \end{cases}
$$
At zero frequency only even $k\ge2$ with $k\le j+1$ contribute, giving $c_{0k}|u|^{k-1}/(k-1)!$. Negative harmonics follow by reflection. Regular Taylor coefficients are not specified by these formulas.

To verify, truncate the expansion above $B>j+1$. Its integrable remainder with $j$ moments has a $C^j$ transform. The bounded part contributes a smooth function. At the positive resonance the local transform of a $k$ term, modulo smooth terms, is
$$
 2 C_m c_{mk}(2\pi)^{-z}
 \Re\left[i^k\Gamma(1-z)(2\pi i u)^{z-1}\right].
$$
For $0<z<1$ this is the damped half-line Laplace integral with damping sent to zero and the principal branch taken. To reach larger $z$ subtract the Taylor series of the exponential below radius one through any needed finite order, integrating each monomial explicitly there. This continues the omitted short-distance part meromorphically with polynomial residues, while the transform on $r\ge1$ is analytic in $z$ as a distribution. At positive integral $z$ take finite parts. The real trigonometric factor is $(-1)^k\sin(\pi D_m/2)$ at positive $u$ and $\sin(\pi D_m/2)$ at negative $u$. The residue of $\Gamma(1-z)$ at $z=N$ is $(-1)^N/(N-1)!$. For even $D_m$ the sine zero cancels the pole. For odd $D_m$ the residue times $\operatorname{sgn}(u)^k|u|^{z-1}$ at $z=N$ is polynomial in $u$, leaving the logarithm from exponent differentiation. Other harmonics are smooth here. At zero both orientations coincide and one doubles the even-$k$ result. In particular the zero-frequency cusp has coefficient $2/\beta$.

As normalization checks the first positive harmonic has $-|u|/2$ at $\beta=2$, $-\log|u|/4$ at $\beta=4$, and $|u|^3/3$ at $\beta=1$, modulo smoother terms.

## Reproduction

Run `python -B check.py`. The SciPy quadrature check uses the elementary beta 2 and 4 structure factors with a Gaussian taper. It checks normalization and the sign of the first odd contrast without testing the general-beta input. See [output](check_output.txt) and the [research record](log.md). Proof development, verification and drafting used OpenAI Codex.
