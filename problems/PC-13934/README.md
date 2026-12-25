# A sharp-time response test for spatial superdiffusion in the thermal Heisenberg chain

**PC-13934 · partial result.** The statement asks about a real spatial profile at fixed positive temperature. There is an independent observable with a prescribed profile if the proposed scaling holds: the **time integral of the imaginary part at a single site between two sharp times**. It needs no spatial smoothing. We give a finite-time error bound and a separate sufficient rate for negligibility of the pointwise imaginary part. Neither the existence nor the KPZ shape of the real profile is assumed as a conclusion.

Let $A_j(t)=\operatorname{Re}C(j,t)$, $B_j(t)=\operatorname{Im}C(j,t)$, $W=W_{zz}(T)>0$, $a=\beta\hbar/2$ and $R=(\lambda t)^{2/3}$ with fixed $\lambda>0$. All assertions also hold for the three-site weighted average in the question. Suppose only that the real scaling ansatz with some continuous $f$ holds uniformly on compact sets. Put $j=\lfloor uR\rfloor$ and
$$
 F(u,s)=s^{-2/3} f(us^{-2/3}).
$$
Then, uniformly for $u$ in compact sets and $b,c$ in a compact subset of $(0,\infty)$,
$$
 \boxed{\quad\frac{R}{aW}\int_{bt}^{ct} B_j(v)\,dv
       \longrightarrow F(u,c)-F(u,b).\quad}                       \tag{1}
$$
The site stays fixed **during** the integral. A moving probe inside it would introduce an extra transport term. Differentiating a putative asymptotic formula for $C$ is unnecessary. In particular $Rt B_j(st)/(aW)$ has limit $\partial_s F$ in distributions, even if microscopic oscillations prevent pointwise convergence of that derivative.

Here is a Gaussian test using $b=1$, $c=2^{3/2}$. Denote the limiting left side by $D(u)$. If $f$ is a centered Gaussian with any width and height then, wherever the logarithms are defined,
$$
 \log[2(D(u)+f(u))/f(u)]=\tfrac34\log[f(0)/f(u)] .                \tag{2}
$$
Conversely for a positive, twice differentiable even profile near zero, positive everywhere, if (2) holds everywhere then $g(u)=\log(f(0)/f(u))$ satisfies $g(u)=4g(u/2)$ and iteration gives $g(u)=g''(0)u^2/2$. Thus (2) across rays characterizes the Gaussian among such integrable profiles. The same response difference also determines $f$ alone: $f(u)=-\sum_{m\ge0}2^{-m}D(u/2^m)$ by telescoping, with a compact-uniform geometric remainder. Failure of the Gaussian identity would not by itself identify KPZ.

## Exact time-domain relation

At any finite periodic length, reflection and translation make the spectral coefficients of $C(j,t)$ real in the convention $\exp(-i\omega t)$. Indeed conjugation sends their site separation to $-j$. Interchanging the two energies sends their measure to $d\mu(-\omega)=e^{-\beta\hbar\omega}d\mu(\omega)$. This can also be checked using energy projectors to avoid choices in degenerate spaces. Thus for the even signed part $d\nu$,
$$
 A_j(t)=\int\cos(\omega t)d\nu,\qquad
 B_j(t)=-\int\sin(\omega t)\tanh(a\omega)d\nu .
$$
Total variation is bounded by $1/4$ by Cauchy–Schwarz on thermal matrix elements. Define the even kernel
$$
 k_a(x)=\frac{2}{\pi a}\sum_{n\ge1,\ n\ {\rm odd}}
           \frac{e^{-n\pi|x|/(2a)}}{n}.
$$
It is nonnegative and integrates to one. Its Fourier transform is $\tanh(a\omega)/(a\omega)$: integrate each exponential to obtain $\sum_{n\ {\rm odd}>0}8/(n^2\pi^2+4a^2\omega^2)$. For example, the sum follows by logarithmic differentiation of the product for $\cosh z$ obtained by dividing the sine products for $\sinh(2z)$ and $\sinh z$. This thermal filter is related to [quantum belief propagation](https://arxiv.org/abs/0706.4094). Substituting in the two spectral formulas yields
$$
 B_j=a\,\partial_t(k_a*A_j),\qquad
 \frac1a\int_{t_1}^{t_2}B_j(v)dv=(k_a*A_j)(t_2)-(k_a*A_j)(t_1).   \tag{3}
$$
The integrated identity passes to the thermal thermodynamic limit at fixed endpoints by dominated convergence using $|C|\le1/4$. All estimates henceforth hold directly on the infinite chain. The derivative form there also follows from the integrable kernel and local differentiability. A uniform bound $|A'_j|\le D_0$ follows from the two adjacent bonds, for instance $D_0=2J/\hbar$ suffices by the spin norms.

## Finite-time control

Let $I=[s_0,s_1]$ with $s_0>0$, $I'=[s_0/2,2s_1]$, and $|u|\le U$. Define
$$
 E_t=\sup_{|u|\le U,\,s\in I'}|R A_{\lfloor uR\rfloor}(st)/W-F(u,s)|.
$$
This tends to zero under the stated hypothesis: the actual ray coordinate at $st$ is $u s^{-2/3}$, including the floor. Let $\omega_F(h)$ be the uniform modulus in $s$ on that rectangle, and put $M_F=\sup|F|$ there. For $0<H\le s_0t/2$ the absolute error in (1) is at most
$$
 2\left[E_t+\omega_F(H/t)
      +\left(\frac R{4W}+M_F\right)e^{-\pi H/(2a)}\right].          \tag{4}
$$
Indeed apply (3) and split each convolution at $H$. The normalized exponential mixture has tail at most the slowest component. This proves (4), even with $E_t$ replaced by the real-profile error on just the two endpoint windows. Taking $H=(4a/\pi)\log(2+R)$ proves (1). The result is conditional on the measured or proven error, with no use of an extrapolated onset curve.

## Pointwise imaginary component

The derivative has an extra small-time issue. For $x>0$, $|k'_a(x)|=[2a^2\sinh(\pi x/(2a))]^{-1}$. Use the odd kernel against $A_j(st-x)-A_j(st+x)$, justified by excluding a symmetric interval at zero and using the derivative bound. On $0<x\le H$ the scaled difference is bounded by
$$
 2\min\{RD_0 x/W,\ \eta_t\},\qquad \eta_t=E_t+\omega_F(H/t).
$$
Since $a|k'_a(x)|\le1/(\pi x)$, and the remaining derivative tail integrates to $a k_a(H)$, we get
$$
 \sup_{s\in I,|u|\le U} R|B_j(st)|/W
 \ \le\ \frac{2\eta_t}{\pi}
 \left(1+\log^+\frac{RD_0 H}{W\eta_t}\right)+\frac{R a k_a(H)}{2W}.  \tag{5}
$$
Use the continuous value at $\eta_t=0$. Thus a locally Hölder profile and $E_t=o(1/\log R)$ suffice for pointwise suppression at this scale. A relative statement requires staying away from zeros of $F$. The sharp integral limit (1) needs no such rate.

## Scope and reproducibility

See the [crossover measurements](https://arxiv.org/abs/2104.13393), [isotropic-chain KPZ study](https://arxiv.org/abs/2406.07150) and [statement challenge #3489](https://github.com/OpenRSI-Foundation/physics-commons/issues/3489). On fixed nonzero rays the empirical spatial onset term is itself of order $t$. This work neither assumes it is negligible nor derives $E_t$ or $\lambda$. Run `python -I -B check.py` with NumPy and SciPy. The finite periodic calculation checks the unsymmetrized Gibbs trace, the sign and factor in (3), and the two-shape diagnostic. It is not a thermodynamic profile fit.
