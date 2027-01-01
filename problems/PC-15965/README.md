# A loss threshold for symmetric sound-speed slopes and a low-frequency crossover

How much of the slope anomaly can come from changing relaxation rates alone? Within the standard, scale-free tunneling ensemble I obtain two tests. First, **equal and opposite secants require appreciable dissipation already in the cold window**. For a cold decade its mean relaxation loss must be at least 0.299 of the plateau, even with an arbitrary mixture of rates satisfying the growth bound below. Second, a linear plus cubic rate can make opposite slopes of equal size at sufficiently low frequency. The peak then approaches a nonzero temperature while the loss is already on its plateau. Published silica parameters put a specific kHz window outside this mechanism.

## Assumptions and reduction

Use [Fefferman, Pohl, Zehnder and Parpia, Supplement, Eqs. (1)–(8)](https://parpia.lassp.cornell.edu/sites/parpia/files/publications/Pub149a.pdf) in the weak-drive regime. We work in the acoustic approximation $\hbar\omega\ll k_BT$, retaining the resonant velocity shift $C\log(T/T_{\rm ref})$ and neglecting resonant loss. Exclude backgrounds or subtract them beforehand. Let $x=E/(k_BT)>0$ have probability density $\tfrac12\operatorname{sech}^2(x/2)$. The relaxation rate is $r\Gamma(T,x)$, with $r=(\Delta_0/E)^2$. Additional classes may have different positive $\Gamma$, with arbitrary fixed weights proportional to their contributions to $C$. Require finite mean $\log(1+\Gamma/\omega)$ and, **at fixed scaled energy** and class, differentiability and
$$
0\le p=\partial_{\log T}\log\Gamma\le 3 .
$$
The tunneling distribution within each class remains flat in asymmetry and in log tunnel splitting, with the ideal integral $0<r<1$.

Write $z=r\Gamma/\omega$, $h=z^2/(1+z^2)$, $j=z/(1+z^2)$. In units of $C$, the complex relaxation integral is the class and $x$ average of
$$
\int_0^1\sqrt{1-r}\,[h(z)+i j(z)]\,\frac{dr}{r}.
$$
Its real part enters fractional sound velocity with factor $-1/2$, its imaginary part gives loss. The primitives in $\log r$ are $\tfrac12\log(1+z^2)$ and $\arctan z$. Integration by parts eliminates the singular weight and gives a probability density $1/(2\sqrt{1-r})$ for $r$ in the resulting expressions. Both boundary terms vanish. Denote joint expectation with this new law by brackets. Thus, up to an additive constant at fixed frequency, the observables are
$$
V=\frac{\delta v}{v_0 C}=\log(T/T_{\rm ref})-\tfrac14\langle\log(1+z^2)\rangle,\qquad
s=\partial_{\log T}V=1-\tfrac12\langle p h\rangle,\qquad
q=\frac{Q^{-1}_{\rm rel}}{\pi C/2}=\langle g(z)\rangle,\quad g(z)=\tfrac2\pi\arctan z .
$$
The derivative is dominated by the growth hypothesis. In particular $-1/2\le s\le1$. Neither a narrow thermal-energy approximation nor a fixed rate prefactor is needed.

## A finite-window inequality

Use bars for uniform averages over $\log T$ in a window of length $L=\log(T_2/T_1)$. Then $\bar s$ is a secant. The following bound does not require a fit to the rate distribution:
$$
\boxed{\left|2(1-\bar s)-\overline{\langle p\,g\rangle}\right|\le\frac{\beta}{L},
\qquad\beta=\frac{2G}{\pi}-\frac{\log2}{2}=0.2365482\ldots}
$$
Here $G=\int_0^1(\arctan z)\,dz/z$ is Catalan's constant. In fact the primitive
$B(y)=\int_0^y (g-h)\,dz/z$ lies in $[0,\beta]$. To see the sign, put $\theta=\arctan z$. Then $2\theta/\pi-\sin^2\theta$ is concave on $[0,\pi/4]$ with zero endpoints, and changes sign by reflection about $\pi/4$. Equivalently the integrand in log coordinates is odd, so $B$ peaks at 1 and returns to zero. Integrating $\partial_{\log T}B(z)=p(g-h)$ proves the bound. This cancellation controls the difference through two endpoints even across many separate crossovers.

Consequently $3\bar q\ge2(1-\bar s)-\beta/L$. Suppose a positive cold secant and a negative warm one have absolute ratio $R=|\bar s_{\rm warm}|/\bar s_{\rm cold}$. Since $\bar s_{\rm cold}\le1/(2R)$,
$$
\bar q_{\rm cold}\ \ge\ \frac{2-1/R-\beta/L_{\rm cold}}3.
$$
For pure cubic rates the first boxed bound holds with $\overline{\langle p\,g\rangle}=3\bar q$, giving a two-sided prediction. For $R=1$ the decade floor is $0.299089\ldots$. All tests concern secants, not regression slopes with arbitrary sampling. The plateau scale $\pi C/2$ should be obtained independently.

## A constructive frequency crossover

Adopt the published phenomenological interaction and one-phonon rates
$$
\Gamma=bT+aT^3 f(x),\qquad f(x)=x^3\coth(x/2),\qquad a,b>0 .
$$
Use $T_0=\sqrt{b/a}$, $t=T/T_0$, $w=\omega/(bT_0)$. Then
$$
z=rt(1+t^2 f)/w,\qquad p=1+2t^2 f/(1+t^2 f).
$$
Both $p$ and $h$ increase strictly in $t$ almost surely. Therefore the slope decreases strictly from 1 to $-1/2$ and the peak is unique. Within this scaling model the following conclusions use bounded convergence in the reduced integrals.

* For $w\ll t\ll1$ along $w\to0$, $p\to1$ and $h\to1$, so $(s,q)\to(1/2,1)$. For $t\gg\max(1,w^{1/3})$, $(s,q)\to(-1/2,1)$. The two nearly symmetric slopes are both on a loss plateau. At still lower $t\ll w$ for small $w$ the model ultimately recovers $(1,0)$, subject to the acoustic approximation.
* For $w\gg1$ and $t\ll w^{1/3}$, $(s,q)\to(1,0)$. With a warm window beyond $w^{1/3}$ this gives the usual $2:-1$ ratio.
* The peak position as $w\to0$ tends to the unique $t_*>0$ with $\langle(1+t_*^2 f)^{-1}\rangle=1/2$. As $w\to\infty$, $t_{\max}/w^{1/3}$ tends to the unique $u_*>0$ with $\langle h(r u_*^3 f)\rangle=2/3$. These root limits follow by bracketing between two fixed test arguments on either side of the limiting root. Numerical quadrature gives approximately 0.650 and 1.304, respectively.

These are scale-separation limits of the acoustic formula. In an experiment vary frequency only within the range of linear response, near-equilibrium TLS kinetics and $\hbar\omega\ll k_BT$. The large-$w$ limit at fixed material constants cannot literally be extrapolated to infinite frequency.

## Why the low-frequency mechanism fails a kHz test

For a specified cold window one can do better than the generic inequality. Since $h(z)\le z/2$ and $\partial_{\log T}z=pz$,
$$
\bar s\ge1-\frac{\langle z(T_2)-z(T_1)\rangle}{4L}
=1-\frac{b(T_2-T_1)+a(\pi^4/8)(T_2^3-T_1^3)}{6\omega L}.
$$
Indeed $\langle r\rangle=2/3$ and $\langle f\rangle=\int_0^\infty x^3/\sinh x\,dx=\pi^4/8$ by the odd exponential series.

Take the **unmodified distribution** parameters $a=9.0\times10^7\ {\rm K}^{-3}{\rm s}^{-1}$ and $b=10^5\ {\rm K}^{-1}{\rm s}^{-1}$ in [Fefferman et al., PRL 100, 195501, Fig. 3 and p. 3](https://parpia.lassp.cornell.edu/sites/parpia/files/publications/Pub149.pdf). They give $T_0=33.3$ mK and $bT_0/(2\pi)=530.5$ Hz. At 1.03, 3.74 and 14 kHz, **choosing** a 4–12 mK cold interval, the last bound implies $R<0.533,0.509,0.503$ respectively against any negative warm secant. These bounds use their rate parameters, not digitized slopes or their alternative TLS distribution. The paper already reports little effect of the extra rate on sound velocity in that frequency range. The quantitative ceiling and the different low-frequency limit locate the obstruction.

## Sensitivity to the published distribution change

The same experiment also considered the factor $(1-r)^\mu$ multiplying the distribution, $\mu>-1/2$ (Supplement, Eq. 9). Within this family the resonant coefficient in units of $C$ becomes $\alpha=1/(1+2\mu)$. The integration by parts replaces the probability law of $r$ by $(\mu+1/2)(1-r)^{\mu-1/2}\,dr$. Thus replace 1 in $s=1-\langle ph\rangle/2$ by $\alpha$, keeping the same plateau and endpoint constant. In particular
$$
\bar s_{\rm cold}\ge\alpha-\frac{D}{1.5+\mu},\qquad
D=\frac{b(T_2-T_1)+a(\pi^4/8)(T_2^3-T_1^3)}{4\omega L}.
$$
This uses $\langle r\rangle=1/(1.5+\mu)$. For the paper's **Fig. 4** choice $a=6.0\times10^7$ in the same units, $b=10^5$, $\mu=0.09$, at 1.03 kHz and the same selected 4–12 mK interval, the cold floor is 0.80288 and the warm magnitude is at most $1.5-\alpha$, giving $R<0.813$. Exact symmetry requires $2\alpha-1.5-D/(1.5+\mu)\le0$. At fixed Fig. 4 rates this implies $\mu>0.148$ because the left side is still positive there and decreases throughout $\mu>-1/2$ (here $D<0.071$). This is a necessary condition only. It does not contradict an approximate fit over different or wider temperature intervals.

## Attribution and limits

[Yu and Carruzzo](https://arxiv.org/pdf/2101.02787#page=18) describe the puzzle. [Zhou](https://arxiv.org/abs/1608.02623) and [the interacting TLS study, Sec. III.3](https://arxiv.org/pdf/2002.02877) discuss other mechanisms. [Qingyun Qian, #9862](https://github.com/OpenRSI-Foundation/physics-commons/issues/9862) also proposes joint tests using slopes, loss and frequency, with a correlated strain derivative of the tunnel amplitude. The present derivation leaves that amplitude strain-independent and constrains the full class of rate changes specified above. It does not validate the earlier ansatz. The two-rate model is from Fefferman et al. Its linear term is phenomenological. The analysis neither derives its microscopic strength nor explains the observed weak-drive kHz anomaly or the drive-amplitude dependence. A changed defect distribution, correlations with $r$, finite tunnel cutoffs, saturation or altered resonant response can evade the test.

## Research record

[PC-15965](https://openrsi.foundation/openrsi-physics/commons/p/PC-015965/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy compares the original Debye kernels with the transformed formulas, locates the peak in both limits and tests the bounds at three experimental frequencies. The numerical slopes are model evaluations.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
