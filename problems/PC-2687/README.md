# PC-2687 · How a delayed surface signal can replace a localized width plateau

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002687/) · Partial theoretical result for a causal, one-way coupling model.

[The experiment, supplementary discussion and Fig. S5](https://arxiv.org/pdf/2606.04897#page=23) reports a laterally extended surface contribution under external illumination. Its interference with the bulk prevents a direct intensity subtraction. Below, even with a fixed localized bulk response, the participation width can saturate, grow almost ballistically in radius or have a squared width linear in time. I derive the crossover, including the first coherent correction, and give a phase test. I have no measured transfer parameters for those samples.

## Model and output profile

Work on a large effectively unbounded face. Let $r$ be distance along it from a point of injection, and let $t$ exclude a common transit delay through the slab. A localized bulk resonance has envelope impulse response $h(t)=\mathbf1_{t\ge0}e^{-t/(2\tau)}$. Direct excitation has transverse field envelope $\sqrt{B(r)}$. Take $B\ge0$ bounded and exponentially decaying, with characteristic radius $b=b(L)$ at thickness $L$.

Also launch an outgoing cylindrical wave with speed $v$ and intensity attenuation length $\ell$. Conservation of flux across a circle with constant fractional attenuation per distance gives intensity proportional to $e^{-r/\ell}/r$ outside the source core. Use $r+a$ instead of $r$, $a>0$, as a fixed regularization. The passing pulse feeds the same local bulk impulse response at delay $r/v$. Thus the two output fields up to a common carrier are

$$
E_b=\sqrt{B(r)}h(t),\qquad
E_s=e^{i(kr+\phi)}\sqrt{A/(r+a)}\,e^{-r/(2\ell)} h(t-r/v).
$$

Here $A>0$ includes launch and conversion, and $k$ is the relative phase gradient including propagation delay. The assumed intensity attenuation includes leakage. Total emitted energy is finite, since each profile is integrable over area and time for finite $\ell,\tau$, and the cross term obeys Cauchy–Schwarz. Overall intensity can be scaled to respect an incident energy budget. Neglect surface feedback, lateral motion after conversion and velocity dispersion. This is a reduced pulse model, not a Maxwell calculation.

Allow imperfect mutual coherence through a complex normalized correlation $\gamma(r)$ with $|\gamma|\le1$. Use ensemble-mean intensity **before** forming the width. Define

$$
R=vt,\quad \alpha=1/\ell-1/(v\tau),\quad
S=\frac{A e^{-\alpha r}}{r+a}\mathbf1_{r\le R},\quad
C=2\sqrt{B S}\,\operatorname{Re}[\gamma(r)e^{i(kr+\phi)}].
$$

Then $I=e^{-t/\tau}J$ with $J=B+S+C$. Set $M_j=\int_0^\infty rJ^j dr$. With the normalization in the question $w^2=M_1^2/M_2$. In particular

$$
M_2=\int r\,[B^2+S^2+2BS+2(B+S)C+C^2]\,dr .
$$

Averaging the widths over $\phi$ would retain nonlinear effects even when the phase mean of $C$ is zero.

## Long-time laws at fixed parameters

* For $\alpha>0$ both moments converge by integrable domination with $J\le2(B+S)$. The plateau is the above quadrature with $R=\infty$, assuming nonvanishing output. It need not equal the buried-source value. For fixed $B,A,a,\gamma,k,\phi$ and then $\alpha\downarrow0$, the plateau scales as $1/[\alpha^2\log(1/(\alpha a))]$.
* For $\alpha=0$ the surface contributions alone are $A[R-a\log(1+R/a)]$ and $A^2[\log(1+R/a)+a/(R+a)-1]$. All remaining terms are integrable at infinity because of the bulk envelope. Thus $w^2\sim R^2/\log(R/a)$.
* For $\alpha=-g<0$ the outer rim dominates. Endpoint integration gives $M_1\sim A e^{gR}/g$ and $M_2\sim A^2 e^{2gR}/(2gR)$, hence $w^2\sim 2R/g$. To justify omission of cross terms here, the integral of $\sqrt{BS}$ is at most the geometric mean of the two intensity integrals, in measure $r\,dr$. Apply Hölder analogously to each mixed term in $M_2$ against the pure fourth-power field integrals. Each is relatively negligible.

The last law comes from a moving ring of fixed radial thickness. Interpreting a linear slope of $w^2$ as bulk diffusion in this regime would be incorrect. The growing $J$ near the rim does not imply gain: the full rim intensity retains $e^{-R/\ell}$.

## Crossover with a measurable interference coefficient

Fix $v,\tau$ and vary $\ell$ so $\alpha=\zeta/R$, with $\zeta$ in a bounded real interval. Other response parameters stay fixed. Write $S_0=A/(r+a)$ on the full half-line, and define $C_0$ from it by the same coherence formula. Put

$$
D_\phi=A^{-2}\int_0^\infty r[B^2+2BS_0+2(B+S_0)C_0+C_0^2]dr.
$$

Then uniformly on that interval,

$$
w^2=
\frac{R^2\left(\int_0^1 e^{-\zeta s}ds\right)^2}
{\log(R/a)-1+\int_0^1 (e^{-2\zeta s}-1)\,ds/s+D_\phi+o(1)} .
$$

Indeed $M_1/A=R\int_0^1 e^{-\zeta s}ds+O(\log R)$, whose relative error times $\log R$ vanishes. In the surface contribution to $M_2$ subtract the $\zeta=0$ answer. The remaining integral is

$$
\int_0^1\frac{s}{(s+a/R)^2}(e^{-2\zeta s}-1)ds .
$$

The exponential difference cancels the possible singularity uniformly, giving the stated limit. All mixed terms converge by exponential domination. For the positive-side plateau with $\alpha\downarrow0$ one similarly substitutes $s=\alpha r$ in the surface integrals, obtaining $M_1\sim A/\alpha$ and $M_2=A^2\log(1/(\alpha a))+O(1)$. These estimates allow arbitrary bounded spatial variation of coherence independent of the limiting parameter.

At the critical scale the leading radius law is independent of the overlap phase, yet the first additive correction to the denominator is phase sensitive. In particular

$$
D_\phi-D_{\phi+\pi}=\frac4{A^2}\int_0^\infty r(B+S_0)C_0\,dr .
$$

Only the interference term odd under a sign flip appears in this difference.

## Test with coherent control

If two calibrated launch channels independently control the direct and surface drives without changing their envelopes, record linear intensities on the same sample at four relative phases. With $Q=\sqrt{BS}\,\gamma e^{ikr}$ one has

$$
e^{t/\tau}(I_0-I_\pi+i[I_{3\pi/2}-I_{\pi/2}])/4=Q .
$$

The phase mean gives $B+S$. A separate surface-off measurement gives $B$ if the direct drive stays fixed. This reconstructs all terms including $C^2$ before evaluating $w^2$. One can then test the arrival line $r=vt$, the decay at fixed radius and the exponential slope of $(r+a)S$ independently. A phase change applied to the entire external source would not implement this test. Finite aperture, a range of bulk lifetimes and repeated feedback between faces could change all three asymptotes. Experimental separation and microscopic identification of the coupling remain open.

Run `python -I -B -X utf8 check.py` for [finite quadratures](check_output.txt) of the phase inversion, crossover correction, rim law and positive-side saturation.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
