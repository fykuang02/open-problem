# PC-6274 · Signed resonance contributions and spectral constraints in odd FPUT chains

I decompose actual fixed-end upper-band transfer at finite times. At $N=1024$, $\tau=6$ and phase seed 27, the **whole remainder after one elimination** is negative in both chains. For the quintic chain the filtered second level is only $-0.06350$, its endpoint $-0.00599$, and the remaining third and higher levels contribute $-0.10425$, all relative to $U$. The net remainder can change sign with resolution. I give a support theorem and test the role of force–velocity correlation over eight phase seeds.

**Partial result.** The computations stop at $t=128$, well before equipartition. They do not identify the fractions at the crossing or explain the two reported exponents. The comparison targets [PC-6274](https://openrsi.foundation/openrsi-physics/commons/p/PC-006274/) and [Fu et al., Fig. 1(c) and discussion on pp. 8–9](https://arxiv.org/pdf/2603.23347). The [earlier study, Figs. 1–2](https://arxiv.org/pdf/1811.05697) discusses the small peaks in the momentum spectrum, including a cubic example at energy density 0.003. I use the stated fixed-end convention with $N$ bonds and do not transfer fitted linewidths between models.

## 1. A signed budget at the actual averaging time

Scale lengths and momenta by $\sqrt\varepsilon$, write $r$ for scaled stretches and $\lambda=\varepsilon^{(n-2)/2}$, $n=3,5$. Let $C$ be the orthonormal bond cosine transform with modes $\sqrt{2/N}\cos(\pi j(l+1/2)/N)$ for $1\le j<N$. Drop the constant mode. In $x=Cr$, $y_j=\dot x_j/\omega_j$ and $\omega_j=2\sin(\pi j/(2N))$, put
$$
 f=C(r^{n-1}),\qquad g_j=\lambda\omega_j f_j,\qquad
 \dot x_j=\omega_j y_j,\qquad \dot y_j=-\omega_j x_j-g_j .
$$
This follows by diagonalizing the bond Laplacian. The $y_j$ are the sine-transformed momenta. Write $H=\{N/2,\ldots,N-1\}$ for even $N$, $E_H=\sum_H(x_j^2+y_j^2)/(2N)$, $E_{\rm har}$ for the full harmonic sum. Denote time averages over $[\mu t,t]$ by a bar and put
$$
 W(s)=\min(1,(t-s)/[(1-\mu)t]),\qquad L=\int_0^t W(s)\,ds=(1+\mu)t/2 .
$$
For any differentiable observable $P$ along the trajectory, $\overline P-P(0)=\int_0^t W\dot P\,ds$. In particular the initially empty upper band has
$$
 U=\overline E_H=\int_0^t W A_1\,ds,\qquad A_1=-\sum_H y_j g_j/N .              \tag{1}
$$
Let $d$ be the entropy effective count divided by $|H|$, computed *after* the energy average. Then $\xi=2dU/\overline E_{\rm har}$. At the specified crossing,
$$
 \frac{1}{T_{\rm eq}}=2(1+\mu)\frac{d}{\overline E_{\rm har}}\ b,\qquad b=U/L . \tag{2}
$$
These identities hold per trajectory. Ensemble averaging before thresholding must retain the products and ratios appropriate to that convention.

### Separating orders without a small-divisor cutoff

Split the observable generator as $L_0+B$ with $B=-\sum g_j\partial_{y_j}$, and denote the harmonic evolution of an observable by $S_a$. For a chosen resolution time $\tau$ define
$$
 R A=\frac1\tau\int_0^\tau(1-a/\tau)(S_a+S_{-a})A\,da,\quad
 Q A=-\frac12\int_0^\tau(1-a/\tau)^2(S_a-S_{-a})A\,da.
$$
For a harmonic monomial of signed frequency mismatch $\Delta$, $R$ multiplies by $\operatorname{sinc}^2(\tau\Delta/2)$ with $\operatorname{sinc}(z)=\sin(z)/z$. The multiplier of $Q$ is $(1-R(\Delta))/(i\Delta)$, zero at zero. Thus $L_0 Q=1-R$ by integration by parts. Define recursively
$$
 A_{l+1}=-B Q A_l .
$$
The exact identity after $p$ eliminations is
$$
 U=\sum_{l=1}^p\left[
       \int_0^t W R A_l\,ds+\overline{Q A_l}-(Q A_l)(0)
    \right]+\int_0^t W A_{p+1}\,ds .                                    \tag{3}
$$
Indeed $A_l=R A_l+(d/ds)Q A_l+A_{l+1}$ along the *nonlinear* trajectory. All terms in (3) can be computed from that trajectory. $A_l$ is homogeneous of degree $2+l(n-2)$ with prefactor $\lambda^l$. One insertion replaces a single variable by an $(n-1)$-fold product. The signed mismatches include every sign choice from the harmonic rotations and the spatial indices are those of the fixed-end cosine products. For example $A_2$ includes the regularized detuning denominator of the eliminated vertex, and $R A_2$ filters the total mismatch of its four or eight legs.

These are finite-resolution contributions to the bare harmonic observable. They depend on $\tau$ and include interference and repeated indices. There is no uniqueness claim for a dressed normal form. $R A_1$ can be substantial for the cubic model despite the absence of nonzero exact triads, by near-resonance and off-shell leakage. For strict triads the fixed-end selection rule gives signed spatial addition modulo $2N$, while $2|\sin(\pi j/(2N))|$ obeys the strict two-step chord triangle inequality away from zero legs. For $\tau<\infty$ the filter admits nonzero mismatch. The last term in (3) is unfiltered and its inputs contain all the nonlinear history.

## 2. Why the order of the vertex can mislead about the power of energy

Let $M=\lfloor N/10\rfloor$, $p_0=\lceil (N/(2M)-1)/(n-2)\rceil$. Assume $[1+p_0(n-2)]M<N$, true for all sizes below. Initialize modes $1,\ldots,M$ with equal nonzero harmonic energies and independent uniform phases, rescaling by one common analytic factor to fix the full energy. For **fixed** $N,t>0$ (fixed size and positive observation time) and $\mu<1$,
$$
 U\sim c(t,\mu)\lambda^{2p_0},\qquad c(t,\mu)>0\quad\text{almost surely}.      \tag{4}
$$
Every term at level $l$ in (3) is $O(\lambda^{\max(l,2p_0)})$ at fixed $\tau$. In particular the initial energy powers for these grids are $\varepsilon^5$ and $\varepsilon^6$, respectively. Here $5M<N/2$ matters for the cubic chain.

To prove this, expand the polynomial ODE around zero coupling on the fixed interval. Analytic dependence follows from local analytic flow and a finite covering of the bounded harmonic orbit. The common rescaling is analytic by the implicit function theorem at unit amplitude. A term of order $k$ in a single mode has support at most $[1+k(n-2)]M$: each nonlinear vertex replaces one leaf by $n-1$ leaves. Equivalently use the cosine product formula and harmonic Duhamel iteration. The maximum reachable index cannot increase under folding. Rescaling corrections spend powers without extending support.

For the sharp lower statement take $J=[1+p_0(n-2)]M$. A contribution at order $p_0$ to $x_J$ must use every leaf at index $M$, all adding, with no folding. At each intermediate order $k$ the largest-index coefficient starts with a nonzero term of sign $(-1)^k$ times a positive constant times $x_M(0,0)^{1+k(n-2)}s^{2k}$, where $x_M(0,0)$ denotes time and coupling zero. Indeed $\ddot x_j=-\omega_j^2(x_j+\lambda f_j)$ and every maximal-index product has positive cosine coefficient. The signs from the previous orders multiply to $(-1)^{k-1}$, and double integration adds two time powers. The harmonic restoring term cannot affect this lowest power. The initial stretch coefficient at $M$ is almost surely nonzero. Analyticity of the leading solution in time gives strictly positive integrated squared amplitude on any nondegenerate subinterval, proving (4).

For the level bound, start from the two upper-mode factors of $E_H$. Harmonic rotation never changes an index. Product differentiation assigns each insertion of $B$ to one of the two descendant trees. To survive the initial band constraint, each tree needs at least $p_0$ vertices, counting both the explicit eliminations and the expansion of the state at the observation time. The same applies under the fixed time integrals. This proves the stated bound. Up to $2p_0$ successive levels may therefore compete at the same first allowed power. A numerically large third contribution to a tiny quintic transfer need not signal a dominant eleven-wave relaxation rate. Nothing in this argument is uniform at $T_{\rm eq}$.

## 3. What the line shape constrains

Use the real inner product $(a,b)_W=\int_0^t W\sum_H a_j b_j\,ds/(NL)$. Set
$$
 X=(x,x)_W,\quad Y=(y,y)_W,\quad Z=(x,y)_W,\quad
 A=(x,g)_W,\quad D=(g,g)_W,\quad
 \delta=A/X,\quad \sigma^2=D/X-\delta^2 .
$$
From (1), $b=-(y,g)_W$. Project $g$ and $y$ perpendicular to $x$. Cauchy–Schwarz gives the exact budget
$$
 b=-Z\delta+\chi\,\sigma\sqrt{XY-Z^2},\qquad |\chi|\le1,                    \tag{5}
$$
where $\chi$ is minus the normalized inner product of the two residuals. A zero residual gives zero second term. This bound is sharp given only the displayed Gram entries, by taking parallel residuals. That algebraic saturation need not be realizable by the chain. Also $Z$ can be checked from $\sum_H\overline{x_j^2}/(2\omega_j NL)$ since the band starts empty.

There is a spectral interpretation with precise window qualifications. On mode $j$,
$$
 \mathcal D_j=(-\partial_s^2-\omega_j^2)/\omega_j,\qquad \mathcal D_j x_j=g_j .
$$
With unitary temporal Fourier convention the natural detuning is $(\nu^2-\omega_j^2)/\omega_j$. For a smooth compactly supported taper $w$,
$$
 \mathcal D_j(w x_j)=w g_j-(2w'\dot x_j+w''x_j)/\omega_j .
$$
Thus the zeroth through third detuning moments of the tapered stretch power are integrals of $(w x_j)^2$, $(w x_j)h_j$, $h_j^2$, and $(|\dot h_j|^2-\omega_j^2 h_j^2)/\omega_j$, with $h_j=\mathcal D_j(w x_j)$. This is Parseval followed by integration by parts. Removing all terms containing derivatives of the taper and weighting the remaining local densities by $W$ gives $X,A,D$ and
$$
 F_3=\frac1{NL}\int W\sum_H \lambda^2\omega_j(\dot f_j^2-\omega_j^2 f_j^2)\,ds .
$$
The code prints $\delta,\sigma$ and $(F_3/X-3\delta D/X+2\delta^3)/\sigma^3$. These are local moment diagnostics. They include sidebands, and the cubic combination need not coincide with skewness of a positive windowed spectrum. They are defined by the local formulas even for nonsmooth $W$. No differentiation of $\sqrt W$ is needed.

For a separate direct check, the code measures wing imbalance in the **momentum** power. Time reversal with a symmetric taper leaves each such power unchanged while reversing the directed instantaneous work integrated against that taper. Hence power alone does not determine general signed work. This symmetry argument does not imply that the reversed sample has the prescribed preparation. Equation (5) quantifies the phase information that must be modeled in the prepared samples. Equation (2) then requires the entropy factor and the total harmonic energy as well.

## 4. Numerical test

I fixed $\mu=1/2$, $t=128$ and $\tau=6$ unless stated. These choices are diagnostics. The displayed tables use seed 27. The endpoint test on 8192 sites uses eight common seeds (27–34) across energies, and the 1024-site checks include a second phase sample. They do not reproduce the ensemble average of 60 phases in the reference plot. The grid samples energy densities of order $10^{-3}$ and the four reported lengths. No exact reconstruction of the original abscissas or floating-point initial data is assumed.

At $N=1024$, $\varepsilon=0.003$, the signed terms of (3) for $p=2$, divided by $U$, are

| $n$ | $U$ | $R A_1$ | boundary 1 | $R A_2$ | boundary 2 | third and higher |
|---|---:|---:|---:|---:|---:|---:|
| 3 | $4.156\,10^{-3}$ | 1.22823 | 0.21215 | −0.40576 | −0.02279 | −0.01182 |
| 5 | $9.324\,10^{-12}$ | 1.05706 | 0.11670 | −0.06350 | −0.00599 | −0.10425 |

The whole remainder, represented by the unfiltered $A_2$ integral, was also computed directly, giving −0.44036 and −0.17374 in units of $U$. The remaining third and higher levels together, represented by the unfiltered $A_3$ integral, are inferred by subtracting the two second-level terms from that direct integral. The entries are the three-, four- and five-leg terms for the cubic chain and five-, eight- and eleven-leg terms for the quintic, with endpoint terms shown separately. Doubling $\tau$ changes the first filtered contribution to 1.55837 and 1.01832, and the net remainders after one elimination to −1.17156 and −0.34199. Thus signed terms can cancel strongly and their numerical fractions depend on resolution. A positive branching interpretation already fails for these windows. At $\tau=3$ the quintic net remainder is **positive**, about 0.00198. The signs at $\tau=6$ should only be assigned to the stated filter, seed and time.

At $N=8192$, the net remainder entry below uses the first elimination, $(U-\int W R A_1-\overline{Q A_1}+(Q A_1)(0))/U$. Wing columns here use the upper band slice near its lower edge.

| $n$ | $\varepsilon$ | $\xi$ | net remainder | $\sigma$ | $\chi$ | upper wing |
|---|---:|---:|---:|---:|---:|---:|
| 3 | .0015 | $4.13\,10^{-4}$ | −.492 | .284 | .143 | .965 |
| 3 | .0030 | $2.66\,10^{-3}$ | −.590 | .372 | .080 | .872 |
| 3 | .0050 | $8.19\,10^{-3}$ | −.602 | .428 | .056 | .740 |
| 5 | .0015 | $5.88\,10^{-14}$ | −.216 | .294 | .079 | .628 |
| 5 | .0030 | $2.15\,10^{-11}$ | −.254 | .270 | .147 | .620 |
| 5 | .0050 | $3.28\,10^{-9}$ | −.316 | .272 | .205 | .594 |

For seed 27, the cubic chain the moment spread increases by about 51% as the residual force–velocity correlation falls by a factor of 2.5. In the quintic chain the correlation instead increases by a factor of 2.6 with relatively little change in spread. At $N=1024$ the quintic upper wing changes sign with the phase seed. Its absolute power is tiny. There is no evidence here of a universal wing imbalance.

For a concrete null test keep the measured $X,Y,Z,\delta,\sigma$ at each energy but hold $\chi$ at its value at 0.003 in (5). Compare the log secants between .0015 and .0050 at fixed $t$. The entries are exponents of the indicated quantities versus energy, using the same realization at both ends.

| $n$ | $b$ | filtered first divided by $L$ | frozen $\chi$ | upper bound $\chi=1$ | $\xi$ |
|---|---:|---:|---:|---:|---:|
| 3 | 2.218 | 2.273 | 3.109 | 2.992 | 2.481 |
| 5 | 8.448 | 8.505 | 7.617 | 7.674 | 9.078 |

The tables above illustrate seed 27. In the new eight-seed test, the shift (frozen minus measured early exponent) ranges from +0.770 to +0.923 for the cubic chain, with mean +0.868 and sample SD 0.051. For the quintic chain it ranges from −0.832 to −0.147, with mean −0.472 and sample SD 0.279. The ratio $\chi(.005)/\chi(.0015)$ for the quintic runs ranges from 1.195 to 2.595 with mean 1.830 and sample SD 0.585. Seed 27 gives both the greatest quintic rise and the largest absolute quintic shift. These are sample spreads across the eight specified seeds. They do not quantify uncertainty from time or filter choice. This test uses more information than a width alone. The secants concern early growth, and cannot be compared as estimates of $-d\log T_{\rm eq}/d\log\varepsilon$. In particular the numerical proximity of 2.273 to 2.308 is insufficient evidence. The latter asks for the **crossing** with the factor in (2). To attribute the quoted 2.308 and 3.426 one still needs trajectories through the crossing, control of the well, sampling uncertainty, resolution stability and a model for $\chi$ or the corresponding higher-order phase correlations. These data do not exclude a later regime of positive effective rates.

## 5. Reproducibility and independent checks

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The code advances stretches and momenta by a symmetric fourth-order composition of three Verlet steps. Time step $1/16$ and sampling interval $1/2$ are halved together in the refinement rows. It solves for the initial amplitude using the **full** energy. It records the smallest physical stretch at internal substep ends and initial time. These samples stay above −0.36, comfortably inside the local well bounded below by −1. This is a numerical check, without a rigorous enclosure between samples. The maximum sampled full-energy error is below $6\times10^{-7}$ in scaled units. Integrated raw work agrees with upper energy to relative error below $2.1\times10^{-4}$. The two $N=1024$ refined direct remainder fractions differ from the coarse ones by less than $5\times10^{-5}$. Such errors are separate from finite-time, phase and filter choices.

The harmonic shifts for the first elimination use Gauss–Legendre quadrature on each half. For the two eliminations the code fits the two multipliers on a uniform time grid over the frequency range $|\Delta|\le 2(2n-2)$, testing an interlaced grid separately. This enables reuse of the rotations at $a+b$ in the second step. In detail, suppressing the factor $-1/N$, the gradient of $A_1$ in $(y,x)$ at harmonic shift $c=a+b$ is
$$
 m_1=\lambda\omega\,\mathbf1_H f,\qquad
 m_2=\lambda C[(n-1)r^{n-2} C^T(\mathbf1_H\omega y)] .
$$
The direction after shift $a$ arising from the nonlinear kick at $b$ is $(-\cos(a\omega)g(b),-\sin(a\omega)g(b))$ in the same ordering. Moving the trigonometric factors to $c$ and $b$ by angle subtraction turns the sum over $a$ into two matrix products. This is the implementation in the second-order routine, with the two powers of $\lambda$ pulled outside. An independent nested Gauss rule at the last sample uses the tangent directly at each shift. The two filtered second outputs agree in relative vector norm to better than $10^{-10}$ there. The primary independent time-integrated check compares direct $A_2$ against the first elimination.

Momentum traces use Hann weights and fourfold zero padding. For each mode use linear interpolation of power on a grid spaced by $2\pi/(4t)$ relative to the harmonic frequency. Find a local center as the maximum among offsets −4 through 4 on that grid. Integrate by summing the next wing bins at distances 4 through 10 from the selected center, and form (right minus left)/(right plus left) after summing powers over each mode slice $j/N$ approximately in $[.065,.09)$ or $[.50,.55)$. This convention can reflect satellites, transient forced motion or center clipping as well as line asymmetry. It has no intrinsic lifetime interpretation.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
