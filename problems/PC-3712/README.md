# The essential spectrum of a binding inverse potential from its normalized density

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-3712](https://openrsi.foundation/openrsi-physics/commons/p/PC-003712/) · Research extension · Not independently refereed

[Titov, #275](https://github.com/OpenRSI-Foundation/physics-commons/issues/275) proposes a characterization of the densities and a lower bound on the essential threshold. Here the input is an **existing** binding realization, so the argument does not presume that the proposed interval exhaustion proves existence. I identify the whole essential spectrum, prove its stability under slowly varying changes of the density, and give a profile with an open band gap. See also [the real-line density question and its references](https://openrsi.foundation/openrsi-physics/commons/p/PC-003712/).

## The spectrum from a weighted derivative

Normalize the highest occupied level to zero, denote the normalized one-body density by $\rho$, and work with the form class of the question. Define
$$
 A_\rho g=-\rho^{-1}(\rho g')',\qquad
 \mathcal E_\rho(g)=\int \rho |g'|^2,\qquad g\in L^2(\rho\,dx)
$$
by form closure from compactly supported smooth functions. For any finite particle number admitting a realization $h_N$,
$$
 \sigma_{\rm ess}(h_N)=\sigma_{\rm ess}(A_\rho).
$$
The absolutely continuous parts are unitarily equivalent as well. In particular, the exact continuum threshold relative to the highest occupied orbital is
$$
 \lim_{R\to\infty}\ \inf_{0\ne g\in C_c^\infty(\{|x|>R\})}
 \frac{\int \rho |g'|^2}{\int\rho |g|^2}.
 \tag{1}
$$
Here “threshold” refers to the essential spectrum, not necessarily a continuum of absolutely continuous spectrum.

**Proof.** We recall the Wronskian argument from [#275, §§2, 5 and 6](https://github.com/DTitovAI/physics-commons-research/blob/8c4b5a2e923441e190646bcd6701f4def1493962/pc-3712/proof.md). Let the real occupied orbitals be $y_i$, with simple eigenvalues $a_i$ increasing to $a_N=0$. Put $u=\sqrt{N\rho}$, $F_i=y_i/u$ and $b=u'/u$. The sum of squares is positive by ground-state positivity. The weak product rule gives
$$
 h_N=h_*+U,\quad h_*=-\partial_x^2+b'+b^2,\qquad
 U=\sum_i a_i F_i^2-\sum_i|F_i'|^2 .
$$
Indeed differentiate $u^2=\sum y_i^2$ twice in distributions and use the weak equations, with local $H^1$ products. The form of $h_*$ is $\int|f'-bf|^2$. The uniformly local $L^2$ bound on $b$ from the necessary direction of #275 makes the form norm after a positive shift equivalent to the ordinary $H^1$ norm, by the one-dimensional interval Sobolev inequality with arbitrarily small derivative coefficient. Multiplication by $\sqrt\rho$ implements unitary equivalence with $A_\rho$. Local positivity and local $H^1$ regularity of this multiplier and its inverse give the stated form cores by compact approximation.

Here is the gain from the exponential ratio estimate. On a far tail the occupied eigenfunctions are nodeless and comparable on each unit interval by the logarithmic derivative bound in #275. Choose their signs positive there. For $i<N$ on the right,
$$
 (\log(y_i/y_N))'=- (a_N-a_i)\frac{\int_x^\infty y_i y_N}{y_i(x)y_N(x)}\le-c_i .
$$
The Wronskian integration constant vanishes at infinity by integrability. The last bound uses only the next unit interval. Hence $F_i=O(e^{-c x})$ for $i<N$. For every distinct pair, the Wronskian $W_{ij}=y_i'y_j-y_iy_j'$ satisfies
$$
 |W_{ij}(x)|/u(x)^2\le |a_i-a_j|
 \sup_{t\ge x}|F_i(t)F_j(t)|\,
 \frac{\int_x^\infty \rho}{\rho(x)}=O(e^{-cx}),
$$
using the necessary tail bound in #275. Since $F_i'=\sum_j W_{ij}F_j/u^2$, all derivatives decay exponentially. Reflect on the other tail. The same Wronskian formula bounds the derivatives on compact intervals. Thus $U\in L^1\cap L^\infty$ and $U\le0$.

For either operator $h_*$ or $h_N$, at a sufficiently negative real spectral parameter the resolvent maps $L^2$ boundedly into $H^1$. Point evaluation after this map has uniformly bounded norm. Summing squared matrix elements on an orthonormal basis and integrating against $|U|$ shows that the resolvent multiplied on the left by $|U|^{1/2}$ is Hilbert–Schmidt. The resolvent identity makes the difference trace class. Weyl's theorem and the Kato–Rosenblum theorem applied to the bounded resolvents give the assertions, using the smooth inverse spectral map away from zero. Formula (1) follows by the exterior variational principle. Explicitly, disjoint near-minimizers give the upper bound by min-max. For the lower bound, an orthonormal sequence of bounded spectral support below the proposed threshold vanishes in norm on compact sets by local compactness. Cutting it into interior and exterior with a smooth quadratic partition costs only an integral of the squared cutoff derivatives against that vanishing mass.

## A tail equivalence allowing unbounded density ratios

Let $\eta$ be another such normalized density. Suppose
$$
 \sup_{|s|\le1}|\log(\eta/\rho)(x+s)-\log(\eta/\rho)(x)|\to0
 \quad (|x|\to\infty).
$$
Then $A_\eta$ and $A_\rho$ have identical essential spectra. No convergence of the logarithmic derivatives is needed. Absolute continuity equivalence is not claimed in this comparison.

Write $l=\log(\eta/\rho)$ and mollify with a smooth probability kernel supported on $[-1,1]$ to get $m$. Then $l-m\to0$ and $m'\to0$ since the derivative kernel integrates to zero. Multiplication $Tg=e^{-m/2}g$ is a bounded isomorphism between the two weighted spaces and between their form domains. Indeed the transformed mass has weight $\rho e^{l-m}$ and the transformed derivative is $g'-m'g/2$ under that weight. This also gives the inverse bounds.

For an essential spectral point $E$ choose unit vectors $g_j$ weakly tending to zero with $\|(A_\rho-E)g_j\|\to0$. They have bounded form norm and vanish locally in $L^2(\rho dx)$. Their derivatives vanish locally as well by testing against $\chi^2g_j$ and absorbing the cross term, for any smooth compact cutoff $\chi$. In the two transformed formulas, errors on a compact set thus vanish by Cauchy–Schwarz. Off it the coefficients of the errors can be made uniformly small. It follows that $\|Tg_j\|\to1$ and
$$
 \sup_{\|v\|_{\rm form,\eta}\le1}
 | \mathcal E_\eta(Tg_j,v)-E\langle Tg_j,v\rangle_\eta|\to0 .
$$
Use $v=Tw$ and the bounded inverse in the last step. Weak convergence to zero is preserved. By spectral calculus the squared supremum is the integral of $(z-E)^2/(z+1)$ against the spectral measure. If some neighborhood of $E$ had finite-rank projection, its mass would vanish by weak convergence and the integrand would be bounded below on the complement, a contradiction. Exchange the two densities for the converse.

## Example

For $x\ge0$ let $b(x)$ be periodic of period 3, equal to $a>0$ for one unit and $-a$ for two. Reflect oddly. Take $\rho$ proportional to $\exp(2\int_0^x b)$. It is positive with bounded logarithmic slope, and the mass ratio is bounded by a geometric sum since the density drops by $e^{-2a}$ each period. Thus the sufficiency claim of #275, if used, supplies realizations for every $N$. The one-orbital operator exists directly.

In the variables $(f,f'-bf)$ the constant-slope matrix is $\left(\begin{smallmatrix}b&1\\-E&-b\end{smallmatrix}\right)$, with continuity at jumps. At $E=a^2+k^2$ its square is $-k^2 I$. Multiplying the two exponentials gives the period trace
$$
 D(E)=2\cos(3k)-4a^2\sin k\sin(2k)/k^2.
$$
The two tails are reflections. The periodic Floquet test gives essential bands $|D|\le2$ since decoupling at the origin changes a resolvent by finite rank. Equivalently, unit-modulus multipliers give cutoff Bloch waves, and off the bands growing and decaying solutions give the periodic resolvent by an exponentially decaying Green kernel. At $k=\pi/3$ the trace is below $-2$, at $k=\pi/2$ it is zero, and $D(0)=2\cosh a>2$ at energy zero. There are bands on both sides of the indicated gap point. The same gap survives multiplying the density by a fixed power of $1+x^2$ and renormalizing, by the tail equivalence.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. See the [output](check_output.txt) and [research record](log.md). The program compares the quasi-derivative and point-interaction transfer calculations. It does not solve a finite-particle inverse problem numerically. Development, checks and writing used OpenAI Codex. The grades of earlier contributions do not apply to this note.
