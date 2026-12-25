# PC-90766 · A bridge between the spin-transfer and Drude milestones

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090766/) and [proposal #5813](https://github.com/OpenRSI-Foundation/physics-commons/issues/5813). **Milestone 2 implies milestone 1.** In fact the spin Drude weight vanishes if and only if the transfer variance is sublinear. I also give a quantitative comparison and reduce the full variance law to one sequence of finite positive spectral filters. I do not establish any milestone on its own.

## Equivalence without positive real-space spin correlations

Take the thermodynamic limit first. Put $I_x(t)=\int_0^t j_x(s)\,ds$, $b_r(t)=\omega(I_r(t)I_0(t))$ and
$$
 V(t)=b_0(t)=\langle Q_t^2\rangle,\qquad
 B_t(k)=\sum_r e^{ikr} b_r(t),\qquad M_2(t)=\sum_r r^2 S(r,t).
$$
All spatial Fourier sums here are absolutely convergent at each fixed time. In detail, for $T\ge1$ and $|r|>cT$ one has $|b_r(T)|\le C T^3 e^{-c'|r|}$ with constants independent of $r,T$ for sufficiently large $c$. Evolve each current inside a separate box of radius $\lfloor|r|/3\rfloor$. The truncated traces factor and vanish. The cut-edge estimate derived below gives operator error bounded by a constant times $T\exp(vT-|r|/3)$ for either current before integration. The same argument applies to the local spin and to unequal times. In particular the tail after multiplication by any fixed power of $r$ is exponentially small in $T$.

Write $\|A\|_k^2=\sum_r e^{ikr}\omega(\tau_r(A)^\dagger A)$, with $\tau_r$ a space translation. For centered operators used here this is the limit of the squared trace norm of $N^{-1/2}\sum_{x=1}^N e^{-ikx}\tau_x(A)$ in the trace Hilbert space. Therefore it gives a seminorm, invariant under time evolution. In particular $B_t(k)=\|I_0(t)\|_k^2\ge0$, and $V(t)$ is its Brillouin-zone average with measure $dk/(2\pi)$. The static current has squared seminorm $1/8$ at every momentum by Pauli orthogonality. The spin density has squared seminorm $\chi=1/4$. Its discrete continuity equation gives
$$
 0\le B_t(k)\le t^2/8,\qquad
 4\sin^2(k/2)B_t(k)=\|S^z_0(t)-S^z_0\|_k^2\le 4\chi=1 .
$$
At $k=0$ the integrated spatial current correlation gives $B_t(0)=M_2(t)$ by the identity in milestone 1. Equivalently the right side of the equality just displayed is $2(\chi-\sum_r S(r,t)\cos(kr))$, so taking the limit gives the same result. The Cesàro limit in the question yields $M_2(t)/t^2\to\mathcal D_{\mathrm w}$ by one further integration.

**First implication.** Trace Cauchy–Schwarz gives $|b_r(t)|\le V(t)$. Summing inside the cone and bounding the tail gives
$$
 0\le M_2(t)\le(2ct+1)V(t)+O(e^{-c''t}).
$$
Thus $V(t)=o(t)$ implies milestone 1. Even $\liminf V(t)/t=0$ suffices. In particular the upper half of milestone 2 alone suffices. This avoids bounding a signed second moment by treating $S$ as a probability density.

**Reverse implication.** For fixed $T\ge1$ write $t=qT+r$ with $0\le r<T$. The triangle inequality and time invariance give
$$
 \sqrt{B_t(k)}\le q\sqrt{B_T(k)}+r/\sqrt8 .
$$
For each real $u$, continuity at fixed $T$ gives
$\limsup_{t\to\infty}\sqrt{B_t(u/t)}/t\le\sqrt{M_2(T)}/T$.
Under milestone 1 let $T\to\infty$. The expression
$$
 V(t)/t=\int_{-\pi t}^{\pi t}\frac{B_t(u/t)}{t^2}\,\frac{du}{2\pi}
$$
then tends to zero by domination by $\min(1/8,\pi^2/(4u^2))$. No uniform large-time approximation of the spin profile has been assumed. More generally, if the Drude weight is $d$, the pointwise upper limit of the integrand before the measure is at most $\min(d,1/u^2)$ by the same block argument and the small-angle limit. Applying the upper Fatou inequality with this integrable domination and using the first implication gives
$$
 \frac{d}{2c}\le\liminf_{t\to\infty}\frac{V(t)}t
 \le\limsup_{t\to\infty}\frac{V(t)}t\le\frac{2\sqrt d}{\pi}.
$$
Here $c$ is any sufficiently large cone velocity as used in the tail estimate.

**Finite-scale bound.** Uniformly for $1\le T\le t$ one has
$$
 V(t)\le C\left(t\frac{\sqrt{M_2(T)}}{T}+\sqrt{tT}\right).
$$
Indeed $B_T$ is real even. Truncate its Fourier series to $|r|\le cT$. The resulting trigonometric polynomial has supremum norm $O(T^2)$ and second derivative $O(T^4)$. For the derivative estimate multiply a polynomial of frequencies $[-n,n]$ by $z^n$ on the unit circle to obtain an ordinary polynomial of degree at most $2n$. The maximum principle inside and the reversed polynomial outside bound its modulus on any circle of radius $1/n$ centered on a unit point by $e^2$ times its unit-circle supremum. Cauchy's estimates and differentiation after removing $z^n$ give the asserted $O(n^2)$ factor. The omitted tail and its second derivative are exponentially small. Consequently $B_T(k)\le M_2(T)+C T^4 k^2$.

Use the block inequality to bound $B_t(k)$ by a constant times $a^2+t^2T^2 k^2$, where $a=t\sqrt{M_2(T)}/T+T$. Integrate up to $\kappa=1/(a+\sqrt{tT})$ and use $O(k^{-2})$ beyond it. The answer is $O(a^2\kappa+t^2T^2\kappa^3+1/\kappa)$, proving the bound. For example $M_2(T)=O(T)$ implies $V(t)=O(t^{3/4})$ by taking $T=\sqrt t$. This still falls short of milestone 2.

## A separate finite-box criterion for the full constant

Use the Hamiltonian, trace and central current $j$ of the question. On the $2L$-site operator space with normalized trace inner product put $\mathcal H_L=[H_L,\cdot]$. Define
$$
 A_L(s)=\left\langle j,\frac{s^2}{s^2+\mathcal H_L^2}j\right\rangle,\qquad
 h=(2+\Delta)/4,\qquad v=6 e h,\qquad
 L_n=\lceil 8(v+1)n\log(n+1)\rceil+2 .
$$
Here $e$ is Euler's number and $\log$ is natural. My criterion for the law in the problem is precisely
$$
 \lim_{n\to\infty} n^{3/2} A_{L_n}(1/n)=\frac{\sqrt{D(\Delta)}}{8}. \tag{1}
$$
In particular the left side involves one positive definite linear solve per size. Its condition number is at most $1+4n^2(2L_n-1)^2 h^2$. Its dimension is still exponential. Taking the size fixed first would erase the desired signal since $j=i[H_L,N_R]$.

## Removing the ends

Let $C_L(t)=\langle j,e^{it\mathcal H_L}j\rangle$, and omit $L$ for infinite volume. These are real even positive definite functions. The central bond has squared trace norm in the normalized Hilbert space $\langle j,j\rangle=1/8$. In this notation $A_L(s)=s\int_0^\infty e^{-st}C_L(t)\,dt$ and the same definition gives $A(s)$.

Here is an explicit boundary estimate. For a bond operator $B$ beyond the box at a cut edge, take the Hamiltonian with both cut edges removed. For an observable of norm one supported on a bond $X$, bound its commutator with $B$ at time $t$ by $F_X(t)$, the supremum over such observables. Then
$$
 F_X(t)\le F_X(0)+2h\sum_{Y:Y\cap X\ne\emptyset}\int_0^t F_Y(u)\,du .
$$
Indeed only terms meeting the initial support enter the derivative of the evolved observable. Use Jacobi on its commutator with $B$ and integrate the homogeneous commutator term by unitary conjugation. The remaining source is bounded by the displayed sum. There are at most three next bonds. At least $L-1$ steps are needed from the central bond to meet a cut edge. Iteration gives $2\|B\|\exp(vt-L+1)$ there, by weighting the exponential series by $e^{k-L+1}$ at step $k$. Duhamel comparison reattaching the two edges, followed by the trace against $j$, gives
$$
 |C_L(t)-C(t)|\le 4h\|j\|^2 t\,e^{vt-L+1}.
$$
This comparison works in every larger box before taking its limit. With $T=(L-1)/(2v)$,
$$
 |A_L(s)-A(s)|\le4h\|j\|^2T e^{-(L-1)/2}+\tfrac14 e^{-sT}.
$$
For the displayed $L_n$ and $s=1/n$ this is $o(n^{-3/2})$. It also bounds the error for any fixed positive multiple $s=z/n$ by an explicit expression, with a larger box allowed for small $z$.

## Why an Abel limit suffices here

Write $V(t)=\langle Q_t^2\rangle$. Use the stationary trace Hilbert space or first work in finite volume. The current spectral measure $\mu$ is positive and
$$
 A(s)=\int\frac{s^2}{s^2+w^2}\,d\mu(w),\quad
 V(t)=\int\frac{2(1-\cos wt)}{w^2}\,d\mu(w),\quad
 \int_0^\infty e^{-st}V(t)\,dt=\frac{2A(s)}{s^3}.
$$
At zero the second kernel is $t^2$. These formulas follow by integrating the current on $[0,t]$ and applying the spectral theorem. If $V(t)\sim c\sqrt t$, dominated convergence in the last formula gives $A(s)\sim c\sqrt\pi\,s^{3/2}/4$. This gives (1).

Conversely (1), the boundary estimate and monotonicity of $A(s)$ between $1/(n+1)$ and $1/n$ give $A(s)\sim a s^{3/2}$ with $a=\sqrt D/8$. For $0\le t\le u$, comparison of $\min(u^2,4/w^2)$ to the resolvent gives $V(t)\le8u^2 A(1/u)$. The square root of $V$ is the norm of the integrated current, so
$$
 |\sqrt{V(t)}-\sqrt{V(t')}|\le\sqrt{V(|t-t'|)} .
$$
Thus $V(t)\le C\sqrt t$ globally (use $V(t)\le t^2/8$ near zero), and the square roots of $f_n(u)=V(nu)/\sqrt n$ are uniformly Hölder of exponent $1/4$. Every subsequence has a locally uniformly converging subsubsequence. The above integral identity gives each limit Laplace transform $2a z^{-3/2}$ at every $z>0$, since $f_n(u)\le C\sqrt u$. This identifies the continuous limit as $4a\sqrt{u/\pi}$. For uniqueness it suffices to use integer $z$, change variable $y=e^{-u}$ and use polynomial density for finite measures on $[0,1]$. Evaluation at $u=1$ and the same modulus for noninteger times give the claimed variance law.

## Finite-scale version

For any nonnegative polynomial density $P(y)=\sum b_k y^k$ on $[0,1]$, form
$$
 B_n=2n^{3/2}\sum_k b_k A((k+1)/n)/(k+1)^3 .
$$
It is the expectation of $f_n(-\log Y)$ for $Y$ of density $P$. The reverse triangle inequality in the enlarged Hilbert space including $Y$ gives
$$
 |\sqrt{B_n}-\sqrt{f_n(1)}|^2
 \le 8n^{3/2}\sum_j p_j d_j^2 A(1/(nd_j))
$$
for a finite partition of the possible deviations $|-\log Y-1|$ into bins of probability $p_j$ and finite upper endpoints $d_j$. For the final unbounded bin replace its term inside the sum by $A(1/n)\mathbb E[\max(1,|-\log Y-1|^2)\mathbf1_{\rm tail}]$. This follows from the same kernel comparison on each bin. Replacing each $A$ by a boxed value with its explicit error above gives interval bounds, using absolute coefficients for errors. A normalized $y^k(1-y)^{m-k}$ with $k$ nearest $m/e$ concentrates at $e^{-1}$. Cancellation in its expanded coefficients can be severe. This is a certificate when errors are controlled, without a claim of numerical efficiency.

## Context and reproduction

The [kinetic prediction](https://arxiv.org/abs/1812.02701), [hydrodynamic formula](https://arxiv.org/abs/1812.00767), [form-factor analysis](https://arxiv.org/abs/2003.03334) and [fluctuation theory](https://arxiv.org/abs/2602.24242) motivate the target constant. None is used to assume a microscopic low-frequency law. Run python -I -B check.py with NumPy and SciPy. The [checks](output.txt) compare Laplace quadrature with direct spectral sums, and check the continuity equation, block inequality and Fourier averaging on a six-site ring. For the illustrative diffusion series truncated at 69 the omitted sum before its prefactor is bounded by $2\sum_{n\ge70}ne^{-n\eta}/(1-e^{-140\eta})$. No extrapolation from small chains is used.
