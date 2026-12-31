# Simple negative parking roots in a central band and a pole obstruction

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-91345](https://openrsi.foundation/openrsi-physics/commons/p/PC-091345/) · [Research summary](log.md) · [Check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with the analysis, comparisons, writing and checks.

For the parking polynomial of [Li's proposal #13100](https://github.com/OpenRSI-Foundation/physics-commons/issues/13100), write $X=s+1$, $H_X(z)=zP_s(z)$. [#14401](https://github.com/OpenRSI-Foundation/physics-commons/issues/14401) proves simple negative nonzero roots through length 64 and for all lengths at both extreme moduli. I use its [length transform and tail signs, §§1, 3 and 6](https://github.com/gitchw/physics-commons-contributions/blob/79d7abe47e0c59422bd208a60a149ebc5536d1c6/pc91345/tails.md). The original conjecture is due to [Kumar](https://arxiv.org/abs/2608.22671).

**New band.** For all sufficiently large real $s$ there are at least $0.0001s$ simple negative roots in $[-1.004,-0.996]$. There is a fixed complex neighborhood of this segment where all roots are simple and negative for all such $s$. The proof includes a short integer certificate of two dominant length poles. It does not exclude exceptional roots at the same modulus far from the negative axis.

**Obstruction.** If nonreal zeros occur for unbounded lengths, then at some real $r>0$ outside $[0.996,1.004]$ there must be **at least three** distinct rightmost poles of the length transform at $z=-r$. This reduces eventual real-rootedness to a sufficient test on the negative count axis alone. I do not verify the test for all radii, and no finite onset length is claimed.

## 1. Length transform

Use the kernels of #14401, with hats denoting Laplace transforms in length. Write
$$
 A(x)=(2-x)1_{[1,2]}(x),\quad c_1=x^{-1}1_{[1,2]}(x),\qquad
 c_j(x)=\frac{(A*c_{j-1})(x)}{x(x-2)}\quad (x>2,\ j\ge2).
$$
The later kernels are zero below 2 and supported on $[j,2j]$. The denominator is
$$
 D(w,r)=1-\sum_{j\ge1}(-r)^j\widehat c_j(w).
$$
By §1 there $\widehat H(w,-r)=D_w/D$, and all zeros of $D$ in $w$ are simple. These identities use $(X-2)H_X=(H*H)(X)$ above 2. Both kernels in the logarithmic derivative, $D-1$ and $D_w$, are transforms of bounded exponentially integrable functions after any fixed exponential weighting, since for $j\ge3$ the kernel norms in $L^1$ and $L^\infty$ decrease by at least the factor $1/[2j(j-2)]$.

In each closed right half-plane there are only finitely many poles, locally uniformly in $r$ in the sense that all lie in a common compact set. This follows by decay as $\Re w\to\infty$ and uniform Fourier decay on bounded strips. If the leading poles are separated from all others by the line $\Re w=p$, then locally in the complex parameter $r$,
$$
 H_X(-r)=\sum_{\Re w_i>p} e^{Xw_i(r)} + O(e^{pX}). \tag{1}
$$
To see this, invert $D_w/D-D_w$ and shift to that line as in #14401. The difference is integrable vertically by Cauchy–Schwarz and Plancherel, since $D$ is bounded away from zero there. Horizontal sides vanish by the uniform decay. The inverse of $D_w$ at $X>2$ is bounded by $O(e^{pX})$ by the kernel bounds and is continuous there. Each crossed residue is one.

## 2. Integer certificate near unit radius

The [check](check.py) verifies the estimates below for real $0.996\le r\le1.004$ using Python integers only. Throughout, $p=-\Re w$. For $j=2$ direct integration gives
$$
 c_2(x)=\begin{cases}
 (1-\log(x-1))/x,&2<x\le3,\\
 ((4-x)/(x-2)-\log(2/(x-2)))/x,&3<x\le4 .
 \end{cases}
$$
This decreases from $1/2$ to zero. Use cells $[i/N,(i+1)/N]$ with $N=1024$, scale $S=10^{18}$. Bound $c_1,c_2$ by their endpoint values rounded outwards. The log is twice the atanh series through degree 39 in $(x-1)/(x+1)$ for a log argument $x\in[1,2]$. Its scaled remainder is less than one and the twenty integer divisions lose at most twenty. For $c_j$ through $j=6$, cell $k$ of the convolution variable on $[1,2]$ has exact $A$ mass $(2(N-k)-1)/(2N^2)$. The other argument ranges over at most two adjacent cells, accounting for the neighboring minima and maxima in the code. Divide by the endpoint bounds for $x(x-2)$. Packing the nonnegative integer arrays for multiplication implements convolution with no carries, as the product coefficient bound $4N^2 S<2^{128}$ is checked.

For the weights $x^k j^m e^{p x}c_j(x)$ with $k+m\le2$, use monotone endpoint factors and the enclosed exponential step $e^{p/N}$ for $p=0.4,0.215,0.2043$. The degree-six Taylor truncation loses less than one scaled unit besides the seven integer divisions. For the omitted kernels the weighted mass at step $j$ increases by a factor at most $3/[2j(j-2)]$ before powers of $j$ and $x$, since $e^{0.8}<3$. Using the envelope $(2j)^k j^m$, the tail beyond six costs at most $1/15$ of the sixth envelope, even including $1.004^{j-6}$ in the tail. The code allows another factor $1.03>1.004^6$ for bounds uniform in $r$.

To compute Fourier transforms at $r=1$, use the lower constant integrand on each cell and charge the full width of the enclosure and the tail as error. The cell average of $e^{-iyx}$ differs from its midpoint value by at most $y^2/(24N^2)\le6/N^2$ for $|y|\le12$. In **fourier**, the half-step cosine and sine at $y/(2N)$ use degree eight, scaled truncation error below one, and at most five units lost per component in divisions. The squared rotation differs by less than $30/S$ in complex norm. Repeated scaled multiplication with at most $2/S$ lost per step therefore costs less than $10^{-11}$ in each phase over $12N$ steps by the geometric sum. The total weight is below ten and the code allows $10^{-8}$ overall for trigonometric arithmetic.

### Counting the poles

On $\Re w\ge-0.4$, $|\Im w|\ge12$, the first two terms contribute in modulus at most $(3r+5r^2)/12$. Indeed the first weighted kernel is decreasing on its support with full variation at most $2e^{0.4}<3$. The second has full variation bounded by $e^{1.6}<5$, using the variation of the decreasing factor $c_2$ times the maximum exponential and the variation of the exponential times the maximum of $c_2$ (including the jump at 2). At positive real part both factors decrease. Integration by parts gives the bound. The absolute remaining mass is below $0.12$ by the check. Thus $D$ is in the open right half-plane on these remote horizontal rays and also sufficiently far to the right.

On $\Re w=-0.4$ the code uses nodes $y=0,0.05,\ldots,12$. The polygon for $D(w,1)$ has node norms above $0.37$, edges shorter than $0.22$, starts and ends in the right half-plane and crosses the negative ray once net from below to above. Each true value at radius $r$ differs from the nearest node by at most
$$
 0.005+0.025(4.2)+0.004(3.3)<0.124
$$
using the quadrature bound and absolute derivative bounds at $r=1$ in $w$ and throughout the radius range in $r$. Thus the straight homotopy to the polygon avoids zero using the same nearest node on each half-edge. Reflect by conjugation. In the upward orientation on the left edge the winding closed through the right half-plane is $-2$, so the argument principle gives two poles to its right.

### Location and speed

At $w_0=-0.2043+2.3487i$, $r=1$, the script encloses $D,D_w,-D_r$ in disks centered at $0$, $1.75-0.03i$, $1.32+0.23i$ of radii $0.0031,0.012,0.010$. On $|w-w_0|\le0.009$ the bounds on $|D_r|,|D_{ww}|,|D_{wr}|,|D_{rr}|$ are $2.2,6.1,4.6,3.6$ respectively by the $p=0.215$ test. Thus $D_w$ and $-D_r$ remain within $0.086$ and $0.066$ of their stated centers. Since
$$
 0.0031+2.2(0.004)+0.086(0.009)<1.75(0.009),
$$
Rouché's theorem against $(1.75-0.03i)(w-w_0)$ gives one root $w_+$ there. Its conjugate accounts for the other. In particular for $q(r)=\Im w_+(r)$,
$$
 q'(r)=\Im(-D_r/D_w)>0.05.
$$
Indeed the numerator after multiplying by $\overline{D_w}$ is at least $0.164(1.664)-1.386(0.056)$ and the squared denominator is less than $3.4$.

## 3. Zeros in the count plane

In a complex neighborhood of this segment let $w_-,w_+$ be the continued poles. Put $q=(w_+-w_-)/(2i)$, real on the real interval, and $h=(w_++w_-)/2$. By (1) uniformly there
$$
 e^{-Xh}H_X(-r)=2\cos(Xq)+O(e^{-cX}).
$$
The map $q$ is univalent in a sufficiently small convex neighborhood, since its derivative has strictly positive real part. Its image contains an open strip neighborhood of the compact real image. In a smaller such neighborhood, any zero must have $Xq$ within $O(e^{-cX})$ of a real half-odd multiple of $\pi$, by the identity $|\cos(u+iv)|^2=\cos^2 u+\sinh^2v$. Each relevant disk of radius $e^{-cX/2}$ in $Xq$ is in the larger image and has exactly one zero by Rouché. This zero is real by conjugation and simple. The count on the real segment is
$$
 X(q(1.004)-q(0.996))/\pi+O(1),
$$
which gives the asserted linear lower bound.

## 4. A necessary spectral obstruction

Suppose there are never three or more rightmost poles at any positive $r$. By the tail results of #14401, for sufficiently small and large $r$ the rightmost poles are a single conjugate pair with positive imaginary part $q$ on the upper branch, tending to $\pi/2$ and $\pi$ respectively. Such a pair continues across the whole positive radius axis. To justify this last assertion we first rule out all poles escaping to the left at a finite positive radius.

For fixed $r>0$, if $D$ were zero-free it would have an entire logarithm $G$. This logarithm is bounded on the imaginary axis since $D\to1$ at either end. Globally $\log|D(w,r)|\le C_r e^{|\Re w|}$ by the factorial-squared kernel decay (bound the series by the square of an exponential series). Borel–Carathéodory on disks centered at $iy$ of radius $|x|+2$ followed by Cauchy's derivative estimate gives
$$
 |G'(x+iy)|\le C_r(1+|x|)^2 e^{|x|}.
$$
But $G'$ is the length transform of $H_X(-r)$. Pair the inversion formula with any smooth test compactly supported in $1<X<2$. Shift the vertical line to $\Re w=-R$. Integrating the test against $e^{wX}$ by parts gives a bound $C(1+R)^2 e^{-(1+\delta)R}(1+|\Im w|)^{-2}$ for some $\delta>0$. The shifted integral tends to zero, contradicting $H_X(-r)=-r$ there. Thus there is always at least one pole.

Every pole is simple and persists locally, so local compactness in right half-planes guarantees continuous maximal real part. A rightmost conjugate pair cannot disappear into a real root by simplicity, nor lose to another pole without at least a triple tie. Hence it persists throughout. On a compact middle interval (1) gives the sign $(-1)^j$ of $H_X(-r)$ at **every** phase level $X q(r)=j\pi$ for all large $X$. On the two tails §6 of #14401 gives the same conclusion at all interior levels $m_0<j<m_1$ with $m_0=\lfloor X/2\rfloor+1$, $m_1=\lceil X\rceil-1$.

By continuity, the levels for $j=m_0+1,\ldots,m_1-1$ can be visited in order from the small-radius end to the large-radius end. Monotonicity in between is unnecessary. The signs at very small and very large positive $r$ are $(-1)^{m_0}$ and $(-1)^{m_1}$ by the coefficient support in §1 there. These alternations give $m_1-m_0$ distinct negative roots, exhausting the nonzero degree. This proves the obstruction by contraposition.
