# Heisenberg order with alternating exchange and aperiodic bond defects of total size proportional to $L^{d-2}$

**Partial result for [PC-3820](https://openrsi.foundation/openrsi-physics/commons/p/PC-003820/).** A positive density of alternating bonds can coexist with a deterministic aperiodic perturbation. The latter may be concentrated on a sparse set or spread throughout the sample. The proof also works for quantum ground states, where spending inverse temperature times the total perturbation in a single Gibbs comparison would not suffice.

## 1. Statement

Take the periodic cubic lattice of even side $L\ge4$, $V=L^d$. Count each nearest-neighbor bond once. Write $b=(x,x+e_j)$ and

$$
 J_b^0=J_{j,x_j\bmod 2},\qquad
 1-\delta\le J_{j,i},J_b\le1+\delta,\qquad \delta=10^{-4}.
$$

Different directions and parities can have different exchanges. Set $j_*=1-\delta$ and $D=\sum_b|J_b-J_b^0|$. Assume

$$
 C D\le 10^{-5} L^{d-2},\qquad
 C=1\ \text{(classical)},\quad C=S(S+1)\ \text{(quantum)}.                 \tag{1}
$$

The classical Hamiltonian is $-\sum_b J_b s_x\cdot s_y$ for unit three-vectors with the uniform single-site measure. The quantum Hamiltonian is $\sum_b J_b S_x\cdot S_y$. In the latter case take the staggered mean $M=V^{-1}\sum_x(-1)^{\sum_j x_j} S_x$, and in the former take the ordinary mean. Uniformly for sequences of the above exchanges,

$$
 \liminf_{L\to\infty}\langle |M|^2\rangle \ge 10^{-3}                  \tag{2}
$$

in each of the following cases.

* Classical, $d\ge3$, each fixed inverse temperature $\beta\ge 10^4$.
* Quantum, $d\ge3$, every $S\ge1/2$, each fixed $\beta\ge10^4$ or the zero-temperature Gibbs limit.
* Quantum, $d=2$, $S\ge1$, the zero-temperature Gibbs limit.

The zero-temperature limit is taken first at each finite $L$. For example in $d=3$ one may perturb a number proportional to $L$ of the bonds by small fixed amounts at arbitrary locations. Even an aperiodic set of that size need have no reflection symmetries. In $d=2$ the allowed total perturbation is bounded. The full problem allowing arbitrary volume-order deviations from the alternating background remains open.

The argument uses Gaussian domination and the positive-part nearest-neighbor sum rule. For historical background see [Lieb, part C](https://web.math.princeton.edu/~aizenman/OpenProblems_MathPhys/9901.HeisenbergFerr.html) and the review of the Kennedy–Lieb–Shastry argument in [Chadha et al.](https://arxiv.org/pdf/2611.03241#page=2). The new step here is a comparison for groups of spatial modes, with independent imaginary-time windows chosen according to scale. We include the needed inequalities below.

## 2. Static field comparison

Let $Z_J(h)$ be the partition function with a real field $h_x$ coupled to the third component of the local (staggered in the quantum case) spin, with term $-\sum_x h_x s_x^3$ in the classical Hamiltonian and the corresponding staggered term in the quantum one. Let $\Delta_0$ denote the positive graph Laplacian with unit weights and $\Delta_J$ the one with weights $J$. For $\sum h_x=0$,

$$
 \log\frac{Z_J(h)}{Z_J(0)}
 \le 2\beta C D+\frac{\beta}{2j_*}(h,\Delta_0^{-1}h).                  \tag{3}
$$

Here and below the inverse omits constants. The change of either log partition function going from $J^0$ to $J$ costs at most $\beta CD$, by the norm bound on a single interaction and differentiation. For quantum spins the norm bound follows from Cauchy–Schwarz in the three spin components and the Casimir identity. It remains to justify Gaussian domination at $J^0$.

Rotate quantum spins at odd sites by $\pi$ around the second axis. Denote the ordinary spin matrices in this representation by $X,Y,Z$, with $X,Z$ real and $Y$ imaginary. The staggered third component becomes $Z$, and the Hamiltonian on a bond becomes $-J_b^0(X_x X_y-Y_xY_y+Z_x Z_y)$. Complete its last term using $\tfrac12 J_b^0(Z_x-Z_y)^2$, retaining the local counterterms. Replace this square by

$$
 \tfrac12 J_b^0\big[(Z_x-u_x)-(Z_y-u_y)\big]^2
$$

for any real site function $u$. Perform the analogous replacement for classical spins. The resulting partition function $\mathcal Z(u)$ satisfies $\mathcal Z(u)\le\mathcal Z(0)$. Indeed each reflection across an intersite seam and its diametrically opposite seam preserves the background. The bond index normal to the seam is reflected as $i\mapsto 2k-i$ for a seam between $k$ and $k+1$, so its parity is unchanged.

For clarity, the Cauchy–Schwarz step splits the deformed Hamiltonian as the sum of left and right Hamiltonians including all one-site terms, minus products across the seams. The factors for each crossing bond are $\sqrt{J_b^0}$ times $X,Y,Z-u$ on the left and the corresponding complex conjugate matrices on the right (the $Y$ sign is reversed). In the classical case use the three real components. Expanding the trace in the crossing products by the ordered exponential series gives a sum and integral of products of left traces and conjugated reflected right traces, with the same positive integration measure. Each trace contains the time-ordered factors separated by the half-volume semigroups. Finite-dimensional norm convergence justifies Cauchy–Schwarz, and the classical version follows by ordinary expansion and integration. Thus $\mathcal Z(u)^2$ is bounded by the product of the two partition functions obtained by copying either half across the reflection. A maximum exists modulo constants, since the negative quadratic cost in the field gradients dominates the linear spin terms. Choose a maximizer with the most equal-neighbor pairs. If a seam cuts an unequal pair, both reflected configurations are maximizers, and their average number of equal-neighbor pairs increases strictly. This proves the claim. Expanding back with $u=\Delta_{J^0}^{-1}h$ proves (3) using $\Delta_{J^0}\ge j_*\Delta_0$.

## 3. Many modes and imaginary-time tests

Use an orthonormal real Fourier basis, pairing sine and cosine modes for each non-self-conjugate pair. Write $A_a$ for the third spin component tested against a basis vector, with the staggering included for quantum spins. The eigenvalues are $\lambda_a=2d(1-\gamma_a)$, $\gamma_a=d^{-1}\sum_j\cos k_j$. A set $F$ below contains only nonconstant modes, and $\lambda_F=\min_{a\in F}\lambda_a$.

In the quantum case, use the imaginary-time spin paths in the rotated basis of Section 2. They have a positive law since $-H$ has nonnegative off-diagonal entries there ($XX-YY$ is half the sum of simultaneous raising and simultaneous lowering). More explicitly, expand at the off-diagonal entries, taking the trace over closed piecewise-constant paths in the $Z$ basis. Holding a configuration for a duration $u$ gives the exponential of minus $u$ times the diagonal energy; each transition contributes the nonnegative matrix element of $-H$. Normalize by $Z_J(0)$. This construction gives time translation invariance by cyclicity. For $\beta=m\tau$, let

$$
 B_a(\tau)=\mathbb E\left[\left(\tau^{-1}\int_0^\tau A_a(t)\,dt\right)^2\right].
$$

In the classical case take $m=1,\tau=\beta$ and $B_a=\langle A_a^2\rangle$. For $0<v<j_*\lambda_F$,

$$
 \sum_{a\in F}\tau B_a(\tau)
 \le \sum_{a\in F}\frac{-\log(1-v/(j_*\lambda_a))}{v}
                     +\frac{4\tau CD}{v}.                         \tag{4}
$$

To prove this, use a separate field on each of the $m$ consecutive intervals. Its coefficients in $F$ are independent real Gaussians of variance $v/\tau$. For fixed fields, the tilted path moment generating function is the normalized trace of the product of $m$ positive exponential matrices. Schatten Hölder with exponents $m$ bounds it by the product of $[Z_J(h_i)/Z_J(0)]^{1/m}$. Bound each factor by (3) and integrate in the fields. The logarithm of the result is at most $2\beta CD-\frac m2\sum_F\log(1-v/(j_*\lambda_a))$. On integrating the fields on the path side first, Jensen gives a lower bound $m v\tau\sum_F B_a(\tau)/2$ for the logarithm. This proves (4). At zero temperature keep $\tau$ fixed at each finite volume and pass to $m\to\infty$. The left side converges by the finite-dimensional trace formula for two insertions at fixed time difference. In particular the last cost in (4) uses $\tau$ even at zero temperature.

Write $V_a=\langle A_a^2\rangle$, $C_a=\langle[A_a,[H,A_a]]\rangle$ in the quantum case. The following estimates will be used:

$$
 V_a\le B_a(\tau)+\tau C_a/6,\qquad
 V_a\le B_a(\tau)+\tfrac12\sqrt{\tau B_a(\tau) C_a}.               \tag{5}
$$

The first holds at every allowed window length. The second will be used only for $\tau=\beta$ at finite temperature, or any fixed window in the ground state. In the energy eigenbasis group both orders of an off-diagonal pair with gap $s\ge0$. Its weight in $V_a$ is the squared matrix element times the sum of its Gibbs weights. Diagonal terms have their single Gibbs weight. The corresponding multipliers for $C_a$ and the two-time function at separation $u$ are $2s\tanh(\beta s/2)$ and $\cosh((\beta/2-u)s)/\cosh(\beta s/2)$, respectively. Zero gaps give multipliers zero and one. The tangent lower bound at $u=0$ for the convex second multiplier, averaged with density $2(\tau-u)/\tau^2$ on $[0,\tau]$, gives the first estimate. At $\tau=\beta$ the multiplier of $\beta B_a$ is $2\tanh(\beta s/2)/s$. Using $1\le\tanh x+\tanh(x)/x$ and Cauchy–Schwarz proves the second. At zero temperature the multiplier of $\tau B_a$ is $2(\tau s-1+e^{-\tau s})/(\tau s^2)\ge2/(s+2/\tau)$ by continuity at zero and $x-2+(x+2)e^{-x}\ge0$ for $x\ge0$. Thus $V_a^2\le\tau B_a(C_a/4+V_a/\tau)$ by Cauchy–Schwarz, which suffices.

## 4. Spatial sums

Use only sets of modes invariant under coordinate permutations and momentum negation. Define

$$
 b=-\frac1{dV}\sum_{xy}J_{xy}\langle S_x\cdot S_y\rangle
$$

in the quantum case. A Néel product trial state and the entropy bound $V\log(2S+1)$ give

$$
 b\ge j_*S^2-\frac{\log(2S+1)}{\beta d}\ge 0.999 S^2.
$$

The entropy term is zero for the ground state. Set $b_0$ equal to the same sum with the factor $J_{xy}$ replaced by one. Then $|b-b_0|\le\delta C$. Parseval and spin rotation invariance in the original variables give

$$
 b_0=\frac3V\sum_a\gamma_a V_a,\qquad
 \langle |M|^2\rangle=3V_0/V,\qquad
 \sum_{a\in F}C_a=\frac{4db}{3}\sum_{a\in F}(1+\gamma_a).           \tag{6}
$$

Indeed, for a normalized vector $u$, the bond double commutator in expectation equals $-(2/3)J_{xy}\langle S_x\cdot S_y\rangle(u_x+u_y)^2$. The plus comes from staggering. Summing squared coefficients over a sine-cosine pair gives $4(1+\cos k_j)/V$, twice the single-mode formula. Summing over $F$ and averaging over coordinate permutations gives (6) without translation invariance of the state.

We record explicitly how the comparison error is controlled. Let $r(k)=\|k\|_\infty/(2\pi)$ on the principal zone. For $0<r(k)\le a<1/4$ use shells $l\le r(k)<2l$ with $l=2^n/L,\ n\ge0$, intersected with this region. Each has $\lambda_F\ge16l^2$ and at most $5^d V l^d$ modes. In (4) take $v=8 j_*l^2$. The logarithmic term per mode is bounded by $2/(j_*\lambda_F)$. At zero temperature take $\tau=1/l$ on each shell. Using the first inequality of (5) and (6), the contribution to $3\sum V_a/V$ on the shell is at most

$$
 K_{d,S} l^{d-1}+\frac{3 CD}{2 j_* V l^2}.
$$

At finite temperature take $\tau=\beta$ and replace the first term by $K_{d,S,\beta} l^{d-2}$, with the same estimate in the classical case and no commutator needed. Since $d>2$ at finite temperature, summing and letting $a\downarrow0$ after the volume limit leaves at most

$$
 \frac{2}{j_*}\limsup_L\frac{CD}{L^{d-2}} < 0.000021 .             \tag{7}
$$

For the complementary region $r>a$ partition the possible values of $\gamma$ into finitely many intervals of mesh at most $\epsilon$. In each bin (4) with fixed small $v$ has comparison error divided by $V$ vanishing as $L\to\infty$ for fixed $\tau$. Let $v\downarrow0$ to bound the limsup of $\sum_F\tau B_a/V$ by the normalized integral of $1/(j_*\lambda)$ in the bin. Riemann sums converge because the region is separated from zero and the level sets of $\gamma$ have measure zero. At zero temperature let $\tau\to\infty$ now. At finite temperature keep $\tau=\beta$. In the quantum case apply the second inequality of (5) summed in each bin using Cauchy–Schwarz and (6), bounding $\gamma_+=\max(\gamma,0)$ there by its supremum. Work along any subsequence with $b\to b_\infty$. The mesh can be sent to zero since both $1/\lambda$ and $1+\gamma$ are uniformly continuous on this region. The square-root term then gives the integral of the square root of the product, as follows also by bounding each factor by its bin supremum. Finally let $a\downarrow0$. We obtain

$$
 \limsup \frac3V\sum_{k\ne0}\gamma_+ V_k
 \le 0.000021+\frac{3}{\beta j_*}\int \frac{1}{\lambda(k)}\,dk
             +\sqrt{\frac{3 b_\infty}{2 j_*}} I_d,\qquad
 I_d=\int \gamma_+\sqrt{\frac{1+\gamma}{1-\gamma}}\,dk .           \tag{8}
$$

All integrals use normalized torus measure and the middle term is absent at zero temperature. For classical spins the corresponding upper bound for $3\sum_{k\ne0}V_k/V$ is the first two terms, using no $\gamma_+$ weight. Here $3\sum_k V_k/V=1$.

## 5. Numerical constants with rational checks

For $d\ge3$, $\int1/\lambda\le 4/(2d)$. Indeed both $(1-u)^{-1}$ and $u_+\sqrt{(1+u)/(1-u)}$ are convex on $(-1,1)$, by differentiation on the two half intervals and comparison of slopes at zero. A mean of $d$ cosines is the average of the means of all triples for $d\ge3$. Thus Jensen reduces both estimates to $d=3$. Symmetry gives $\int1/(1-\gamma)=\sum_{n\ge0}m_n$, $m_n=\int\gamma^{2n}$. The two signs of $\gamma$, $1-\cos t\ge2t^2/\pi^2$ for $|t|\le\pi$ and a Gaussian integral imply

$$
 m_n\le 2\left(\frac{\sqrt{\pi d}}4\right)^d n^{-d/2},\qquad n\ge1.
$$

For $d=3$ the coefficient is below $0.91$, and summing by integral comparison gives the stated bound.

For $d=2,3$ let $a_n=\binom{2n}{n}/4^n$ and set $A=\sum_{n\ge0} a_n m_n$, $B=\sum_{n\ge0} a_n m_{n+1}$. By symmetry and Cauchy–Schwarz,

$$
 I_d=\tfrac12\int\frac{|\gamma|+\gamma^2}{\sqrt{1-\gamma^2}}\,dk
      \le \tfrac12(\sqrt{AB}+B).
$$

The moments are $m_n=a_n^2$ for $d=2$, and for $d=3$ they are

$$
 m_n=\frac{\binom{2n}{n}}{36^n}
              \sum_{r=0}^n\binom nr^2\binom{2r}{r}.
$$

To see this, count length-$2n$ returns of the simple symmetric walk. Choose the $n$ positive steps, then count two identical histograms of direction choices for the two signs. In three dimensions first specify the total $r$ in directions one and two for each sign and sum their matched splits by Vandermonde. The two-dimensional count is just the matched split.

The check uses $m_n$ through $n=300$. Since $a_n\le1/\sqrt{n+1}$ by induction, the omitted tails of both series are at most $2(0.79)/17$ in dimension two and $0.91/300$ in dimension three by the Gaussian bound. Exact rational comparisons in [check.py](check.py) give $I_2<0.79$ and $I_d<0.402$ for $d\ge3$. Run `python -I -B check.py`, with no dependencies, to obtain [the output](check_output.txt).

Combining (6) and (8) bounds the squared quantum order parameter below by

$$
 b_\infty-\sqrt{3 b_\infty/(2j_*)}\, I_d-\delta C
                -0.000021-\frac{3}{\beta j_*}\frac4{2d},
$$

omitting the last term at zero temperature. The first difference divided by $S^2$ is increasing in $b_\infty/S^2\ge0.999$ and, at fixed ratio, increasing in $S$. The same rational check shows the difference exceeds $0.003$ at $b_\infty=0.999S^2$ for both minimum spins. It therefore exceeds $0.003(S/S_{\min})^2$ throughout each regime. Since $C\le3S^2$, (2) follows. The classical bound follows directly from (7) and the classical estimate after (8).

## Scope and sources

This proves the periodic entry case and allows a quantified family of arbitrary defects with no residual reflection symmetry in the final sample. The budgets are in total absolute exchange change. In particular a spatially independent disorder of fixed positive strength generally exceeds (1). No conclusion is drawn for that regime, for open boundaries, or for two-dimensional spin $1/2$. The [project statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-003820/) concerns the classical ferromagnet and quantum antiferromagnet in part C of [Lieb's list](https://web.math.princeton.edu/~aizenman/OpenProblems_MathPhys/9901.HeisenbergFerr.html). The positive-part test in (8) follows the KLS approach as discussed in the [bootstrap paper](https://arxiv.org/pdf/2611.03241). The [Nishimori-line paper](https://arxiv.org/abs/2109.01617) studies a special random ensemble. Here the comparison is deterministic. The project index and GitHub issue search had no earlier numbered submission at the time checked. This is an expert-review problem. [Work log](log.md).
