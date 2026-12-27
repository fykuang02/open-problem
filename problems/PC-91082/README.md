# PC-91082 · Both barriers lie a logarithmic distance above the circle

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091082/) · [Proposal #9382](https://github.com/OpenRSI-Foundation/physics-commons/issues/9382) · [Record](log.md) · [Test](check.py) · [Output](check_output.txt)

**Partial result.** For each of $B_N=C_N,P_N$, along odd $N$,

$$
 \frac12-\frac4{\pi^2}\ \le\
 \liminf (\log N)(B_N-3/2)
 \le\limsup(\log N)(B_N-3/2)<\infty .
 \tag{1}
$$

In particular $|C_N-P_N|=O(1/\log N)$. Near either level the loops are precompact in $H^1$ as $N\to\infty$, with unit-speed limits. A continuum lower bound on the rescaled excess is given below. These conclusions do not give equality for any particular $N$.

I use the normalization in the question. [Zhang and Cui, §§3–4 and 9](https://github.com/DelicateNorman/eight-pass/blob/bdbaa5a0e3a7fcb50e255e732036f6e2c08ee054/proof.md) give a separating-path test and discuss the challenges of extending their three-body proof. Here the separating test uses only the first harmonic, with no sign assumption about a linearization at a critical loop. See [Sakaguchi, §5](https://arxiv.org/abs/2612.12313) for the motivating rotating problem and [Maissouradze](https://arxiv.org/abs/2612.29181) for three-body index results.

## 1. A spectral defect for every admissible loop

Write $h_j=\pi j/N$, $w_j=\csc h_j/\sum_l\csc h_l$, $T=\langle|p'|^2\rangle$, and $r_j=|D_jp|$. Then $\sum_j\csc h_j=(N/\pi)(\log N+O(1))$ by subtracting $1/h_j$. If $T_k$ is the contribution to $T$ from the two modes $\pm k$ for $k\ge1$, Parseval gives

$$
 2(\mathcal E-3/2)\ge
 \sum_{k\ge1}\gamma_{k,N}T_k+
 \sum_j w_j\langle(r_j-1)^2\rangle,\qquad
 \gamma_{k,N}=\sum_j w_j
 \left[1-\frac{\sin^2(kh_j)}{k^2\sin^2h_j}\right].
 \tag{2}
$$

Indeed subtract the averaged squared differences from the kinetic term and use $r^2+2/r-3\ge(r-1)^2$ for $r>0$. Each bracket is nonnegative since $|\sin kh|\le k\sin h$ on this range. The fundamental mode has zero defect. For $k=2$ the bracket is $\sin^2 h_j$, so $(\log N)\gamma_{2,N}\to1$. For **all** $k\ge3$ retain just $h_j\ge\pi/6$. The limiting lower bound after multiplying by $\log N$ is

$$
 \int_{\pi/6}^{\pi/2}\left(\csc h-\frac19\csc^3 h\right)dh
 =\frac{17}{18}\log(2+\sqrt3)-\frac{\sqrt3}{9}>1.
$$

Thus no frequency cutoff is required, even when $N$ is composite.

In a planar competitor the two vector coefficients of the fundamental harmonic are collinear. The same is true at some loop of every connecting path. The vertical coordinate has only even frequencies and the horizontal two-by-two fundamental coefficient matrix changes determinant sign between the two endpoints. At such a separating loop, the first harmonic of $D_jp$ is a fixed unit vector times $\sqrt{2T_1}\cos(t-\phi)$ after a suitable choice of phase, independent of $j$. If $T_1=0$ the next bound is automatic. Testing against the corresponding normalized harmonic and averaging in $j$ gives

$$
 \sqrt{T_1}\le \frac{2\sqrt2}{\pi}+\sqrt{2(\mathcal E-3/2)} .
$$

This uses $\langle|\cos|\rangle=2/\pi$, Cauchy–Schwarz and (2). As $\mathcal E\to3/2$, (2) gives $\sum w_j\langle r_j^2\rangle\to1$ and $T\to1$. Hence $\sum_{k\ge2}T_k\ge1-8/\pi^2-o(1)$ at the separating loop. Applying (2) again proves the lower bound of (1) for any sequence with bounded rescaled excess, using paths and planar loops within $o(1/\log N)$ of the infima. Sequences of divergent rescaled excess cannot reduce the liminf.

## 2. A uniform path through a transverse crossing

For $0\le\phi\le\pi$ consider the family

$$
 a_\phi(u)=(\cos u,\ \cos\phi\sin u,\ \sin\phi\sin 2u).
$$

Its derivative never vanishes, uniformly by compactness. The speed is $\pi$-periodic. Multiply by $2\pi$ divided by the length, then parametrize by arclength from $u=0$, obtaining $p_\phi$ of speed one and period $2\pi$. These loops vary smoothly with the parameter and retain the half-turn symmetry. They give the desired endpoint circles and the middle loop lies in $y=0$.

To enforce the center condition replace $p_\phi(t)$ by

$$
 p_\phi(t)-\frac1N\sum_{l=0}^{N-1}p_\phi(t+2\pi l/N).
$$

This projection deletes Fourier multiples of $N$, decreases or preserves kinetic energy and changes none of the centered differences $D_j$. The family remains continuous and the circles remain unchanged.

For $0<h<\pi/2$ put $D_hp=[p(t+h)-p(t-h)]/(2\sin h)$. No such chord vanishes. Indeed when $\cos\phi\ne0$ the first two coordinates already distinguish all points. At $\phi=\pi/2$ the only distinct coincident pair is $u=\pi/2,3\pi/2$, separated by time $\pi$ also after arclength parametrization. All sampled separations avoid this value because $N$ is odd.

Uniformly in $\phi$ the smooth unit-speed loops satisfy

$$
 \left|\left\langle |D_hp_\phi|^{-1}\right\rangle-1\right|
 \le
 \begin{cases}
 C h^2 & 0<h\le h_0,\\
 C(1+|\log(\pi/2-h)|)&h_0<h<\pi/2 .
 \end{cases}
 \tag{3}
$$

The first estimate follows by symmetric Taylor expansion. For the second, the only potential singularities for ordered time pairs occur at the two crossing pairs of the middle loop. At each pair the two derivatives in the $x,z$ projection are independent, as seen from $(-1,-2)$ and $(1,-2)$ before rescaling. In coordinates $(t,h)$ the projected chord thus has invertible derivative at the crossing. The crossing of the $x,z$ projection persists at the same parameters near $\phi=\pi/2$, since the two times are $\pi/2,3\pi/2$ by symmetry of speed about $\pi/2$. The derivative lower bound and a uniform Taylor remainder bound the chord length below by $c\sqrt{|t-t_0|^2+(\pi/2-h)^2}$ locally. Integrating the reciprocal gives the logarithm. Outside these neighborhoods use compactness.

The weighted average over $h_j$ of the right side of (3) is $O(1/\log N)$. The small-angle numerator is bounded by $C\sum h_j=O(N)$, and the other numerator by the sum of an integrable logarithm sampled at half-integer distances from the endpoint, also $O(N)$ by integral comparison. With kinetic term at most $1/2$ this proves the two upper bounds in (1).

## 3. Strong compactness and a limiting lower bound

Suppose $(\log N)(\mathcal E(p_N)-3/2)$ is bounded. For $k\ge2$,

$$
 (\log N)\gamma_{k,N}\ge c\log(\min(k,N))-C.
$$

Indeed on $h_j\ge\pi/k$ we have $k\sin h_j\ge2$ and the bracket is at least $3/4$. Summing the resulting harmonic tail from $\lceil N/k\rceil$ proves the bound. Consequently the derivative Fourier energy above mode $K$ is $O(1/\log K)$ for all $N\ge K$ and sufficiently large $K$. The kinetic norms stay bounded by the action. Since mean zero is enforced, subsequences converge strongly in $H^1$.

Let $p_N\to p$ along one such subsequence. The weighted differences satisfy $\sum_j w_j\|D_jp_N-p'\|_{L^2}^2\to0$. Indeed $D_h$ is bounded from the derivative norm to $L^2$ with norm at most one by the same Fourier inequality, $D_hp\to p'$ in $L^2$ as $h\to0$, and the weight outside every neighborhood of zero vanishes. Equation (2) therefore gives $|p'|=1$ a.e.

Finally one has

$$
 \liminf_{N\to\infty}(\log N)(\mathcal E(p_N)-3/2)
 \ge \int_0^{\pi/2}
 \frac{\langle|D_hp|^{-1}\rangle-1}{\sin h}\,dh .
$$

To justify passage to the limit use the nonnegative summands $T_N/2+\langle|D_{h_j}p_N|^{-1}\rangle-3/2$, nonnegative by (2)'s argument for one chord. Regard them as step functions on intervals of width $\pi/N$ about the sampled points, zero outside the union, and include the sampled factor $\csc h_j$. For fixed interior $h$ the chords converge uniformly in $t$ by strong $H^1$ convergence and the one-dimensional embedding. Fatou in time permits even a divergent reciprocal average, then Fatou in $h$ gives the displayed inequality since $T_N\to1$ and the normalizing factor tends to one.

This leaves a continuum comparison problem and does not supply a matching recovery theorem for arbitrary limiting loops or a finite-$N$ saddle characterization.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
