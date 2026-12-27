# PC-91092 · A growth-preserving Zak frame reduction and a finite Gaussian obstruction

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091092/) · [Proposal #9606](https://github.com/OpenRSI-Foundation/physics-commons/issues/9606) · [Record](log.md) · [Test](check.py) · [Output](check_output.txt)

**Partial result.** The Gaussian endpoint is equivalent to the following one-variable problem. Find an entire $f:\mathbb C\to\mathbb C^2$ with

$$
 \|f(x+it)\|\le C e^{-a x^2+B t^2},\qquad a,B>0,
 \tag{1}
$$

whose simultaneous integer translates and integer modulates form an orthonormal system in $L^2(\mathbb R,\mathbb C^2)$. Completeness is not required. In this reduction a normalized twisted frame of quadratic growth always exists if the projector does, and is unique up to a constant phase and a torus character. No finite sum of polynomial times shifted, modulated or chirped Gaussians works, even with unrelated widths. The case of an infinite expansion remains open.

Zhang and Cui's [fixed proof, §§4–7](https://github.com/DelicateNorman/entire-chern-projector/blob/4a9bb5a062fb5e7679ae53340e05bdc1acf0d829/proof.tex) uses a twisted frame to construct a stretched-exponential example and a curvature argument to exclude some Gaussian rates. My main additional step is the converse at Gaussian growth. Holomorphic bundle equivalence alone supplies no growth bound on a frame. For context see [Bezrukavnikov and Kapustin](https://arxiv.org/abs/1808.07602) and [Toft on Zak transforms](https://arxiv.org/abs/1705.10619).

## 1. Starting with an arbitrary holomorphic frame

Write $Z=X+iY=(z,\zeta)$. A Gaussian projector extends to a periodic entire idempotent with $\log\|P(Z)\|\le C(1+|Y|^2)$ by completing the square in its Fourier sum. Write $s^\star(Z)=s(\overline Z)^\dagger$ for a column's reflected row. We have $P^\star=P$ by continuation.

There is a nowhere-zero entire column $s$ spanning the range, with

$$
 s(z+1,\zeta)=e^{2\pi i\zeta}s(z,\zeta),\qquad
 s(z,\zeta+1)=s(z,\zeta).
 \tag{2}
$$

Indeed, on the Stein manifold $\mathbb C^2/\mathbb Z^2\simeq(\mathbb C^*)^2$ take the abstract line with a frame upstairs transforming by (2). Its Chern class agrees with the range line because restriction to the real torus is a homotopy equivalence and the edge transition in (2) has winding one in the problem's convention. Equivalently the connection form of a unit frame changes by $2\pi i\,dX_2$ across the first period, giving the stated curvature integral. Topological equivalence of these lines implies holomorphic equivalence by the [Oka principle for line bundles](https://users.fmf.uni-lj.si/forstneric/papers/2020Approximation.pdf#page=41).

The periodic scalar $s^\star s$ is nowhere zero. Indeed $s^\star P=s^\star$, so the nonzero row $s^\star$ cannot vanish on the entire range. Its positive restriction to the real torus makes its logarithm single-valued on the quotient by the same homotopy equivalence. Divide $s$ by the square root positive on that torus. Then $P=s s^\star$ and $s^\star s=1$ everywhere.

## 2. Removing rapidly growing holomorphic gauges

Set

$$
 H(X,Y)=\log\|s(X+iY)\|+2\pi X_1Y_2 .
$$

The correction makes $H$ periodic in $X$ and is harmonic for the full four-dimensional Laplacian. We have

$$
 H(X,Y)+H(X,-Y)=\log\|P(X+iY)\|\in[0,C(1+|Y|^2)] .
 \tag{3}
$$

The difficulty is that either individual term could be large and negative. We remove a periodic pluriharmonic function odd under $Y\mapsto-Y$.

For a smooth function write
$L_{ij}=(\partial_{X_i}-i\partial_{Y_i})(\partial_{X_j}+i\partial_{Y_j})$.
The matrix $(L_{ij}\log\|s\|)$ is positive semidefinite by holomorphicity, as follows directly from the squared norm formula. The correction to its matrix is constant with zero trace and zero quadratic form on real vectors. Thus $\Delta H\ge0$, and the $X$-average $H_0(Y)$ is convex since averaging the real directional Levi forms gives its real directional second derivatives. Its supporting affine plane at zero and (3) give $|H_0(Y)|\le C(1+|Y|^2)$.

The positive measure $\Delta H\,dX\,dY$ on a real period times any unit ball about $Y_0$ has mass at most $C(1+|Y_0|^2)$. Integrate against a smooth cutoff in $Y$ dominating that ball and move the Laplacian onto it after averaging in $X$. Every matrix entry $L_{ij}H$ has the same local absolute integral bound by positivity before the constant correction.

For each nonzero Fourier frequency $n\in2\pi\mathbb Z^2$ in $X$ let $H_n$ be the coefficient, $a=|n|$ and $F_n=(\Delta H)_n$. Define the tempered solution

$$
 T_n=-\int_0^\infty e^{-a^2 t} e^{t\Delta_Y} F_n\,dt,\qquad
 (\Delta_Y-a^2)T_n=F_n .
$$

It has local $L^1$ norm on any unit ball about $Y_0$ at most $C(1+|Y_0|^2)$ uniformly in $n$. Indeed translate that ball against the heat kernel, apply the local bound on $F_n$, then integrate the resulting $C(1+|Y_0|^2+t)$ against $e^{-a^2t}$. The equation follows by integration in $t$ in distributions.

Put $R_n=H_n-T_n$, so $(\Delta_Y-a^2)R_n=0$. Rotate the two real coordinate directions to parallel and perpendicular to $n$, with corresponding $Y$ coordinates $u,v$. The Fourier coefficient of $L_{12}H-L_{21}H$ in those directions is $-2a\partial_v H_n$. Hence $\partial_v R_n$ is tempered, as the Levi coefficients and $T_n$ are tempered. It satisfies the same homogeneous equation, which has no nonzero tempered solution by Fourier transform. Thus $R_n$ depends only on $u$. By (3), $R_n(Y)+R_n(-Y)$ is also tempered and homogeneous for this operator, so vanishes. It follows that

$$
 R_n(Y)=c_n\big(e^{n\cdot Y}-e^{-n\cdot Y}\big).
$$

These coefficients decay faster than any exponential in $|n|$. Indeed on every fixed bounded $Y$ region, the $L^1$ norms of $R_n$ are uniformly bounded by those of $H_n,T_n$. A ball of radius one centered at $(B+2)n/a$ gives $|c_n|\le C_B e^{-Ba}$ for every $B>0$. Reality gives $c_{-n}=-\overline{c_n}$. Consequently

$$
 F(Z)=-2\sum_{n\ne0}c_n e^{in\cdot Z}
$$

is periodic entire, $F(\bar Z)=-\overline{F(Z)}$, and the real part of $F$ has exactly the coefficients $R_n$ and zero mean. Replace $s$ by $e^{-F}s$. This preserves (2), $s^\star s=1$ and $P$. For the corrected $H$ the only coefficients left are $H_0$ and $T_n$.

Finally convolve this corrected $H$ locally in four real variables with a smooth nonnegative radial unit-mass kernel supported in the unit ball. The resulting average dominates $H$ by subharmonicity. Each Fourier mode contributes at most $C_N(1+a)^{-N}(1+|Y|^2)$ by integration by parts in the kernel's $X$ variables and the local $L^1$ bounds, including the zero mode with $a=0$. Summation yields

$$
 \|s(X+iY)\|\le C e^{C|Y|^2}\quad (X\text{ in the unit square}).
 \tag{4}
$$

For uniqueness, two such frames differ by an entire periodic nonvanishing scalar. Its log modulus is harmonic, periodic and of at most quadratic growth in both signs by (4) and $s^\star s=1$. Every nonzero Fourier coefficient vanishes by the tempered homogeneous equation above. The remaining log modulus is affine in $Y$ by pluriharmonicity and vanishes on $Y=0$. The Cauchy–Riemann equations and periodicity now give a constant unit scalar times $e^{in\cdot Z}$.

## 3. From the frame to one real coordinate and back

Expand $s$ in its periodic second variable. By (2) the result is

$$
 s(z,\zeta)=\sum_{j\in\mathbb Z}f(z+j)e^{-2\pi i j\zeta}
$$

where $f$ is the zeroth coefficient. Shifting the $\zeta$ contour and optimizing its imaginary part in (4) gives $\|f(x+j+it)\|\le C\exp(Ct^2-cj^2)$ for $0\le x\le1$. This implies (1). Conversely (1) gives a normally convergent entire series of this form satisfying (2) and (4) by completing the square.

On the real square the Fourier coefficients of $\|s\|^2$ are, up to sign conventions, the integrals

$$
 \int_\mathbb R f(t)^\dagger f(t+j)e^{2\pi i m t}\,dt,\qquad j,m\in\mathbb Z.
$$

Thus the unit norm condition is precisely orthonormality of the integer time-frequency translates. Conversely that condition gives $s^\star s=1$ by continuation. Then $P=s s^\star$ is periodic, has the required Chern number by (2), and has Gaussian Fourier decay by shifting both contours in (4). This proves the equivalence.

## 4. Finite Gaussian superpositions fail

Suppose both components of $f$ are finite sums of $p(z)e^{-A z^2+Bz+C}$ with polynomial $p$ and $\Re A>0$. Already the $j=0$ condition in §3 is impossible. The Fourier transform of $\|f(t)\|^2$ at integer $m$ is a finite sum of terms

$$
 p_\ell(m)e^{-a_\ell m^2+b_\ell m},\qquad \Re a_\ell>0
$$

by Gaussian integration and differentiation. It must vanish at all positive integers and equal one at zero.

In fact any such sum vanishing on the positive integers also vanishes at zero. Order the terms by smallest real quadratic decay, then largest real linear growth and then highest polynomial degree. Divide by the leading real exponential and power of $m$ in this order. The top group of leading monomials gives a sum of pure quadratic phases (linear phases included) tending to zero on the integers.

Such a phase sum must vanish identically there. Group phases whose quadratic and linear coefficients differ by rational multiples of $2\pi$ and choose a common denominator $M$. Along $m=Ml+r$ for each residue $r$, ratios within a group are constant. Ratios between different groups have zero Cesàro mean by Weyl's polynomial equidistribution theorem, since some nonconstant coefficient remains irrational in turns. The mean square of the sum along this progression is therefore the sum of squared moduli of the group amplitudes. It is zero, so all amplitudes vanish, including on the progression through zero. Remove those leading monomials and repeat finitely many times. This proves the contradiction at zero.

This excludes a natural finite family of analytic windows. It does not classify or rule out general entire windows satisfying (1).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, sympy 1.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
