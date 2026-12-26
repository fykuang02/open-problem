# PC-15502 · A finite-repulsion spiral trial below the endpoint Slater coexistence energy

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015502/)

Set $t=1$, hopping $\alpha=t'/t$ on the $(1,1)$ diagonal only, $U=100$, electron density $n_*=23/25$. For
$$
|\alpha-0.6|\le 1/20000
$$
a homogeneous planar $Q=(\pi/2,\pi/2)$ Slater spiral has lower energy density than **any mixture** of the homogeneous planar endpoint Slater states at $Q=0$ or $Q=\pm(2\pi/3,2\pi/3)$ with the same overall density. The constituent densities may vary anywhere in $[0,2]$. At $\alpha=0.6$ the separation is at least $0.00075$ per site. Thus an intermediate pitch survives a test against density redistribution between these endpoints in this variational class. The trial energy is an upper bound on the actual Hubbard ground energy. The endpoint lower bounds concern only the specified class. Correlation energies, stripes, conical textures and other pitches could change the ordering.

The comparison uses the original finite-$U$ Hamiltonian with nonzero double occupancy. The density is held fixed in the two-dimensional limit. [Sharma et al.](https://arxiv.org/abs/2508.08410) studied the frustration-driven evolution using cylinders and variational instabilities. Related spiral variational work on the [anisotropic triangular lattice](https://arxiv.org/abs/1403.4497) addresses a different regime. The test here uses a common supporting line for competing phases, so comparison at just the target density is unnecessary.

## Rotating frame

Allow every particle-number-conserving Slater determinant invariant under translations in the spin frame rotated about $z$ by $Q\cdot r$, with the uniform rotating-frame moment in the plane. Choose its direction along $x$. Write $n$ for the density and $M\ge0$ for twice the moment. At $Q=0$ global spin rotation covers any uniform direction. We use normalized integrals over the momentum torus, with $x,y$ momentum coordinates and $Q=(q,q)$. The kinetic symbol is $e\,1+d\,\sigma_z$ up to interchanging the spin labels, where
$$
\begin{aligned}
e&=-2\cos(q/2)(\cos x+\cos y)-2\alpha\cos q\cos(x+y),\\
d&=2\sin(q/2)(\sin x+\sin y)+2\alpha\sin q\sin(x+y).
\end{aligned}
$$
These are the half-sum and half-difference of the dispersions shifted by $\pm Q/2$. The on-site one-body matrix is $(n1+M\sigma_x)/2$, so Wick's rule gives interaction energy $U(n^2-M^2)/4$. All formulas also apply to thermodynamic limits by convergence of the momentum sums or by passing to a matrix occupation $0\le P(k)\le1$.

## A concrete upper bound at intermediate pitch

At $q=\pi/2$ occupy the lower eigenvector of $e\,1+d\,\sigma_z-K\sigma_x$ on an inversion-symmetric momentum set $\Omega$ of measure $n_*$, where $K=Un_*/2=46$. Then $M=\int_\Omega K/\sqrt{K^2+d^2}$, with the $z$ component canceling by inversion. Adding the original interaction gives exactly
$$
E_{\rm tr}=\int_\Omega(e+K-\sqrt{K^2+d^2})-\frac U4(n_*-M)^2.
$$
The upper bound used here is
$$
E_{\rm tr}\le\int_\Omega f+\frac{25(68/25)}{92^3},
\qquad f=e-d^2/92 .
\tag{1}
$$
Indeed $\sqrt{1+z}\ge1+z/2-z^2/8$ for $z\ge0$, $|d|<5$ and $\int d^2=68/25$ at the central hopping. The moment $M\ge n_* K/\sqrt{K^2+25}$ gives a Bragg contribution $S(Q)/V\to M^2/8$ for $V$ sites. The disconnected cosine supplies this value and the connected Slater term contributes $O(1)$ to $S(Q)$ by the squared one-body projector sum. The spinor tilts depend on momentum, hence $M<n_*$ and double occupancy is positive.

Use the $400^2$ equal square cells from [the certificate](check.py). Choose the $n_*400^2$ cells with smallest tabulated midpoint values of $f$, pairing inversion partners at ties. The choice need not minimize the exact band. This defines the full set $\Omega$. Ordinary finite tori with compatible lengths approximate it, and rounding an $o(V)$ boundary set of momenta has vanishing energy cost. Equation (1) including integration errors gives $E_{\rm tr}< -0.2283675$.

## A common lower line for all endpoint densities

Take $\mu=2.31$ and bound $E-\mu(n-n_*)$. The bare kinetic energy is at least $-5.2n$. For $n<0.25$ this suffices by repulsiveness. For $n\ge0.25$ and $M<0.17$ use $-5.2n+25(n^2-0.17^2)$ before subtracting the same line. Both lower bounds exceed zero after subtraction, as is seen at $n=0.25$ and by monotonicity on the respective intervals.

For $M\ge m_0=0.17$ put $K=UM/2$. Subtract $K\sigma_x$ from the kinetic matrix, compensating by changing the constant to $U(n^2+M^2)/4$ in the total energy. Shift the two eigenvalues by $+K$, leaving the constant $U(n-M)^2/4$. For any $\lambda\le\mu$ the upper shifted band is above $\lambda$ since $2K\ge17$ and $e\ge-5.2$. The lower shifted band is at least $e-d^2/(UM)$. Bound the grand energy at each momentum by filling all negative eigenvalues relative to $\lambda$. Thus
$$
E\ge \lambda n+\int\min(e-\lambda,0)
+\frac U4(n-M)^2-\frac{A}{UM},
\qquad A=\int d^2 .
$$
Using $1/M=1/n+(n-M)/(nM)$ and completing a square gives, on $l\le n\le u$,
$$
E-\mu(n-n_*)\ge
\mu n_*+(\lambda-\mu)u+\int\min(e-\lambda,0)
-\frac A{Ul}-\frac{A^2}{U^3 l^2 m_0^2}.
\tag{2}
$$
For the uniform endpoint use $A=0,\lambda=\mu$. For either 120-degree endpoint $A=3.54$ and $e=-\cos x-\cos y+0.6\cos(x+y)$. The following lower bounds round down.

| Density interval | $\lambda$ | Lower bound from (2) |
|---|---:|---:|
| Uniform, all remaining densities | 2.31 | -0.226203 |
| 0.25 to 0.50 | -0.30 | 0.382203 |
| 0.50 to 0.80 | 1.05 | -0.150211 |
| 0.80 to 0.90 | 1.75 | -0.214923 |
| 0.90 to 0.94 | 2.05 | -0.225979 |
| 0.94 to 2.00 | 2.31 | -0.227613 |

Averaging the line cancels its slope at the target density. The bounds apply to macroscopic domains with negligible interface energy per site. Each normalized state has energy Lipschitz constant at most 2 in $\alpha$ from the bond norm. Even allowing a conservative total constant 8 for the energy difference, the indicated hopping interval preserves the strict separation.

## Error certificate

The program uses integer or rational arithmetic for all inequalities. Its trigonometric table uses the alternating arctangent bounds in Machin's formula and the cosine Taylor polynomial through degree 32 on $[-\pi,\pi]$. The angle and Taylor errors are each below $10^{-15}$ and values are rounded to multiples of $10^{-10}$. The square root of two is truncated on the same grid. Substitution in $e,d$ gives errors below $10^{-8}$ in every tabulated energy, allowing also for the integer divisions. For example $|d|<5$ and errors less than $10^{-9}$ in $d$ change $d^2/92$ by less than $2\cdot10^{-10}$.

For the trial, each pure second derivative of $f$ is bounded by 4 by direct differentiation. Two one-dimensional midpoint estimates on each cell give error at most $4\pi^2/(3\cdot 400^2)$ in the normalized sum. For the endpoint integrands, at each fixed other coordinate the function is a clipped first harmonic of amplitude at most $B=2.2$ or $1.6$ respectively. Its derivative has variation at most $6B$, counting the two clipping jumps. The nonzero Fourier coefficients are bounded by $6B/(2\pi k^2)$ by two integrations by parts in the measure sense. Only multiples of 400 alias in a periodic grid mean. Summing and applying the estimate in both coordinates gives $2\pi B/400^2$. These errors are included before comparing the bounds.

Run `python -B -I -X utf8 check.py` and compare [the output](check_output.txt). The numerical enclosures certify the inequalities within this restricted comparison. Establishing a true spiral phase would additionally require controlling the correlated competitors and the exact ground-state structure factor.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
