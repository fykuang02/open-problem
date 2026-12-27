# Independent audit of the H19 long-wavelength bound

Use the notation of [the main proof](README.md). Run the self-contained check with Python 3.10 or newer.

~~~text
python -I -B -S -O audit_integral.py
~~~

[The script](audit_integral.py) takes a different route to the two projected energy estimates. It uses a finer full-period grid, inscribed chords, integer half-angle intervals and a positive semidefinite test at each node. It imports neither of the other H19 checkers.

## 1. Assumptions and the upstream certificates

The essential H13 input is a bound on the grand energy at one prescribed field. In [the pinned H13 Lean source](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H13-energy-lower/Solution.lean), lines 1521–1524 give the sufficient functional inequality. The proof of `v2_main` introduces a general symmetric ground-state functional at line 11401 and discharges that inequality at lines 11476–11480. With the parameters of line 23765 one obtains
$$
 \mu_0=(2M-\kappa)/(2L)=1041466727786596844/576460752303423488,\qquad
 B=-162613/200000 .
$$
Here $L$ is a certificate integer. Section 5 of the main proof constructs the requisite functional by taking the infinite-volume limit of **full-Fock-space** ground states of $H-\mu_0N$. This step is necessary for local tests that change particle number. The resulting statement is $e(x)\ge B+\mu_0(x-7/8)$ on the entire density interval. The final fixed-count H13 theorem alone would only bound $e(7/8)$.

The [H3 trial construction](../H3/submission/wang/TRIAL.md) supplies $T=-858591473/10^9$ as an upper bound on $e(3/4)$. Tiling by a fixed-count strip gives zero expectation for hopping between strips and suffices along a sequence of sizes. Uniform convergence of the mean-density minima then gives the desired variational comparison. The audit independently checks the half-filled Slater estimate with a degree-24 expansion. The order-$2j$ adjacency moment counts closed walks of length $2j$ from the origin. Under the coordinates $(x+y,x-y)$ each step independently changes each coordinate by $+1$ or $-1$, giving $\binom{2j}{j}^2$ walks. The coefficients of $1-\sqrt{1-z}$ are $\binom{2j}{j}/((2j-1)4^j)$ for $j\ge1$. The remainder is at most the first omitted term at $z_0=1-(7/12)^2$ divided by $1-z_0$.

Two optional arguments check the identities of the upstream files, allowing CRLF line endings.

~~~text
python -I -B -S -O audit_integral.py --h13 PATH_TO_SOLUTION_LEAN --trial34 ../H3/submission/wang/trial34.json
~~~

The first argument points at the H13 source linked above. The second test checks the stored H3 norm and energy comparison by integer arithmetic. These checks do not rebuild Lean or repeat the strip tensor contraction. The [H3 reconstruction](../H3/submission/wang/verify34.py) is a separate upstream certificate.

## 2. Independent lower sum for the projected energy

For each momentum use the two projected annihilators in Section 6 of the main proof. Their Gram matrix is bounded above by $D_p$ by the other CAR ordering. The off-site anticommutators vanish because each projected annihilator is odd on its own site. The integral of the off-diagonal Gram entry vanishes because the two occupancy projectors on one site are orthogonal. This justifies using an unrestricted real off-diagonal multiplier. Both spin species enter the kinetic coefficient $-4(\cos u+\cos v)$, while the onsite interaction counts each doublon once.

Keep $F_p$ as in Section 6. It is a concave function of the two cosines with slope in $[-4,0]$ in each coordinate. Let $N=1024$ and consider the regular inscribed $N$-gon on the unit circle. For each angle, take the intersection of its ray with the corresponding polygon edge. Draw one endpoint of this edge at random with probabilities given by the barycentric coordinates of the intersection. Conditional on the angle, the mean of the drawn cosine differs from the original cosine by at most $1-\cos(\pi/N)$, since the intersection radius is in $[\cos(\pi/N),1]$. For a uniform angle, every endpoint has probability $1/N$ by rotational symmetry.

Apply this construction independently in both coordinates. The Lipschitz estimate followed by concavity gives
$$
 \langle F_p\rangle \ge \frac{1}{N^2}\sum_{a,b=0}^{N-1}
 F_p\big(\cos(2\pi a/N),\cos(2\pi b/N)\big)
 -8(1-\cos(\pi/N)).
$$
Here the original angular average is unchanged on replacing $[0,\pi]^2$ by the full period. The script uses $2^{84}$ as the interval scale. It encloses cosines by iterating the positive half-angle square root on $[0,\pi/2]$ and reflecting the other half. Monotonicity permits replacing both cosines by the upper endpoints, and the lower endpoint of $\cos(\pi/N)$ bounds the error term from above.

At each node the matrix $D_p^{1/2}KD_p^{1/2}$ is multiplied by a positive integer $R=100\cdot 2^{84}\operatorname{den}(p)$. Denote its resulting diagonal entries by $a,d$ and the squared modulus of its off-diagonal entry by $w$. For a proposed integer $y$ the tests are
$$
 y\le0,\qquad y\le a+d,\qquad a-y,d-y\ge0,\qquad (a-y)(d-y)\ge w .
$$
They bound $y$ by zero, the trace, and the smaller eigenvalue, respectively. The smallest of these three quantities is the sum of the negative eigenvalues. Thus $y/R$ is a valid lower bound regardless of the eigenvalue signs. An integer square root merely proposes the candidate. The tests certify it. Equal cosine values are aggregated with their multiplicities, summing to $N^2=1048576$ ordered node pairs at each density.

## 3. Numerical implications with rational rounding

| Density | Certified energy lower bound | Threshold used in the proof |
|---|---:|---:|
| $0.46$ | $-1.151535873$ | $-1.152$ |
| $0.47$ | $-1.161162479$ | $-1.1614$ |

The field comparisons use only the weaker thresholds on the right. The script checks strict positivity of $e(x)-T+(3/4-x)\mu$ with the corresponding lower bounds on $e(x)$ and $\mu$. Convexity excludes every density at or below $x$ from the contact set. For the remaining amplitude estimates, inscribed and circumscribed regular polygons with $2^{16}$ sides give lower and upper bounds for $\pi$ from half angles. The sinc argument lies in $(0,1)$, so the decreasing sinc is bounded from above by $1-z^2/6+z^4/120$ at a lower endpoint $z$. The resulting upper bounds rounded up to billionths are $0.226973235$ and $0.227753134$. The other case gives $0.226$ directly. All three are strictly below $0.2278$.

The finite tests do not check the compactness, localization and equidistribution arguments. The improvement applies to nonzero torus momenta approaching zero. It does not give the H19 target $0.14$ for general momenta.
