# H15 · Independent verification of the two matrix inequalities

[The second verifier](audit_cones.py) reads only the literal parameter tuples from [verify_station.py](verify_station.py) and [verify_nambu.py](verify_nambu.py) by parsing their Python syntax trees. It implements its own interval partition, moment sum, trigonometry, polynomial arithmetic, positive matrix tests and weighted bound. The file order and the units of the integers follow [STATION, Section 6](STATION.md#6-integer-enclosures-and-replay).

~~~text
python -IBSO verify_station.py --replay H15-station-v1.bin.gz
python -IBSO audit_cones.py H15-station-v1.bin.gz
~~~

Each step uses the Python standard library only. Both checks assume the [two open-strip comparisons](STRIP.md). The second verifier checks the half-filled trial using the coefficient $\binom{2j}{j}/((2j-1)4^j)$ of the square-root loss and integer-scaled moments of $(232551-10000 h^2)/360000$.

## Independent arithmetic

Let $Q=10^{16}$ and $U=10^8$ for this check. The grid cosine values use a rational lower approximation $\pi_0$ to $\pi$ with error below $10^{-24}$. To prove this, the program uses alternating partial sums in the identity $\pi=16\arctan(1/5)-4\arctan(1/239)$. The identity follows by doubling twice to obtain $\tan(4\arctan(1/5))=120/119$, then subtracting $\arctan(1/239)$ to get tangent one in the first quadrant. On the first quadrant evaluate the Taylor polynomial for cosine through order 31 at $\pi_0 j/n$. The total analytical error is at most $2^{32}/32!+10^{-24}<1/(2Q)$. Rounding to the nearest unit of $1/Q$ and reflecting gives error below $1/Q$ on the entire grid.

The verifier expands each cosine product into **signed** Laurent frequencies, including multiplicities at zero, and multiplies by ordinary convolution. The kernel coefficients in [STATION, Section 5](STATION.md#5-exact-interpolation-of-the-momentum-polynomial) equal the coefficients of degree $242+l$ in $(1+x+\cdots+x^{121})^4$. They are recomputed by inclusion and exclusion from the expansion of $(1-x^{122})^4/(1-x)^4$. Their ratios rescale the signed coefficients in both coordinates. For the two outside intervals only first harmonics occur per coordinate, so the rescaling there is the polygon radius of [NAMBU, Section 4](NAMBU.md#4-a-finite-certificate-for-the-entire-brillouin-zone).

After combining conjugate frequencies, each scalar polynomial is sampled as a sum of terms $a\cos((ix+jy)\pi/n)$ at grid indices $x,y$. The program verifies $\sum |a|\le200$ and at most 169 terms. Each $a$ is rounded to the nearest unit of $1/Q$ and the final sum to the nearest unit of $1/U$. Since all tabulated cosines are bounded by one in modulus, the scalar error in units of $1/U$ is at most
$$
 \tfrac12+(200+169)U/Q .
$$
Each matrix entry uses at most three such contributions. Multiplication by 12 gives a bound below seven for the operator error on the scaled four by four matrix.

Let $y$ be the stored candidate and put $Z=y+64I$ at interior tests or $Z=y$ at the two tails. For its own integer approximation $k$ to the scaled exact matrix, the second verifier checks
$$
 Z\succ0,\qquad Z+k-7I\succ0 .
$$
This suffices for the exact cones at $Z/U$. The test expands leading principal determinants directly. In particular the last determinant uses $j\det B-v^T\operatorname{adj}(B)v$ for a leading three by three block $B$, last column $(v,j)^T$. After summing all ten upper-triangle entries with integer multiplicities the verifier evaluates both extremes $2\operatorname{Re}d=\pm1$ and selects the larger bound.

## Recorded results

The independent pass over the saved stream gave the following results.

~~~text
PASS half filling, upper in millionths -465877
PASS 00 upper in millionths 378197 at mu in millionths 1573800 interior tests 4
PASS 0pi upper in millionths 161724 at mu in millionths 750000 interior tests 34
PASS 764456 pairs of positive matrices, independent integer replay
~~~

The numerical proposal is allowed to vary. The tested strict thresholds are $0.37820$ and $0.16173$. The analytic arguments for stationarity, interpolation and the infinite-volume limit are in [STATION](STATION.md).
