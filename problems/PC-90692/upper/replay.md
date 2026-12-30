# Additional checks at the reference coupling

The [continuation bound](note.md) is conditional on the reference argument from [Liu #13389, pinned version](https://github.com/theodoretliu/ising-3d-upper-bound/blob/75124e66e3569183441daa9021b497d4439df027/proof-upper.md). This appendix reports a separate finite replay of the exact-coefficient case B at $r_0=626/401$. It uses the same numerical certificate. The source paper supplies the analytic reductions, enumerated conditions, geometry and normalizations. Neither the reported reference margin nor a critical exponent is used to calculate the new margin.

## Reproduce

Run in this directory with Python, NumPy 2 and Numba. Use a fresh working copy for generated arrays. Allow at least 1 GB of free disk space. All commands with explicit acceptance tests were run with Python optimization enabled.

~~~text
python -I -B acquire.py
python -I -B -OO continuation.py
python -I -B -OO green.py
python -I -B -OO window.py
python -I -B -OO blocks.py
python -I -B -OO spectral.py
python -I -B -OO integrals.py
python -I -B -OO positive.py
python -I -B -OO words.py
~~~

The first command checks or retrieves a SHA256-pinned archive. The parser also checks the hash of the uncompressed numerical file. The generated JSON and NumPy tables are scratch files reused between commands. They have no independent authority. In particular, regenerate the window and block files before the final check. This appendix covers the zero-displacement test only. The optional arguments in exploratory functions are not part of the certificate.

## Window and block reductions

The linear class sums use the exact rational weights of reference §8. [gram.py](gram.py) splits integer entries of magnitude below $2^{52}$ in signed high and unsigned low limbs at radix $2^{26}$. Each dot product has fewer than $2^{10}$ entries. Their four partial products are calculated separately and recombined with arbitrary-size integers. As a diagnostic a selection of entries is also computed directly.

[window.py](window.py) registers every signed permutation of each shape after translation by its coordinatewise minima. The three Gram families and the spin-flip rows together yield 14,690 classes. These include the empty set, 146 two-point classes, 7,080 classes with 170,607 placements on the window, and 7,463 free classes. The total free charge after aggregation is approximately $4.9510539039383\times10^{-6}$. The exact charge is retained.

[blocks.py](blocks.py) checks the three plane geometries, computes 283 Gram blocks and enumerates the shell orbits. Each partial dot product of block rows is bounded by the maximum squared norm by Cauchy–Schwarz. The code checks that even after summing over the appropriate symmetry group the total fits a signed 64-bit integer. It finds 271,632 representatives of the $2^{22}$ shell words under axial symmetries and simultaneous sign reversal. For the smaller seven-site block it stores both values of the missing spin and the corresponding count of agreeing incident edges.

## Spectral and integration diagnostics

[spectral.py](spectral.py) collects the contributions of the diagonal reflection and the two remaining Fourier row types at their exact displacements, groups the coefficients by orbit and adds the empty and pair coefficients from the window and the supplied linear polynomial. Its three matrices have at most 2,676 rows and 1,107 columns, with maximum absolute entry below $2^{34}$. In the radix-$2^{24}$ inner products even a sum of two cross products per column is bounded by $2\cdot1107\cdot2^{48}<2^{60}$. Each inner product limb is then split at $2^{30}$ before summing signed multiples of size at most two over pairs of rows. The accumulation remains below $2^{63}$. The final combination is exact. The checks include direct identities for the total contributions of each family and the zero-plane constant.

There were 1,041 nonzero orbit weights. The sum $P(0)$ was about $1.0000019414357693$. The code checks its sign exactly. To test the full polynomial in cosine coordinates, [positive.py](positive.py) transforms to Bernstein coordinates of degree 30 in each variable. For $t=(1+x)/2$, the $j$-th coefficient of $T_k(2t-1)$ at degree $k$ is $(-1)^{k-j}\binom{2k}{2j}/\binom{k}{j}$, by the real part of the binomial expansion. Elevate to degree 30, average over permutations and clear denominators. The scaled initial lower controls are rounded down at $2^{43}$. Every bisection takes the floor of a midpoint, with magnitudes bounded by $2^{61}$. Using permutation symmetry, it suffices to cover boxes meeting the sorted coordinate chamber. All accepted boxes have nonnegative lower controls. The smallest lower control, expressed in units of $2^{-48}$, is 14,314,656.

The [rational Green table](green.md) gave 1,981 cubic entries through distance 38 with largest width $2\cdot2^{-190}$. [integrals.py](integrals.py) implements reference (7.2)–(7.4) in units of three times the auxiliary potential $H$. The three possible positions of an axis in the coordinate telescoping sum give identical multiplicity after the cubic integral. The code checks the zero sums of the deficit coefficients and rounds outward only when printing. It verifies $J_0+\chi_0\le J^*$ with excess below $10^{-15}$ and verifies each of the eight deficit coefficients within $10^{-15}$ of the corresponding rational centre in [local.py](local.py).

## Full shell calculation

[local.py](local.py) constructs the rational local tables, sums over the 48 signed permutations and discards odd Walsh terms by global spin symmetry. It multiplies the absolute maximum in each table by $10^{-15}$ and charges the sum to every bound. The local cone additions at the reference coupling were all zero. [words.py](words.py) rounds the 298,202 combined even coefficients to the nearest multiple of $2^{-44}$. Thus the total additional cost is at most $298202/2^{45}$ since each character has modulus one. The absolute aggregate of rounded integers is checked below $2^{63}$ before the two Walsh transforms. Every intermediate coefficient is a signed subsum.

For a fixed shell representative, group the 256 interior assignments by their number of agreeing bonds, from zero to 41. Split the signed Walsh values again at $2^{30}$ before summing the groups. Both 256-term limb sums fit in 64 bits. Evaluate the resulting integer polynomials with powers $626^j401^{41-j}$. For the large block the Gram sum uses a denominator $2^{18}\cdot16$. For the smaller block it uses $2^{18}\cdot96$ with the two missing-spin weights proportional to $r_0^k$ and $r_0^{5-k}$. Consequently the common multiplier in the code for the combined integer block term is $2^{44-23}/3$.

The lower margin after charging the free classes, interval widths and coefficient rounding has floor **75,125,247,897,689** at scale $10^{18}$, attained at word **914221**. This certifies a lower bound strictly greater than $3/40000$ in the reproduced arithmetic. An earlier 43-bit trial gave $75,116,775,623,909$ at the same scale and the same word. Although positive, it missed the preset diagnostic band $(0.00007512,0.00007514)$. The 44-bit calculation satisfies the original band without changing the acceptance threshold. These are lower margins with explicit error charges. They need not agree to the last digit with the unrounded margin.

The replay checks concrete numerical parts of the pinned argument. It is not a formal verification of all 17 conditions or the underlying infinite-volume theory. The upper endpoint stated in this directory remains conditional on the hypotheses given in [the continuation note](note.md).
