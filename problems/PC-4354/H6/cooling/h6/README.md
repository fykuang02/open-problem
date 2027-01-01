# PC-4354 H6 · Pair decay for T ≥ 0.24471

[Written proof](PROOF.md) · [Exact endpoint envelopes](bounds.json) · [Two refined corners](peak.json) · [Final comparisons](verified.txt) · [Arithmetic audit](audit.txt) · [中文记录](log.zh-CN.md)

**Base estimate.** On even periodic squares with onsite repulsion 8 and hopping 1, take the normalized nearest-neighbor singlet d-wave operator of [§1](PROOF.md). For all $T\ge0.24471$ our bound is
$$
|\langle\Delta_i^\dagger\Delta_j\rangle|\le C(1+r)^{-0.2500002}.
$$
The constant is uniform in size, temperature, and the two spin counts. The fixed total number and both grand canonical cases follow by mixing spin sectors. This includes density $7/8$. The next [H6 milestone](https://openrsi.foundation/openrsi-physics/hubbard-2d/H6/) of $0.20$ remains open. No claim is made about a critical temperature. The proof requires expert review, with exact finite calculations below.

| Sufficient temperature | Guaranteed exponent | Extra residual grouping |
|---:|---:|---|
| 0.24480 | 0.2500175 | None |
| 0.24472 | 0.2500100 | First vertices of s4 and s5 |
| 0.24471 | 0.2500002 | First vertices of s4 and s5 |

The accepted [#9451](https://github.com/OpenRSI-Foundation/physics-commons/issues/9451) of Xiao Huang reaches $0.245$. Its scope covers every fixed spin sector. The [H6 page](https://openrsi.foundation/openrsi-physics/hubbard-2d/H6/) checked on 30 December 2026 still displayed $0.24983$ in the top summary while listing #9451 among the accepted results. We use the lower of those published thresholds as the comparator.

## What changes

With each energy–entropy vector and auxiliary fixed, cooling changes only the direct and reversed Gram terms. Pairing an odd operator with its adjoint allows the addition of positive squares so the remaining terms nearly form anticommutators. Disjoint odd monomials then cancel. Any mismatch is charged in the exact remainder. A five-site star bounds the resulting coefficient of the temperature change. In the two critical cells the costs per unit temperature are at most $0.17273450$ and $0.23854850$. We also center the projected monomials and bound a few residuals on joint supports of up to six sites.

At $T=0.24471$ the limiting vertex is s5 at fields $(3.15,-0.85)$, with
$$
\kappa\le1.24629649265<1.24629679638
<\frac{16\cdot0.24471}{\pi\cdot1.0000008}.
$$
The final checker uses fractions. Its six-place upstream display truncates the limiting exponent to 0.250000, so the exact comparison and the line giving $1250001/5000000$ are included.

The vacuum gives a limitation on how much can be achieved by reestimating these correction terms alone. At the s4 vertex, keeping the original energy–entropy and square coefficients fixed and using an operator estimate on the remaining contribution at $0.20$ forces a bound above $1.2192$. The target costs at most $1.01860$. [§6](PROOF.md) specifies this restricted class and its exceptions.

## Dependence on prior work

* **Analytic inputs.** The logarithmic rotation and angular estimate were introduced in [#5393](https://github.com/OpenRSI-Foundation/physics-commons/issues/5393). Jiewen Wang's [#6249](https://github.com/OpenRSI-Foundation/physics-commons/issues/6249) introduced the local dressing and the thermal test framework. The cutoff estimates in [#6492](https://github.com/OpenRSI-Foundation/physics-commons/issues/6492) and the [two-field reduction](../REDUCTION.md) are used at the new parameters as explained in [§1](PROOF.md). In particular, both spin counts are fixed, and the neutral algebra must preserve them separately. No polarization-window inference is used. The reduction requires a compact positive-temperature strip, uniform angular slack, and strict radial inequalities.
* **Finite inputs.** [#9451, pinned commit](https://github.com/xiaohuang-6/pc-4354-h6-l5-dressed-0245/tree/a9416299d5095362c8142459847914a8b165cf0d) supplies the amplitude $-176/4096$, operator lists, vectors, and stationary multipliers for c and d. The reused [field checker](https://github.com/xiaohuang-6/pc-4354-h6-l5-dressed-0245/blob/a9416299d5095362c8142459847914a8b165cf0d/check_field.py) builds its CAR tables, tests charge, subgroup and spin, performs rational elimination, validates the logarithm inequality, and supplies polygon operations. The [angular code](https://github.com/xiaohuang-6/pc-4354-h6-l5-dressed-0245/blob/a9416299d5095362c8142459847914a8b165cf0d/angular.py) uses [the original CAR module](https://github.com/xiaohuang-6/pc-4354-h6-l5-dressed-0245/blob/a9416299d5095362c8142459847914a8b165cf0d/check_dressed.py). The c and d numbers printed by #9451 do not establish the new strip. All endpoint coefficients here were recomputed. Folder a is unnecessary for this theorem.
* **New calculations.** The paired positive additions, star estimate, lifted cluster inequalities, and exact continuation checks are in this directory. The second pass shares the CAR tables and cluster routine. It independently tests the field forms by the original per-row formula, computes unbounded-integer products and sums, redoes spin contraction with fractions, and checks the star by a different occupation implementation at the two critical vertices. It cannot validate the compactness or heat kernel arguments.
* **Attribution.** See the [upstream licensing summary](https://github.com/xiaohuang-6/pc-4354-h6-l5-dressed-0245/blob/a9416299d5095362c8142459847914a8b165cf0d/LICENSE), which identifies code under Apache 2.0 and text and certificate data under CC BY 4.0. The [final estimate](../h6star/README.md) uses the same external inputs.

## Reproduction

From this directory, CPython 3.14.0 with NumPy 2.4.3 and SciPy 1.17.1 was used. Run without optimization flags. One BLAS thread is used by the main contraction programs.

The quick check requires the pinned checker modules. Run the first command once to fetch and check the upstream inputs, and inspect the retrieved modules before continuing.

~~~text
python -I -B -S fetch.py
python -B verify.py
~~~

This checks the stored rational endpoint bounds, angular margin, vacuum test, and exact polygon cover. For a full rebuild, inspect the three pinned Python modules. The first command below checks the Git blob identifiers against the pinned tree and retrieves any missing inputs over HTTPS. All subsequent commands work offline with the inputs present.

~~~text
python -I -B -S fetch.py
python -B -u rebuild.py
python -B -u extend.py
python -B -u peak.py
python -B verify.py
python -B -u audit.py
python -I -B -S ../../spin-window/review/verify_angular.py
~~~

* [rebuild.py](rebuild.py) writes local tables c and d in compressed NumPy and JSON formats. [Rebuild output](rebuild.txt) gives the two sizes, 295335 and 30827 monomials.
* [extend.py](extend.py) contracts all 24 finite vertices at 0.245 and 0.319. It bounds the slope on each of the 15 cells with [star.py](star.py) and [star_verify.py](star_verify.py). The script rewrites [bounds.json](bounds.json), with the initial output in [run1.txt](run1.txt). The column called cut refers to the basic bound before cluster refinement.
* [peak.py](peak.py) uses [tail.py](tail.py), [shapes.py](shapes.py), and [cluster.py](cluster.py). It writes [peak.json](peak.json). See [peak.txt](peak.txt). Floating eigensolvers propose integer factors only. Minor differences in proposed factors can change low digits on other systems. Acceptance uses exact integer residuals for the factors actually chosen.
* [verify.py](verify.py) checks the inequalities and the coverage, including the elementary componentwise alternative for the angular sum. The last command in the full rebuild checks those componentwise row sums before insertion of the new amplitude. Its final scalar angle refers to the earlier amplitude.
* [audit.py](audit.py) performs a second check on the two sensitive vertices. Remaining scripts with exploratory output are outside the certificate chain.

