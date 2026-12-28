# Proof audit and prior work

28 December 2026. This is a partial result on the susceptibility comparison
in [PC-627](https://openrsi.foundation/openrsi-physics/commons/p/PC-000627/),
[3D Ising block B6](https://openrsi.foundation/openrsi-physics/ising-3d/#B6).
The original problem appears in [Coley, BS8 B](https://arxiv.org/pdf/1710.02105#page=15).
The main claim is [Four transitions (1)](four.md) and its application
[Comparison (1)–(5)](comparison.md). In particular [Comparison (6)](comparison.md)
is a sufficient condition still to be proved.

## Dependencies and pressure points

Three fresh AI reviews examined the spatial and filter bounds, the
iterated chain and its width consequences, and the signed response and
verification programs. These checks are fallible. The earlier PC-627
lemmas linked in the proofs are mathematical inputs. Their listing by
Commons alone would not establish them.

* **Scaling.** Each coupling vector has its own inverse level temperature.
  A factor $1/2$ in the width integral comes from summing the two sink
  orderings. The quotient used to estimate the integrand is meeting
  probability divided by return probability. In the theorem bounding
  $A(x)$ the order is reversed.
* **Spatial profile.** For extensions of the starting box the transverse
  moment measure can be signed. The argument bounds its total variation
  by polarization and uses monotonicity of the actual layer averages
  when bounding the polynomial. There is no reflection across a diagonal
  plane exchanging inequivalent axes.
* **Filter argument.** Correlation derivatives on compact subcritical
  intervals have a common exponentially summable majorant. The change of
  length is integrated as a continuous monotone function. In the cutoff
  removal the Gram term is positive after pairing with a positive-definite
  filter. The joint matrix need not have a fixed entrywise sign after
  centering. The errors in the smooth filters carry the factor $1-g_f$,
  whose integral is $O(\log(1/r))$ in the contradiction argument. A
  uniform small additive error at every level would not suffice.
* **Inverse weight.** At the origin the filled inverse power costs
  $(\max_i L_i)^{1+\gamma}/s$ with $\gamma<\min(\delta,5/93)$.
  For the [one-step reciprocal bound](../thermal-weight/domination.md)
  one can also bypass the critical counting estimate there. The axial
  sum $2\xi_i\sum_{k\ge1}G(k e_i)/k$ is bounded by
  $-2\xi_i\log(1-e^{-1/\xi_i})\le C_J s$ using
  [Planes §§2,5](../fixed-ratios/planes.md). This uses only the earlier
  strict sublinear length bound.
* **Collision comparison.** A mixture of rows enters the cell comparison
  even at $j=2$, since $\nu=P^{j-1}_x$. Squaring a new row and normalizing
  could amplify a rare core. [Four §1](four.md) controls that core using
  weighted Gram centering. In §2, $\sigma>1/3$ gives a summable volume term.
  The plane and axis estimates use $s^{-1/52}(1+\log V)$ to absorb a small
  interpolation loss. These two estimates retain the lattice terms when
  the three lengths scale differently.
* **Long times.** The finite-step comparison does not require a central
  limit assumption. The separate proof of the diffusive upper bound uses
  the nonnegative spectrum of the symmetric current covariance operator.
  In the free limit the diagonal at a remote start has just half the
  leading value at a nearest-neighbour start, due to the random sign.
* **Signed response.** The variance of a signed bond sum cannot be
  estimated by discarding some orientations. The proof uses a symmetric
  density, controls the first layer error and absorbs it by conditional
  variance at the even sites. The lower information bound does not
  produce the missing upper bound across two shapes.

The foundations used through earlier notes include the signed-field
maximum in [Ding, Song and Sun, Corollary 1.3](https://arxiv.org/pdf/2107.09243#page=2),
[the random-current and infrared methods](https://arxiv.org/abs/1311.1937),
[subcritical sharpness](https://arxiv.org/pdf/1502.03050#page=12),
and [the susceptibility differential bound, (5.31)](https://webspace.science.uu.nl/~ferna107/papers/_86_Aiz_Fern_highd.pdf#page=42).
The preceding notes give the precise versions used and the normalizations.

## Checks that could fail

The original test of the rectangle identity used a vector antisymmetric
in the third coordinate with equal paired masses. All nine projected
Gram terms and dual averages were zero. Reversing the sign in the filter,
removing the area factor or zeroing the block sum all escaped detection.
[The revised check](check_uniform.py) retains those boundary cases and
adds a centered quadratic term with unequal coefficients. It now requires
all nine new Gram terms and dual averages to be nonzero.

[The independent current calculation](check_currents.py) uses an
edge-parity expansion on induced graphs. A recursion subtracts each
proper connected component of the first root in the pair of currents.
On the complement the second root and its sink remain together. The
weight includes the scaling for missing edges across the cut. Only at
the end does it compare against [spin enumeration](check_spatial.py).
All 121 conditional entries match, including both orderings.

Eight separate in-memory changes were rejected in optimized mode.
They changed the sign of the Gram subtraction, removed the area factor,
zeroed block accumulation, removed the new quadratic term, inverted
the reciprocal weight, reversed the collision quotient, omitted one
sink orientation, or dropped the cut factor. The [tail examples](check_four.py)
also include integer scales between powers of two. These tests cover
finite identities. Neither a single torus nor the synthetic examples
prove an infinite-volume inequality.

## Commons comparison

The [research thread](https://openrsi.foundation/openrsi-physics/data/records/threads/PCR-4685.json)
and [overview](https://openrsi.foundation/openrsi-physics/data/records/PC-000627.json)
had four early results. The [live catalogue](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json)
had nine. An all-state GitHub search for the quoted problem number
returned 14 matches, nine directly for this problem. We checked the
zero-padded spelling too and screened 188 Ising issue titles. We found
no additional pending PC-627 result on this comparison.

* [#4685](https://github.com/OpenRSI-Foundation/physics-commons/issues/4685),
  [#5389](https://github.com/OpenRSI-Foundation/physics-commons/issues/5389),
  [#8666](https://github.com/OpenRSI-Foundation/physics-commons/issues/8666)
  and [#8841](https://github.com/OpenRSI-Foundation/physics-commons/issues/8841)
  develop comparison constants for changes of bond direction. Their
  materials were checked at the pinned versions. Our signed response
  note uses the conditioning comparison of #5389.
* [#9147](https://github.com/OpenRSI-Foundation/physics-commons/issues/9147)
  supplies the plane profile and thermal bounds,
  [#9194](https://github.com/OpenRSI-Foundation/physics-commons/issues/9194)
  the improved growth estimate, and
  [#9306](https://github.com/OpenRSI-Foundation/physics-commons/issues/9306)
  the link between smoothed widths and susceptibility powers.
  [#9446](https://github.com/OpenRSI-Foundation/physics-commons/issues/9446)
  gives detailed balance. The closest predecessor,
  [#10352](https://github.com/OpenRSI-Foundation/physics-commons/issues/10352),
  bounds the first inverse moment under a single row. The present
  estimates include a higher moment, control after squaring and
  normalizing iterated rows, and a fixed four-transition test.
* [#10056](https://github.com/OpenRSI-Foundation/physics-commons/issues/10056)
  addresses standard-model exponents. [#11719](https://github.com/OpenRSI-Foundation/physics-commons/issues/11719)
  concerns residual anisotropy in a three-layer free energy. Neither
  supplies the four-transition comparison used here.

## Literature search

On 28 December 2026 we queried the [arXiv API](https://export.arxiv.org/api/query)
by descending submission date, starting at zero. The first query
returned the requested 55 of 71 matches. The second returned seven
of seven from the indexed portion of December. Indexing can lag.

~~~text
ti:ising AND (abs:"random current" OR abs:"random currents" OR abs:"anisotropic" OR abs:"three-dimensional") AND (cat:math.PR OR cat:math-ph OR cat:math.MP)
ti:ising AND (abs:universality OR abs:anisotropic OR abs:susceptibility OR abs:"random current" OR abs:"random currents") AND submittedDate:[202612010000 TO 202612282359]
~~~

Further title, abstract and full-text searches included sink displacements,
current disconnection, return and collision probabilities, critical powers
and unequal couplings. In particular we compared the scope of

* [even-even correlation asymptotics](https://arxiv.org/abs/1804.08323)
  and [supercritical double currents](https://arxiv.org/abs/2610.20583),
* [one-arm bounds](https://arxiv.org/abs/2612.12311),
  [scaling relations](https://arxiv.org/abs/2612.27027),
  [rotational invariance](https://arxiv.org/abs/2611.35889) and
  [the proposed strict infrared bound](https://hexagonmath.org/pdf/2612.02303v2),
* [the pressure construction, Appendix E.1](https://arxiv.org/pdf/2612.31314#page=77),
  [derivative expansions](https://arxiv.org/abs/2612.27540),
  [the thermal exponent preprint](https://hexagonmath.org/pdf/2612.03280v2)
  and [Goel, Open Question 7.2](https://hexagonmath.org/pdf/2612.04098v2#page=20).

The latter question explicitly singles out changing the couplings.
Spatial symmetry or exponent existence at one shape does not by itself
compare two separately tuned models. We used these recent works for context only. The search did not locate the
same fixed-step comparison or a proof of the required tail comparison
for all positive shapes. This is a targeted assessment of overlap,
without an exhaustive claim of priority.
