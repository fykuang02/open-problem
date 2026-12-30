# Research record

30 December 2026, China Standard Time. This is a separate continuation of the angular estimates for B3.

## 04:16–04:19. Scope and literature

The initial question was whether the leading even direction is unique and whether the one-bond normalization is regularly varying. Checked [Huang](https://hexagonmath.org/pdf/2612.02399v2), [Chang, Liu, Ma and Xu II](https://hexagonmath.org/2612.03251v1), [Goel's thermal exponents](https://hexagonmath.org/pdf/2612.03280v2), [the two-sided exponents](https://hexagonmath.org/pdf/2612.04100v2) and later work by Goel. Found the simplicity and regular variation statements in [2612.07009v1, Theorem 2.1 and Proposition 5.1](https://hexagonmath.org/pdf/2612.07009v1#page=24). These are external premises. Reoriented the work toward the random energy distribution and the behavior at coincident positions. [Open Question 11.3](https://hexagonmath.org/pdf/2612.03280v2#page=20) concerns the threshold used in the dichotomy. Did not assume its answer.

## 04:19–04:23. Diagonal contributions

Used the annular approximation in G and the separated conditional density bound in H to deduce the pointwise normalization of the six-bond star, with factor six. Predicted every insertion on its own ball. For the product moments the resulting nearest-neighbour graph has trees directed toward mutual pairs. At the threshold $E=3/2$, summing any fixed number of terminal shells shows that a single shell has negligible mass even if the full sum of covariances diverges. This made it possible to treat the two borderline subcases together. For the integrable regime, a comparison with the scalar sphere germ gives an actual random field measurable from the limiting spin.

## 04:23–04:29. Exponential moments and pressure

Added a cutoff at volume $1/n$ for the $n$th moment. Counting mutual pairs separately avoids an extra factor $n$ per such pair. First considered a magnetic tilt for the lower tail bound on the thermal field. Uniform exponential moments instead allow a direct pressure argument. Pure-source superadditivity gives positivity. The reverse comparison uses separated cells with narrow gaps under the critical reference law. Bounding the gaps twice by Hölder permits simultaneous sources of either sign. The result is [pressure.md](pressure.md). Also checked [Goel's work on random magnetic fields](https://hexagonmath.org/pdf/2612.03684v1) to distinguish the pressure here from a quenched one.

## 04:29–04:34. Spatial profiles and tests

Developed the [spatial profile proof](profiles.md) first for energy alone. For simultaneous spin and energy, a differentiability assumption on the limiting pressure would leave a gap at a possible cusp. Used independent finite-box tilts before the limit and compared their probabilities with the actual field by the density bound. This proves the lower bound also for targets which are not gradients of the limiting pressure. The argument works on the lattice on arbitrary diverging pairs of scales. Checked the relation of the scalar tail calculation to [the planar magnetization result](https://arxiv.org/abs/1307.3926).

Ran [checks.py](checks.py) with and without optimization, in isolated mode. Both printed

~~~text
forests 21824 tie/cutoff examples and 20333 counting and exponent cases
shells 3 borderline sequences and 80 persistent-spike controls
ladder 210114 partition units, 4 separator identities, 256 density comparisons
finite-box tilts 76 nonexposed-target checks
~~~

The first three groups use integers and exact fractions. They check reconstruction including collisions, graph counts, moment exponents, summable and nonsummable terminal shells, a negative control against inferring regular variation from logarithmic decay, conditional projections, density comparisons, thermal signs and the two corridor inequalities. The last group uses ordinary floating point for a diagnostic with a smooth log moment approaching a cusp. None of these tests is an input to the conclusions.
