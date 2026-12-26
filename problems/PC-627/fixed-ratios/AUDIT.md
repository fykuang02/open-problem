# Review of the fixed-ratio estimates

26 December 2026. This is an internal mathematical and computational review with separate Codex threads for the plane and thermal arguments, magnetic and grid comparisons, and random currents. There has been no independent human peer review of this package. The [bibliography and dated log](log.md) distinguish inputs from contextual preprints and Commons submissions.

## Checks of the proof

1. **Prediction and limits.** The predictor generally has signed coefficients. Corollary 1.3 of [Ding, Song and Sun](https://arxiv.org/pdf/2107.09243) allows both signs. At a touched vertex the normal equation kills the product term in the second derivative. For a fixed subcritical coupling first exhaust the graph at a fixed testing square, then grow the square. The positive lower bound on the covariance operator need only hold at the chosen coupling. The approximate constant vector then gives $S(2m)B\le 2S(m)^2$. The lower bound on $S(m)$ uses the limiting exponential rate, with no assumption about the prefactor.
2. **Lengths and temperature.** Site and bond reflections preserve each of the three couplings. Nonnegative layer Fourier coefficients allow frequencies to be set to zero one coordinate at a time. The two-dimensional integral splits at radius proportional to $a^{-1/2}$, where $a=F(qe_i)>0$. Each piece is $O(a)$. In [Thermal §2](thermal.md) we corrected the attribution of the susceptibility inequality, identified the full bubble, and supplied an integration argument passing from periodic boxes. The logarithm in the upper bound on length is retained. The proof does not assert $\xi=O(1/t)$.
3. **Currents.** A path to an interior vertex may leave and return. The cut sum includes such paths. The first exit is selected from the parities, so the odd-to-even weight ratio is exactly $\tanh K$. The switch for a separating copy uses the full summed support. The finite row formula in [Currents §4](current.md) now makes the constant-row hypothesis explicit. A three-vertex path already detects the error that would result from dropping it. The infinite-volume formula in (8) uses translation invariance.
4. **Ordered side.** After fixing a candidate restricted cluster $A$, its defining event is measurable outside the induced edge set on its complement. The two increasing events inside that complement demand actual paths. Boundary identifications change their conditional law, without replacing paths by wired shortcuts. The squared mean in the torus estimate is bounded by $m^2$ in the limit. Discarding it could invalidate the extension above criticality. The integrated boundary gap uses a separate count for each orientation.
5. **Changing the ratios.** At fixed susceptibility one sums both switched pairings before dividing by $d\chi/d\beta$. The condition concerns absolute sink coordinates. Ratios of finite sums need no monotonicity. Each is compared with an infinite-volume length before the bracket on the original coupling ray is applied. In [Comparison §4](comparison.md) we separated a weaker logarithmic test from the original rational energy and gave a rational version of the weaker test. Neither smallness condition has been proved.

## Independent finite checks

Use Python 3.10 or later with the standard library. Run all tests from this directory with

~~~text
python -I -B -OO regression.py
~~~

[The runner](regression.py) checks both [cube](check_output.txt) and [direct](second_output.txt) outputs with and without optimization. It then makes six separate changes in memory. A syntax error or unrelated failure cannot pass as the expected arithmetic rejection.

| Program | Deliberate change |
|---|---|
| check.py | Double the cube response multiplicity |
| check.py | Use a relative coordinate for the second sink |
| check.py | Drop the interior term in the first-exit inequality |
| check.py | Halve the FK response |
| second.py | Double the separating-copy weight |
| second.py | Treat both prism directions as having degree two |

[The independent program](second.py) takes an edge $(a,b,p,q)$ to have $e^{K_e}=p/q$. Its inputs are the explicit seven-edge five-site multigraph and nine-edge triangular prism at the bottom of the file. For one current, multiply all weights by $\prod_e 2p_eq_e$, with $p_e,q_e$ here denoting the two integers. On a single edge the masses at multiplicity zero, odd, and positive even become $2pq$, $p^2-q^2$, and $(p-q)^2$. The mass of exactly one copy divided by $K_e$ is $2pq$. This accounts for arbitrarily many copies exactly. Independent spin summation gives the normalization for each parity set.

The two graphs give 499 ordered endpoint/edge tests including 349 with repeated labels, 2,819 connection bounds, 1,491 first-exit tests and four prism plane derivatives. The two marked root components alone can miss connection in the sum. The mean cluster size differs from the root susceptibility on the nonuniform graph and agrees on the prism. The cube adds all nine plane derivatives, 1,016 cut tests and 4,096 FK configurations. All runs matched and all six incorrect variants were rejected.

## Scope for reviewers

No project checker is listed for this problem. The exact programs test finite identities and constants. They do not evaluate the asymptotic grid energy or certify an infinite-volume limit. No Monte Carlo or bootstrap numbers enter the proof. The open step is a comparison after tuning to the **two different** critical points. Even if that comparison holds, exponent existence must still come from at least one reference shape.
