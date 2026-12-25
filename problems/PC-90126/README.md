# Three-color torus dimers on a line

Partial result for [Physics Commons PC-90126](https://openrsi.foundation/openrsi-physics/commons/p/PC-090126/). Take the all-one overlay on the honeycomb modulo periods $(W,0),(c,d)$. Every coloring uses each edge exactly once. The exponents are based at the first matching on the line among **all** perfect matchings.

* For a primitive direction $(p,q)$ with $1\le q\le W$, [the main theorem](solution.md) gives elementary positivity for all twists and lines when $d\ge\exp(10^4 W^3\log(2W/q)/q^2)$. For $q>W$ positivity is immediate. The full proof is analytic and combinatorial. The height bound is a sufficient condition derived from rough estimates.
* Without a height restriction, [the second proof](thin.md) covers all nonhorizontal lines at $W\le6$, and covers every direction at any width for which at least one of the three edge counts changes by $2Wd/9$ or more in absolute value per primitive step. It also gives further families and an exact two-variable boundary formula. The small-width and large-step proofs are independent of the asymptotic theorem.

These results leave the general conjecture open, including some three-color honeycomb sectors. See [sources](sources.md) for the relationship to earlier horizontal results and [the dated log](log.md) for the research record.

## Proof guide

The main proof orders the exact coefficients by how evenly the winding is shared. A switch that balances two windings produces a pair of oppositely oriented noncontractible cycles. In the relevant interior sectors such pairs are rare on a tall torus. This gives enough margin for the entire triangular conversion to elementary coefficients.

1. [Rows](rows.md) establishes short paths, exchanges and the geometry of the two-color arcs.
2. [Polygon](polygon.md) identifies the attainable mean east counts by intersection numbers and six periodic constructions. It gives a quantitative interior estimate for targets of balancing.
3. [Transfer](transfer.md) constructs the tilted chain. Rounding circulations and counting walks handle the exact integer winding and the twisted endpoints.
4. [Through arcs](speed.md) bounds the probability of opposite windings by modifying prefixes of the strip. [Constants](constants.md) makes the height bound explicit.
5. For the separate all-height results, [the sparse matching proof](sparse.md) compares the number of central colorings with a binomial bound using a face construction. [The orbit count](orbit.md) sharpens this comparison using the periodic paths of a single matching. [The four-unit proof](four.md) uses an independent family of face flips built from a linear phase. [The endpoint proof](equality.md) gives a separate stronger count comparison when the vertical change equals $4Wd/15$ at normalized degree three. In [the small-width proof](thin.md) the letter $r$ denotes a residue, and the number of colors remains three.

## Reproduction

From the materials directory with Python 3 and assertions enabled, run

```text
python -B thin.py
python -B orbit.py
python -B structure.py
```

All three programs use only the standard library and print deterministic text. Compare with [the small-width certificate](thin_output.txt), [the orbit output](orbit_output.txt) and [the structural check output](structure_output.txt).

* [thin.py](thin.py) is part of the all-height proof at widths five and six with $q=1$. It verifies upper vectors, exact lower bounds, and all the finite initial cases for the induction.
* [orbit.py](orbit.py) verifies the small parameter range of the three-unit estimate and counts the nine exceptional sectors by following complementary cycles.
* [structure.py](structure.py) independently enumerates all positive-content rows for widths three through seven, checks seam identities, swaps, isolated caps and bounds on the number of continuations. For the polygon it checks valid facet bounds and the attainability of adjacent intersections using integer cycle weights. It verifies the quotient cycle table and a counterexample to an overly strong intermediate inequality.

There is no official checking program for this problem. The scripts do not certify the general proofs.
