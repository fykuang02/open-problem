# Research and verification record

27 December 2026, Shanghai time. This note records the argument and checks for this partial result. A [redacted selection of dated events](trace/README.md) accompanies it.

## Prior results

The [Physics Commons catalogue](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) and the four issue threads were checked separately. The automatic receipt for [#9446](https://github.com/OpenRSI-Foundation/physics-commons/issues/9446#issuecomment-8099432385) arrived at 01:50. The following are AI checks. The catalogue records no expert confirmation for these entries.

| Decision | Local time | Grade | Claims verified by the system |
| --- | --- | --- | --- |
| [#9147](https://github.com/OpenRSI-Foundation/physics-commons/issues/9147#issuecomment-8106070030) | 07:15 | B | 4 of 7 |
| [#9194](https://github.com/OpenRSI-Foundation/physics-commons/issues/9194#issuecomment-8106499247) | 07:36 | B | 3 of 6 |
| [#9306](https://github.com/OpenRSI-Foundation/physics-commons/issues/9306#issuecomment-8107413652) | 08:23 | C | 5 of 9 |
| [#9446](https://github.com/OpenRSI-Foundation/physics-commons/issues/9446#issuecomment-8108854784) | 09:38 | C | 3 of 5 |

The prior [signed comparison](../signed-drift/README.md) established a logarithmic replacement loss of at most $(\log M)/5+O_J(1)$, improving a bound with coefficient $1/4$. Its underlying reversibility follows from translation invariance, switching and covariance symmetry. Its estimates use the plane profile and thermal bounds of [#9147](../fixed-ratios/README.md). Those dependencies are retained.

## Sequence of work

1. Separated two questions in [Kernel §5](../signed-drift/kernel.md). A large replacement cost forces the factor $B=T/\mathcal A$ to be large with high probability. Controlling the density $1/\mathcal A$ itself is a stronger problem. Dropping disconnection in the sink law loses a reciprocal factor precisely where the original weight is large.
2. Applied [Ding, Song and Sun, Corollary 1.3](https://arxiv.org/pdf/2107.09243#page=2) at a **fixed pair** of roots. Two approaches were examined independently. One used a squared Euclidean distance after dividing the covariance matrix by a product of correlation rows. The other centered indicator functions of boxes in a single row, then covered pairs of nearby sinks. Both give a constant bound. The written proof centers all real tests at once and uses the diagonal of the positive semidefinite remainder to construct a second probability law.
3. Used the plane summation already present in [Kernel §4](../signed-drift/kernel.md) after convolution with one retained row. This makes the bound valid at each level and each root separation. Tested cancellation of the original level density against a mixed return ratio. The test works even with one independent uniform level. The set-size lower bounds follow from the bubble and layer estimates.
4. Explored whether monotonicity of an inverse susceptibility or of current connectivity could complete the comparison. Neither was established. In particular, a generic positive-association assumption for current supports is not used. For context see [Klausen on monotonicity in graphical models](https://arxiv.org/abs/2006.15897). Monotonicity of the ferromagnetic Ursell functions in [Camia, Jiang and Newman](https://arxiv.org/abs/2207.12247) does not by itself compare a fourth cumulant divided by the square of a growing susceptibility.
5. Derived a second-moment bound on the energy derivative and quantitative Fourier estimates. The common limiting spectrum is for one fixed shape. A separate finite-rectangle argument uses the prediction inequality and reflection estimates, followed by convexity of a local current sum. See [Box §4](box.md) for the extra assumptions that would suffice for stronger control of narrow sets.
6. Reviewed the direction of each covariance inequality, both factors of two from sink ordering and susceptibility differentiation, the inverse-temperature sign and the normalization at fixed susceptibility. The earlier [regularity estimate](../layer-comparison/regularity.md) already implies the integrated correlation bound in [Energy (6)](energy.md). No priority claim is based on a search of abstracts.

## Arithmetic and scope

Run from this directory with Python 3.10 or later.

~~~text
python -I -B check.py
python -I -B -OO check.py
~~~

Both runs produced the same [output](check_output.txt). The script uses explicit failures and rational arithmetic.

* For a five-site graph, spin enumeration and a separate enumeration of the three edge states (zero, odd, positive even) of two currents agree on the mass and **every** ordered sink entry after symmetrization for 20 root pairs.
* On a six-site graph with different row sums, all 30 choices of ordered distinct roots test both quadratic forms, the one-root centering and the product bounds.
* On six anisotropic periodic examples the program computes the derivative by an independent spin energy insertion, checks return sums and all subset cardinalities, and checks 168 frequency and direction pairs. A size-two period uses one term per positive translate, including its parallel bond. The mixed-law algebra is checked without assuming that the model levels coincide.
* Six three-point checks of local log convexity use integer scaling of the internal couplings of one square of a cube. The correction for the squared partition function is included. In development, a separate floating-point enumeration also checked the secant bound for 2,300 triples of local tilts on a $2\times2\times3$ box. These numerical checks are illustrations of finite identities only.

The estimates uniform over levels, limiting spectra, infinite-volume passages and necessary conditions for failure of signed cancellation are mathematical arguments, outside the scope of the finite regressions. No numerical prediction or external numerical exponent was used. The new submission concerns the uniform estimate, with the full problem still open.

## Independent review on 27 December

Beginning at 13:45, three review threads rederived the main conditional law, the energy and spectrum bounds, and the finite cuts. The review clarified which sampling rule gives the endpoint identity and added a direct off-axis estimate. It also found that the convexity test alone could miss a deleted partition correction. We added the exact ratio in both spin conventions, replayed all twelve negative controls and used a separate even-subgraph calculation. Details and the literature search are in the [audit](AUDIT.md).

~~~text
python -I -B check_box.py
python -I -B -OO check_box.py
~~~

Both modes agreed on 2,058 joint entries, 60 exact secant checks and 80 projection tests. We also repeated both modes of the first script after the change. The two optimized outputs are in [check_output.txt](check_output.txt). The verification used Python 3.14.0.
