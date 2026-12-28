# Research and verification record

28 December 2026, Shanghai time. This is the follow-up to
[#10352](https://github.com/OpenRSI-Foundation/physics-commons/issues/10352).
A separate private archive preserves the dated visible session events,
tool records and supporting checks from the beginning of this follow-up.
This note summarizes the mathematical work.

## Starting point

* 19:51–19:55. Read the [intake reply](https://github.com/OpenRSI-Foundation/physics-commons/issues/10352#issuecomment-8114702091)
  and [acceptance](https://github.com/OpenRSI-Foundation/physics-commons/issues/10352#issuecomment-8120053170).
  They were posted on 27 December at 15:19 and 20:14 respectively.
  The [catalogue](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json)
  lists the result as AI-checked, grade C, with 5 of 7 claims verified by
  the system. The record does not indicate expert confirmation.
* The previous result controls $T_J/\mathcal A_J$ for one shape.
  The review specifically notes that this leaves thin sets selected by
  $1/\mathcal A_J$ and the comparison between shapes open. The present
  study targets the second question. No numerical estimate of a critical
  power enters the argument.

## Development

* The profile argument first gives uniform mass in a small macroscopic
  rectangle, then extends it using signed moments and polynomial
  approximation. A thermally averaged profile at a deterministic
  location still involves a width normalization. A proposed spatial
  quadrature was set aside in favor of a fixed number of transitions.
* A separate check of the response in a signed coupling direction used
  correlation boxes, reflection bounds for nonlinear observables, and
  the covariance matrix of the bond energies. It gives a lower bound
  on a product involving the inverse susceptibility slope. An upper
  estimate needed to compare the slopes is missing.
* Iterating the displacement law led to smoothing in four steps by
  rearrangement. Reversibility, a uniform escape estimate and comparison
  on six exterior half-spaces yield a diffusive bound. The free
  comparison keeps both orders of the sinks. This accounts for the
  factor two in the ratio at a nearest and a distant starting point.
* A first bound for two strips had a logarithmic cutoff. Charging the
  errors to the actual contraction of a fixed triangular filter removes
  the cutoff. This improves the small-set power strictly beyond $1/3$.
* The first collision proof compared two six-step endpoints with a
  twelve-step return using the mass in an annulus. The higher inverse
  moment, weighted centering of the Gram vectors and a weighted
  convolution estimate shorten the test to two and four steps.
  Two independent proof checks covered the shortening, including the
  low-dimensional lattice terms and the endpoint $j=2$.
* Under the same reference law for two shapes, the log-width test reduces
  to maxima over dyadic thresholds with error $O(\log\log(3M))$.
  The key separation in [Comparison (4)–(5)](comparison.md) has not been
  excluded. All cross-shape implications that require a further bound
  are conditional.

## Finite checks and limitations

All four Python programs were run in isolated mode with and without
optimization. Their outputs agreed in each pair of runs. See the
[recorded output](check_output.txt).

* [Spatial checks](check_spatial.py) use signed moment examples and exact
  enumeration of 2,048 spin-flip pairs on a periodic $3\times2\times2$
  graph. Each length-two direction includes parallel bonds. The program
  tests covariance, energy minimization, orientation, rearrangement,
  telescoping the difference of kernels and the reversible middle time.
* [Filter checks](check_uniform.py) use rational triangular filters,
  geometric layer profiles and rectangle averages of centered vectors.
* [Independent current expansion](check_currents.py) uses parity sums and a
  connected-component recursion on all 2,048 induced subsets containing
  the first root. It recovers all eleven disconnection probabilities and
  121 conditional probabilities without using the covariance to construct them.
* [Four-step checks](check_four.py) use the same enumerated Ising
  correlations as the spatial checks. For all eleven nonzero starts
  the program sums closed paths and two independent paths separately.
  Additional rational examples check the weighted Gram formula and
  dyadic tail inequalities.

The finite examples do not prove estimates uniform in $s$ or $x$.
The return and collision probabilities in the infinite system remain
theoretical quantities. No larger-volume extrapolation or simulation
is used. The current draft makes no priority claim.


## Pre-submission review

20:26 onward. Rechecked the nine direct PC-627 issues and the literature.
One earlier rectangle test lost the whole projected vector by symmetry.
It failed to detect three deliberate errors. The revised test keeps the
zero cases and adds nine nonzero projections. We also corrected a comment
on the direction of the weight inequality, added non-dyadic scales, and
made the derivative summation and small interpolation power explicit.
The new independent current calculation agrees with spin enumeration.
All eight separate errors tested against the revised files were detected.
See the [audit](AUDIT.md) and [dated selections](trace/README.md).

From this directory the verification commands were as follows.

~~~text
python -I -B check_spatial.py
python -I -B check_currents.py
python -I -B check_uniform.py
python -I -B check_four.py
~~~

Each was repeated with the additional option -OO. The complete finite
test output is in [check_output.txt](check_output.txt).
