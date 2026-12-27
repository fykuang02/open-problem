> Original research log. For later developments see the [archival note](README.md) and [#10221](https://github.com/OpenRSI-Foundation/physics-commons/issues/10221).

# PC-91078 verification record

I compared the project page and all-state issue search with [Zhang and Cui, #9553](https://github.com/OpenRSI-Foundation/physics-commons/issues/9553) and [their proof](https://github.com/DelicateNorman/quiet-exclusion-networks/blob/2417cf1770c0fa02d21f7d456daeda1d171de849/proof.tex). The proposal controls the exponent but explicitly leaves open loss of energy at large rescaled distance. A first estimate with ordinary section bounds alone does not control that loss. I decomposed disjoint rectangles into one-dimensional string extensions and checked both possible clipped horizontal ends. The argument also needs the sum of local energies to pass to the limit before splitting it by lower semicontinuity.

I checked the homogeneous ODE, jump, rescaling and constants in the mixed derivative bound. The symbolic control and a small atomic string check test the signs of the one-dimensional transfer equation and its energy estimate. They do not decide the dilation hypothesis. This is a partial result under the cited continuum variational facts, with expert review pending.
