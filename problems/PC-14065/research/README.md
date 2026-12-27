# PC-14065 · Research on spin transport in the isotropic Heisenberg chain

**[本轮进展与复现说明 · Latest research](coherence/README.md)** · [Existing problem materials](../README.md)

These are partial, AI-assisted research notes by Feng-Yuan Kuang. The latest additions are independent of the existing submission. They do not establish the expected two-thirds law or a numerical microscopic transfer coefficient.

## [Separated momentum cells and power bounds](coherence/README.md)

- [Oscillating weights and contiguous runs](coherence/oscillation.md), [a common set of cells](coherence/cells/README.md) and [gaps in Pauli support](coherence/gap/README.md)
- [Recursive current replacement](coherence/ratio/README.md) and [constraints on the Lanczos products](coherence/parity.md)

## [Bounds on spin transport and spectral weights](iteration/README.md)

- [Tracial approximation of the total current by three-spin derivatives](iteration/cut/README.md)
- [Averaging over separated diameters and consequences for the physical cut](iteration/faster.md)
- [Necessary intermediate frequency windows at the lower width exponent](iteration/band/README.md)

## [Single-scale correlations and Lanczos ratios](resonance/README.md)

- [Exchange, circular polarization and separated momenta](resonance/single/README.md)
- [Instantaneous current and spin test](resonance/drift.md), [slow spin input](resonance/nested/README.md) and [static pair test](resonance/nested/static.md)
- [Dimensionless mass ratio](resonance/ratio/README.md) and [summability criterion at the Lanczos nodes](resonance/ratio/nodes.md)

## [Low-frequency estimates and the transfer](deeper/README.md)

- [Time decay of the sum over doubling scales](deeper/multiscale/README.md) and [the two input frequencies](deeper/charge/README.md)
- [From four-point concentration to the bond spectrum](deeper/bridge.md) and [constraints on cumulative Lanczos masses](deeper/parity/README.md)
- [Finite Jacobi returns, a growing time interval and rational enclosures](deeper/return/README.md)

## [Earlier results and definitions](advance/README.md)

- [Connected spectral weight in shrinking momentum and frequency bands](advance/band.md)
- [Relations between the width and the response at a single cut](advance/spatial/README.md)
- [Cumulative Lanczos products, microscopic projections and integer bounds](advance/lanczos/README.md)
- [Equivalence with the transfer amplitude and limitations of finite moments](advance/inverse.md)

## Supporting arguments in dependency order

1. [Ordered spin charge](yangian/README.md) and [the weak step and its cut response](cut/README.md).
2. [Total current](next/total/README.md), [covariance criterion](next/endpoint.md), [coherence estimates](next/coherence/README.md) and [reference normalizations](next/normalization/README.md).
3. [Two endpoints](push/center/README.md), [fourth moment and angular estimates](push/area.md), [packet tails](push/tails/README.md) and [infrared formulas, sections 1–2](push/infrared.md).
4. [First cancellation](further/symmetry/README.md), [box width lower bound](further/bound.md), [smoothed connected terms](further/connected.md), [single-cut lower bounds](further/cut.md), [finite-frequency enclosures](further/local/README.md) and [the Jacobi reduction](further/jacobi.md).

The supporting drafts are retained to make the current estimates checkable. A statement describing the best bound in an earlier draft refers to its own stage. The current summary distinguishes upper growth exponents, bounds on subsequences and conditional scaling hypotheses.
