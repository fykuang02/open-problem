# H14 research record

27 December 2026. Selected research steps for the H14 partial result.

- Compared the [official block list](https://openrsi.foundation/openrsi-physics/hubbard-2d/) with recent GitHub issues. Selected [H14](https://openrsi.foundation/openrsi-physics/hubbard-2d/H14/).
- Inspected [#9029](https://github.com/OpenRSI-Foundation/physics-commons/issues/9029) and its [normalization and two-state argument](https://github.com/xiaohuang-6/hubbard-2d-h14-pairing-audit/blob/40ee1489eb37ef71e66ffc56ac027fd80e226c12/proof.md). Chose linear pinning at fixed mean counts and uniform and annular pair observables at exact counts. The two ensembles differ in finite volume.
- A direct first-moment argument has a mixing problem. Distinct branches with different amplitudes need not give the square root of the average squared amplitude. Localized both quadratures with Gaussian measurements, repaired spin means within each branch and retained the average of squared moduli. This gives a one-sided comparison for every exact ground state.
- Reused the number correction channels from [H7](../H7/STRONG.md) and boundary counting from the [H11 work](../H11/README.md). A fixed-size product of boxes can give a thermodynamic trial but loses control of the rate if counts fluctuate macroscopically. Randomly shifted count intervals, extreme points of finite polytopes and recursive subdivision restrict the total correction to order L on a square of side L.
- A uniform quadratic source alone controls the zero mode. To handle the annulus as well, added an explicitly summable penalty on slow pair modes. Proved a second criterion with charge modes. Spin-up twists give the endpoints of the allowed range. The two projections in the low-energy construction keep energy and charge under control when replacing mixtures by pure states.
- Computed the extremal annular multipliers by rational bounds for 11 squared radii and a uniform integral bound for the tail. Replayed both standard-library checkers in a fresh directory with and without optimization. [Recorded output](check_output.txt) is identical in the two modes.

The current calculation leaves the unperturbed ground-state deficit and macroscopic charge weights at U = 4 undetermined. No variational energy estimate or statistical error bar was inferred from the analytic constants.

## Second pass on zero-field selection

- Rechecked the sequential measurement estimates, the count-interval recursion, both particle channels and the two compressed projections. The [audit](AUDIT.md) separates the original proof from the additional selection question.
- Represented the field response by the mean modulus of a central pair operator in locally stable infinite-volume ground states. Kept possible mixtures of different densities. A dimer rotation gives a necessary quadratic contact bound for nonzero response.
- For the original periodic ground space, centered the Hamiltonian by a linear term in the conserved particle number and a constant. A three-orbital reduction of the interaction double commutator, the kinetic Fourier moments and the return channels give a charged-sector bound with numerator 10. The local width and the low-momentum sum control different errors. A neutral density sum rule adds a simultaneous restriction if the annulus fails after saturation.
- Jointly localized any fixed list of pair and charge modes before sending the list length to infinity. Recovered profiles by a second subdivision within each macroscopic cell and corrected counts globally. Fourth moments allow pure-vector recovery of a closed convex hull in the energy window. The characterization shows precisely where density coexistence could affect the annulus after saturation.
- Used a smooth energy filter to realize deterministic profiles with total energy residual tending to zero. Neither a small residual nor vanishing energy-density excess forces the interval center to equal the exact ground energy.
- Checked the eight-point packing polynomial first with adaptive Taylor estimates and independently on a uniform dyadic grid with integer half angles. Replayed all eight checkers from a fresh directory in both modes. The 34 lines in [check_output.txt](check_output.txt) match.

The local width and low-momentum spectral estimates needed to establish equality for all exact periodic ground states remain open at these parameters.
