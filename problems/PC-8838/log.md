# PC-8838 · Research record

26 December 2026. The numerical motivation is the entropy-weighted equipartition time for a random-mass, harmonically pinned chain. I checked the [classification paper](https://doi.org/10.1103/PhysRevE.111.024122), the [equilibrium and conditional nonequilibrium results for the random pinning problem](https://arxiv.org/pdf/2308.11243) and the [finite-energy packet result](https://arxiv.org/abs/2502.02344). The question requires taking the thermodynamic limit first and has a nonstationary preparation.

## Decisions and checks

- The initial modal energy cap is essential to the conditional sub-Gaussian projection estimate. Equal sharing in the lowest fixed tenth is covered. There is no assumption about uniform dynamical moments.
- Directly varying all masses adds no scalar multiple of the identity to the reciprocal-frequency operator. The derivative proof instead uses products of **squared masses** in the local recursion. Independently, the related onsite Kerr study PC-8432 in this batch uses a Chebyshev identity for an additive potential. The two spectral pencils have different coefficients.
- Full-window uniform nonresonance at polynomial sizes would consume the small parameter. I used short independent tests at possible cuts with local projection of the eigenmodes, then formal finite-order Hamiltonian identities. In the pullback of an observable the homological estimate for the full quadratic energy can lose a divisor. The coefficient bound used in the remainder pays for this.
- The auxiliary Dirichlet window has a different eigenbasis from the original chain. A direct comparison of their eigenvectors was avoided by filtering the lower spectral half with a fixed-degree polynomial and decomposing the test into nonnegative local terms. This permits discarding exceptional cores using only **initial** moments.
- Independent proof reading checked the mass-dependent leading-coefficient calculation and cut argument. The main proof excludes every fixed limiting power in the specified probability sense. A later appendix uses radial sublevel interpolation and explicit finite-order combinatorics to make the lower scale quantitative. Its growing-order refinement is separate from the main proof. No finite test is used to infer the asymptotic scale.

## Reproduction

The command in the main note uses Python, NumPy and SciPy with one BLAS thread. The finite checks evaluate the mass derivatives and interlacing on a tridiagonal pencil, extract the top product coefficients using tensor finite differences, construct a partial normal form for a six-mode polynomial to verify first- and second-order cancellation separately, and compare a polynomial filter in modal and site coordinates. The six-mode test uses synthetic local quartic couplings to isolate the algebra of the cut. No time-law fitting or simulation-based assertion is made.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
