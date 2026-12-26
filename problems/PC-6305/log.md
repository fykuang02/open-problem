# PC-6305 · Research and verification record

Local work on 2026-12-26. The hypothesis is a uniform fit to the continuum retarded pole at lattice positions in the diffusive window. The conclusion excludes classes of microscopic models. It leaves general clean systems open.

## Comparison with previous arguments

Reviewed [Qi, Milekhin and Delacrétaz](https://arxiv.org/pdf/2602.17638) on the thermal orderings, [Hauke et al.](https://arxiv.org/pdf/1509.01739) on the spectral Fisher information, [Goldschmidt et al.](https://www.stats.ox.ac.uk/~goldschm/AZ10-Goldschmidt-Ueltschi-Windridge.pdf) on permutation exchange and [Fernández and Procacci](https://arxiv.org/pdf/math-ph/0605041) on polymer bounds. Compared local PC-4351. Its single-point dynamical noise test does not give the present uniform block-to-compressibility bounds. No priority claim for spectral identities, cycle representations or tree estimates.

## Checks

Run <code>python -B -I -X utf8 check.py</code> with NumPy. Output was recorded using one BLAS thread.

- On seven-site rings compute thermal covariances, the retarded spectral trace, Fisher information, a direct nested commutator and block ratios. Verify the inequalities at six times per block, for permutation exchange and for a number-conserving hopping gas with nearest and next-nearest repulsions. The latter has negative nearest-site covariance and violates the exchange ratio of one. Its illustrative fugacity 0.025 lies **outside** the sufficient regime in Eq. (6).
- At eight sites compute the first two fugacity coefficients directly from one- and two-particle traces. Compare the first with the periodic hopping dispersion. A tiny positive fugacity in (6) would make direct subtraction of thermal partition functions ill-conditioned. The uniform bound beyond first order is analytical.
- Check selected lattice rounding cases and the constants for dimensions one through three at five percent tolerance. No conclusion is drawn about actual diffusion on finite rings.

The isolated run was repeated with one BLAS thread and every printed line matched the record.

## Review points

Ordinary equal-time number variance requires inserting the field outside the Gibbs exponential. The charge susceptibility in the thermodynamic comparison uses the whole grand canonical box. The sum over absolute word contributions conserves the particle count at every step, and the rooted logarithm controls the field derivatives uniformly in block and box size. The one-step lattice gradient uses Dirichlet zero extension. Neither ordering requires any dynamical positivity away from the fitted region. A rapidly growing cancellation length and a suppressed conductivity are allowed outside the exclusions.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
