# Research log for PC-5711

- 2026-12-24 13:55:58 UTC  Read the question, source material and public issue searches. No prior solution found in the contribution index or issue matches. Use the Heisenberg form of photon leakage and the stationary two-time correlation kernel. Shot noise gives a nonzero real right derivative at the origin for number fluctuations. Test if this rules out detailed balance even without decay or a smooth spectral density, then examine how many derivatives the atomic density wave requires.

- 2026-12-24 14:09:31 UTC  For the continuum density wave the dissipative cusp transfers through two Heisenberg derivatives. Vanishing of the final noise would force the intracavity annihilation operator on the stationary support to be a real atomic multiplication operator. Photon balance forbids that for a normal state. Separately check existence for the full photon oscillator with finite atomic space by a uniform photon-tail estimate and semigroup comparison.

- 2026-12-24 14:09:43 UTC  A compactified positive spectral measure turns the cusp into an exact integrated high-frequency tail. The limiting weighted density is proportional to 1/(1+x^2), which gives powers one and five for number and density-wave fluctuations. Verify the constants via a small lossy oscillator and atom with commuting grid potentials.

- 2026-12-24 14:11:18 UTC  Completed the compactified spectral-measure proof, the positive atomic coefficient by photon balance and the cutoff comparison. The finite-grid checks passed at both photon cutoffs, retaining the top-state commutator. Continuum existence, convergence and low-frequency rates remain outside these estimates.

## Independent check

At 2026-12-24T21:51:48+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-005711/), contribution index and GitHub searches were checked. The search returned 0 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T22:15:24+08:00 to 2026-12-24T22:15:24+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).
