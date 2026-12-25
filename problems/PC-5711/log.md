# Research log for PC-5711

- 2026-12-24 13:55:58 UTC  Read the question, source material and public issue searches. No prior solution found in the contribution index or issue matches. Use the Heisenberg form of photon leakage and the stationary two-time correlation kernel. Shot noise gives a nonzero real right derivative at the origin for number fluctuations. Test if this rules out detailed balance even without decay or a smooth spectral density, then examine how many derivatives the atomic density wave requires.

- 2026-12-24 14:09:31 UTC  For the continuum density wave the dissipative cusp transfers through two Heisenberg derivatives. Vanishing of the final noise would force the intracavity annihilation operator on the stationary support to be a real atomic multiplication operator. Photon balance forbids that for a normal state. Separately check existence for the full photon oscillator with finite atomic space by a uniform photon-tail estimate and semigroup comparison.

- 2026-12-24 14:09:43 UTC  A compactified positive spectral measure turns the cusp into an exact integrated high-frequency tail. The limiting weighted density is proportional to 1/(1+x^2), which gives powers one and five for number and density-wave fluctuations. Verify the constants via a small lossy oscillator and atom with commuting grid potentials.

- 2026-12-24 14:11:18 UTC  Completed the compactified spectral-measure proof, the positive atomic coefficient by photon balance and the cutoff comparison. The finite-grid checks passed at both photon cutoffs, retaining the top-state commutator. Continuum existence, convergence and low-frequency rates remain outside these estimates.

## Independent check

At 2026-12-24T21:51:48+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-005711/), contribution index and GitHub searches were checked. The search returned 0 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T22:15:24+08:00 to 2026-12-24T22:15:24+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).

## Revision for [review #6820](https://github.com/OpenRSI-Foundation/physics-commons/issues/6820#issuecomment-8049933294)

25 December 2026, UTC.

- 05:44:50–05:45:07. Checked the model in [Lin et al., Eqs. (1a)–(1b) and Supplement Sec. II](https://arxiv.org/pdf/1910.01143). The simulation uses contact repulsion. The atomic tail result in this submission requires more regularity than that interaction provides in the presence of nonzero contact pair density.
- 05:45:55. Separated the number-fluctuation assumptions from those needed for the density wave. The revised opening and model section exclude the contact case from both the atomic tail and its detailed-balance consequence. Derived the singular term by applying the first time derivative to a wavefunction with the contact jump and checking its boundary defect.
- 05:46:18–05:46:19. Ran `python -I -B -X utf8 check.py` twice. Both runs returned zero with identical output and no standard error. The original photon cutoffs gave the same two pairs of coefficients. A local two-sided derivative test on a symmetric trial cusp gave absolute delta coefficient 0.765841, agreeing with the contact formula at the check parameters. The check concerns a local boundary defect only.

[Revision excerpts](trace/updates.jsonl) supplement the original records.
