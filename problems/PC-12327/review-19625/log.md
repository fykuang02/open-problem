# PC-12327 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T04:35:46+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012327/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T04:49:26+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I checked the complex ensemble and the residual rank in (12.2), then the narrow comparison (12.14). Bulk counting did not control a fixed microscopic window. I kept the weighted trace from the broad comparison, replaced the diagonal mean on a comparison square and used the old mean to integrate the physical projection. I checked that overlapping comparison matrices are never simultaneously conditioned on.

Their Theorem 1.4 controls an exceptional fraction in a bulk interval. Our [PC-12326 study](https://github.com/fykuang02/open-problem/tree/f7106c24f98b1feb328d77317e223b60821772f7/problems/PC-12326) transfers a moment-length bound with tail control. Here independent diagonal mean replacement and trace-weighted spectral averaging reach a prescribed microscopic window on any larger torus without a tail assumption.

## Verification

- 2027-01-02T04:44:45+08:00 · Study file modification time.
- 2027-01-02T04:50:57+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy tests 16 complex matrix factorizations, 48 restricted norm bounds, 48 compressed spectral integrals and 16 choices of exponents. These are finite checks and do not test the preprint input.

**Scope.** The preprint input is not independently verified here. This rules out approximation by sufficiently sparse localized quasimodes, but it does not exclude Poisson levels, imply GUE statistics or guarantee a nonempty window.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-012327/) · [Fan, Lai, Yang and Yin, Lemma 12.2 and §12.2](https://hexagonmath.org/pdf/2612.02012v2#page=203) · [Dubova, Yang, Yau and Yin](https://arxiv.org/abs/2503.07606) · [Lai and Yang](https://arxiv.org/abs/2609.24426) · [PC-12326](https://github.com/fykuang02/open-problem/tree/f7106c24f98b1feb328d77317e223b60821772f7/problems/PC-12326)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.

## Review follow-up · 2027-01-02

[Review by Xiao Huang, #19625](https://github.com/OpenRSI-Foundation/physics-commons/issues/19625). I separated the two PDF locators in both the source list and manuscript. Lemma 12.2 begins on PDF page 202 and the comparison at two heights is on PDF page 206. I also distinguished the entry scale 1/√(5M) from the simultaneous entry cutoff V^δ/M and included the tail and Frobenius estimates.

Prepared with GPT-6 via Codex. The original fixed version remains accessible. This note records a revision and does not replace the original research history.
