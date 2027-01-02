# PC-2747 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T11:27:53+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002747/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T11:39:46+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared the evaporative and equilibrium settings. I adapted a density twist to disjoint patches, extended the transfer bound to arbitrary orbital contractions, and derived a count-based lower estimate of the inverse capacity. I tested it with a discrete interacting chain and synthetic Dy profiles.

Xiao Huang’s [#6512](https://github.com/OpenRSI-Foundation/physics-commons/issues/6512) concerns a computational archive and is separate from this analytical bound. Building on the inhomogeneous Bogoliubov inequality approach of Fischer, I optimize a multimode transfer between separated regions and bound its quadrature by endpoint density correlations. The result gives a coherence exclusion criterion with a finite-resolution correction.

## Verification

- 2027-01-02T11:40:54+08:00 · Study file modification time.
- 2027-01-02T11:40:55+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy diagonalizes a five-site interacting bridge at nine temperature and coupling settings, checking the trace norm, transfer quadratures and optimized kinetic cost. A Gaussian mask calculation tests counting thresholds at different resolutions.

**Scope.** A sufficient condition on equilibrium density data. The Dy profiles are synthetic diagnostics. The actual phase diagram in T, N and scattering length and the coincidence of the two onsets remain open.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-002747/) · [Sohmen et al.](https://arxiv.org/pdf/2101.06975) · [Sánchez-Baena et al.](https://arxiv.org/abs/2209.00335) · [Bombín et al.](https://arxiv.org/abs/2506.03071) · [Cylindrical geometry](https://arxiv.org/abs/2610.23687) · [Fischer](https://arxiv.org/abs/cond-mat/0204439) · [Trapped 1D case](https://arxiv.org/abs/cond-mat/0409201) · [Prior audit #6512](https://github.com/OpenRSI-Foundation/physics-commons/issues/6512)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
