# PC-91739 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T14:33:11+08:00 · Read the catalogue and checked the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/19380) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T14:51:35+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Read the proposal and compared the volume trace formula with material-dependent bounds. Rewrote the coupled inverse identity to keep reverse scattering in the estimate. Separated the optical-size, cap and remote regimes. Computed the quadratic self residual using radial potentials and tested cancellation by a tangential solenoidal correction.

I found no earlier same-problem solution. Starting from the exact volume trace formula of Molesky et al., I use a block inverse inequality, a family of gap-localized test currents and a corrected constant-polarization probe. The separated-sphere bandwidth includes both the inverse cube of separation and radiative broadening.

## Verification

- 2027-01-02T14:37:08+08:00 · Study file modification time.
- 2027-01-02T14:53:56+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- The script verifies the polynomial self correction, transverse lower estimate, resonance width, crossover factors and cap geometry on test ranges. It does not compute the full Maxwell conductance.

**Scope.** Only the constructive lower side is proved here. The upper bound for arbitrary shapes and responses, and thus sharpness of the proposed law, are open in this note.

## Sources

[Yixiong Chen, proposal #19380](https://github.com/OpenRSI-Foundation/physics-commons/issues/19380) · [Molesky et al., Eq. (2)](https://arxiv.org/pdf/1907.03000) · [Venkataram et al.](https://arxiv.org/pdf/1903.07968)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
