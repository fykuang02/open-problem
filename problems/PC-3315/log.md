# PC-3315 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T14:33:11+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003315/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T14:51:36+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Read the corrected disk comparison and the challenge. Conditioned ideal cavity draws on the same shell count and separated shared from redrawn nearest bonds. Compared first and second conditional Fourier moments and then bounded the error from finite disk exclusion using local conditional densities.

[Xiao Huang #14557](https://github.com/OpenRSI-Foundation/physics-commons/issues/14557) distinguishes the nonadditive soft-disk results from additive hard disks. I supply a quantitative low-density control across a separate diameter family: even the ideal reference with counts preserved can overshoot the large-cavity variance, and the overshoot survives finite additive exclusion.

## Verification

- 2027-01-02T14:37:45+08:00 · Study file modification time.
- 2027-01-02T14:53:56+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Computes shared-phase moments with integers, checks rational lower bounds, and evaluates conservative error envelopes at both peaks and the comparison radii.

**Scope.** Tagged-center protocol, normalized six-bond phase and shared-void observables, total variance over environments and interiors. The bound requires ρπ(1+Δ)² ≤ 10⁻⁸ in mean-diameter units. No inference about dense hexatic saturation or glassy length growth is made.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-003315/) · [Yaida et al.](https://arxiv.org/abs/1511.03573) · [Berthier et al.](https://arxiv.org/abs/1805.09035) · [Xiao Huang, #14557](https://github.com/OpenRSI-Foundation/physics-commons/issues/14557)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
