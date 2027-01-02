# PC-3232 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T16:35:59+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003232/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T16:46:53+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared homometric examples with uniform displacements. I chose a cubic phase because its two random nonconstant lower coefficients constrain both a sum and a sum of squares in the fourth moment. I then enforced the displacement interval by span energies and the phase by differences of gaps. I checked both orientations and both signs with integer coordinates. The numerical overlaps are finite-size illustrations.

I found no previous submission solving this card. Homometry and cancellation of Bragg peaks under independent displacements are known. The added steps are a geometric many-particle potential that produces cubic displacements at zero temperature, a classification of its stationary limits and an almost-sure overlap bound uniform over the registration.

## Verification

- 2027-01-02T16:40:28+08:00 · Study file modification time.
- 2027-01-02T16:49:46+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Checks span and phase identities, the exact optimizing translation at finite size for a rational approximant, and fourth-moment multiplicities. The irrational infinite-volume conclusions use the proof.

**Scope.** The deliberately constrained chain has hidden deterministic order and exponentially decreasing many-particle interactions. The two components are related by an additional internal gap inversion. The entropy is defined by fixed-resolution structural words. No ordinary pair-fluid Kauzmann singularity or identification with metastable-basin entropy is claimed.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-003232/) · [Two-dimensional Kauzmann study](https://doi.org/10.1073/pnas.2612355123) · [Grimm and Baake](https://arxiv.org/abs/0808.0094) · [Klatt, Kim and Torquato](https://arxiv.org/abs/2001.08161)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
