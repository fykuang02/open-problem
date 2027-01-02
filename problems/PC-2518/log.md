# PC-2518 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T14:33:09+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002518/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T14:51:36+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared the viscometric findings with the published energy spectrum. Projected the first angular harmonic and separated its axial velocity. The first and third vorticity modes lead to different Hessian signs. I checked the two angular calculations against sampled directors and a direct determinant.

No earlier same-problem issue appeared in the search. Starting from the straight textures of Binysh et al. and the viscometric and spectral studies, I obtain separate analytical weights for a signed annular bias and a spectral contribution. This gives a conditional test across loop-size or winding classes.

## Verification

- 2027-01-02T14:49:05+08:00 · Study file modification time.
- 2027-01-02T14:53:56+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Directly constructs the director tensors and tests their projected spectral weights, the stream-Hessian averages and the spectral maximum.

**Scope.** The ideal local Stokes calculation does not determine the profile populations, actual screening lengths, frequency of each sign at the center or measured bulk correlations. The class spectrum assumes incoherent segments.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-002518/) · [Binysh et al.](https://arxiv.org/pdf/1909.07109) · [Viscometric constraint](https://www.nature.com/articles/s41567-023-02336-5) · [APS presentation](https://meetings-archive.aps.org/smt/2025/mar-j63/8/) · [Bulk energy spectrum](https://arxiv.org/pdf/1912.09680)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
