# PC-91716 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T00:23:54+08:00 · Read the catalogue and checked the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17977) with an all-state GitHub issue search. The catalogue had no previously accepted answer for this question.
- 2027-01-02T00:44:38+08:00 · Searched both number formats again and checked recent issue titles. No additional same-problem submission appeared in this check.

## Work and comparison

2027-01-02 UTC+8. Read proposal and the cited lower bound, surveyed Gaussian mixture comparisons, applied a discrete Poisson transform to the mixing law, and optimized disjoint face currents to improve the independent resistance estimate. Ran python -B -X utf8 check.py successfully.

The lower variance bound in the proposal is complemented by an upper exponential-moment bound. Using the Gaussian mixture method related to Sellke and Coquille–Dario–Le Ny, I prove a discrete comparison by Poisson summation and get a strictly smaller continuum coefficient by optimizing independent plaquette circulations inside the exponential estimate.

## Verification

- 2027-01-02T00:41:17+08:00 · Study file modification time.
- 2027-01-02T00:45:27+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Verified the two moment expressions, enumerated three flows times 81 resistance samples with exact rational arithmetic and checked edge disjointness and boundary size through N=42.

**Scope.** Partial progress only. The estimates do not prove Gaussianity, uniqueness of the limiting law or a common covariance amplitude.

## Sources

[Xiaotian Li, proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17977) · [Chen and Lubetzky, §1.3](https://arxiv.org/pdf/2509.04333v2#page=9) · [Ott and Schweiger, Theorem 1.1](https://arxiv.org/pdf/2505.16804v2#page=4) · [Sellke, Gaussian mixture comparison](https://msellke.com/Files/Ginzburg-Landau.pdf#page=87) · [Coquille, Dario and Le Ny, §2.5](https://arxiv.org/pdf/2412.15782#page=14)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
