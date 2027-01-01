# PC-91700 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T06:35:26+08:00 · Read the catalogue and checked the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/17958) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T06:48:23+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I compared the small-weight escape lemma and Titov’s termwise truncation. Applying the half moment alone dropped the dependence on how closely a ratio matches n. I retained the exponential kernel under the other root and adapted the logarithmic deformation of Merkl and Rolles to one-dimensional density slices. Finally I checked the endpoint star constraints, curvature and prefactor with finite periodic conductances.

[Denis Titov, #18141](https://github.com/OpenRSI-Foundation/physics-commons/issues/18141) obtains the log² bound for arbitrary initial weight. I retain the excursion truncation and use the Merkl–Rolles edge deformation after changing the root. A conditional density bound on log stationary ratios saves a further square root of log log n.

## Verification

- 2027-01-02T06:47:19+08:00 · Study file modification time.
- 2027-01-02T06:50:14+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- The program tests the deterministic energy budget on seven balls and evaluates the full tree polynomial via Laplacian minors on three tori. It tests the finite difference curvature bound and the exact weight in the root-change formula.

**Scope.** The all-weight localization input is still under review. The finite-graph density estimate is independent of that input. The optimal tail and matching lower bound remain open here.

## Sources

[Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17958) · [Basu, Dhar, Kozma and Velusamy](https://arxiv.org/pdf/2612.47168) · [Merkl and Rolles, §§3,5–6](https://arxiv.org/pdf/math/0703027) · [Denis Titov, fixed §6](https://github.com/DTitovAI/physics-commons-research/blob/a013f6ec22fe46f0d14370448e2172d79f384d0c/pc-91700/proof.md)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
