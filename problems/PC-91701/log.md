# PC-91701 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T06:35:27+08:00 · Read the catalogue and checked the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/17959) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T06:48:24+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I compared the prior block argument with Rubin’s tomography and testing preprints. Differentiation of the coherent projection along negative roots gave the directional noise formula. A state-independent constant bound on every physical variance would fail, so I used the Leone–Bittel generating identity presented by Rubin to control aggregate quartic correlations. I checked the projection count, the imaginary part of the complex covariance and the alternative joint variance by explicit matrices.

[Denis Titov, #18126](https://github.com/OpenRSI-Foundation/physics-commons/issues/18126) already proposes a solution for the stated Gibbs sphere. I use his grouping, random projection and independent batches with Rubin’s estimator. The new argument controls readout noise and physical covariance separately, allowing two unknown sources with unrestricted fourth-order correlations.

## Verification

- 2027-01-02T06:45:49+08:00 · Study file modification time.
- 2027-01-02T06:50:14+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy checks 152 Spin(4) polar weight integrals, fourth moments on two to five modes, the variance of a four-copy observable, and scalar probability estimates. These finite tests do not certify the general representation identity.

**Scope.** This tests equality of quadratic data only. No optimality claim is made for larger signals or for two unknown sources, and the measurements need not be efficient to implement.

## Sources

[Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17959) · [Denis Titov, fixed proof §§2,4,5](https://github.com/DTitovAI/physics-commons-research/blob/90c223b78d67476c30a23fb1d0c06a0504f5cc99/pc-91701/proof.md) · [Rubin, Appendix I and Lemma E.2](https://arxiv.org/pdf/2612.19191v2) · [Rubin, Theorem 2.3 and §§6,10](https://arxiv.org/pdf/2611.13428v4)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
