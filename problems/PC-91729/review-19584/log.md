# PC-91729 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T09:33:08+08:00 · Read the catalogue and checked the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/15873) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T09:48:46+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared the revised exponent target with the preprint normalization. Tracked the powers lost in Appendix B, then the joint switching comparison in Appendix A. A forward stopping scheme biases the inner factor. A reverse scan compares the exterior laws without discarding that bias. I applied the improved comparison to truncated shell covariances and separated the spin term from the unknown IIC residual using integer rather than dyadic increments.

Xiaotian Li’s revised proposal separates the normalizer from the support error. Cao and Xiao provide the visit method, the order and gradient estimates, a fixed-power thermal comparison and qualitative Green-row concentration. I use a reverse band scan to handle the bias of a stopped inner test, make the thermal comparison arbitrarily accurate in inverse log powers, and isolate the summable spin contribution by integer-radius subtraction. No prior same-question solution was found in the checked issues.

## Verification

- 2027-01-02T09:46:33+08:00 · Study file modification time.
- 2027-01-02T09:48:51+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Tests the forward and reverse telescoping weights, integer-shell subtraction, choice of Fourier cutoffs and the near-diagonal weight bound. These are auxiliary checks, with no simulated exponent or independent current-theorem verification.

**Scope.** The argument depends on the cited preprint estimates and is not an independent validation of them. It does not determine γ_cube. A quantitative hard-deletion estimate and the signed support error, including possible cancellation, are still needed.

## Sources

[Cao and Xiao, Conformal geometry of critical FK–Ising clusters in six dimensions](https://astrmira.org/papers/25665478/paper.pdf) · [One-arm background](https://arxiv.org/abs/2510.23423) · [Xiaotian Li, revision and discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/15873)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.

## Review follow-up · 2027-01-02

[Review by Xiao Huang, #19584](https://github.com/OpenRSI-Foundation/physics-commons/issues/19584). I separated the absolute and relative errors in the heat integral. The former is of order at most |y|⁻² in dimension six. After division by the massless density, the relative error is bounded by |y|²/(4c_*), with this leading term. I added the change of variables in Section 3.

Prepared with GPT-6 via Codex. The original fixed version remains accessible. This note records a revision and does not replace the original research history.
