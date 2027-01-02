# PC-91723 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T00:23:56+08:00 · Read the catalogue and checked the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17986) with an all-state GitHub issue search. The catalogue had no previously accepted answer for this question.
- 2027-01-02T00:44:37+08:00 · Searched both number formats again and checked recent issue titles. No additional same-problem submission appeared in this check.

## Work and comparison

2027-01-02 UTC+8. Read the proposal and literature. An initial moment inversion did not expose a low-order obstruction. Set up the root-conditioned Yule transform, obtained the two boundary integrals, proved tail positivity by a vertical contour estimate, removed the slow kernel by an exponential shift, and checked the integrated contraction. Revisited both Jacobians and neighborhood choices after the first draft. Ran python -B -X utf8 check.py successfully.

Aguech et al., Theorem 3 and Remark 2, established the limit and conjectured universal non-Gaussianity. The proposal asks about strictly positive rule probabilities. This construction tunes the entire innovation law to a Gaussian target. It uses the two-sign elephant generating function as background and derives the needed identities explicitly.

## Verification

- 2027-01-02T00:42:32+08:00 · Study file modification time.
- 2027-01-02T00:45:27+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Tested conditional moment inversion through order 24 and both necessary moment Hankel families through size 6 at three parameter pairs. Checked the limiting pure-copy Stieltjes normalization at three positive arguments. This finite consistency check cannot certify the existence theorem.

**Scope.** The existence neighborhood is nonquantitative. The proof does not claim Gaussianity for arbitrary innovations or at any of the illustrative numerical parameter pairs. External review is needed, especially of the analytic continuations and uniform bounds in Sections 2–4.

## Sources

[Xiaotian Li, proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17986) · [Aguech et al., Theorem 3 and Remark 2](https://arxiv.org/pdf/2504.14767v4#page=4) · [On the limit law of the superdiffusive elephant random walk, Eq. (4)](https://arxiv.org/pdf/2409.06836#page=5)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.

## Comparison added in response to review

- 2027-01-02T18:41:42+08:00 · Read the [revision request](https://github.com/OpenRSI-Foundation/physics-commons/issues/18145#issuecomment-8295377627) and checked [Zhouding Liu, *Gaussian superdiffusion with fresh innovations and sign reversals*, Theorem 1.1](https://github.com/ffxrqyzby954-create/Gaussian-Limits-for-Reinforced-Walks/blob/93ce5d923576cbf6752869112bb15101bd19393a/Gaussian_Reinforced_Walk.tex#L102-L118). For the 2026-12-25 commit 93ce5d923576cbf6752869112bb15101bd19393a, the downloaded LaTeX source matched Git blob 3e44f536bb98afd43a99ce25619886b2703fcb16. Sections 1–2 give the respective scope and uniqueness statement. I compared the change of variable in Section 3, the even moment factor in Section 4 and the exponential cancellation in Section 5. Our normalization differs by a factor of √2 in the innovations. The comparison makes no priority claim. It does not certify the preprint's proofs.
- The original proof and program are unchanged. Reran `python -I -B -X utf8 check.py`. Output matches the original after newline normalization. This revision note records the comparison made after the report. For the original derivation, the summary above has the limitations stated there.

## Research record supplement · 2 January 2027

[Guide to the contemporaneous research excerpts](trace/README.md) · [Timestamped original events](trace/research.jsonl)

The selection includes original draft inputs and recorded tool results. It is redacted and incomplete. The guide and this note are retrospective.
