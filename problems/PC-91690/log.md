# PC-91690 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T04:35:43+08:00 · Read the catalogue and checked the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/15766) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T04:49:25+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I read the existing existence argument and compared the first-colour derivation in the totally asymmetric setting. Differentiating a limiting height directly would lose local information. A monotone pair probability instead permits a time squeeze at a fixed cut. Combining the resulting adjacent moment with the joint shift and the stationary classification identifies the field. I enumerated 2706 terminal signed states per rate pair.

[Denis Titov, #18134](https://github.com/OpenRSI-Foundation/physics-commons/issues/18134) proposes almost sure existence and leaves the law open. I use his maximal-injection excess bound (§2), He’s shift and a current identity to identify a joint law and extend the first-colour calculation of Bufetov and Tian from q=0.

## Verification

- 2027-01-02T04:50:55+08:00 · Study file modification time.
- 2027-01-02T04:50:56+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Exact finite uniformization tests inversion, joint shifts and flux through five attempts for six rate pairs. Rational arithmetic tests normalization and diagonal mass.

**Scope.** The open-chain excess estimate in #18134 is an external input pending review. I give no independent proof of simultaneous almost sure convergence and do not identify the full positive velocity field.

## Sources

[Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15766) · [Titov’s proof](https://github.com/DTitovAI/physics-commons-research/blob/1dc56d4fdcaf1bb3aef8c14191a9cb8af9278359/pc-91690/proof.md) · [He, Theorem 1.6](https://arxiv.org/pdf/2205.13029#page=7) · [Bufetov and Tian, §6](https://arxiv.org/pdf/2610.34530v1#page=54) · [Aggarwal, Corwin and Ghosal, Proposition B.2](https://arxiv.org/pdf/2204.05395v1#page=42) · [Martin, Theorem 1.5 and §3](https://arxiv.org/pdf/1810.10650v3) · [Shmalo, abstract](https://zenodo.org/records/25695099)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
