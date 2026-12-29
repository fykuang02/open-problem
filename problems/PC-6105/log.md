# PC-6105 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex. Selected milestones from this investigation.

- 2026-12-29 14:28:17 UTC · Retrieved the all-state issue history. I use the row Fourier splitting and gradient-flow model of Qian [#12029](https://github.com/OpenRSI-Foundation/physics-commons/issues/12029). That work gives an excess lower bound with coefficient 2 and an open basin at R=m−1/2. Here the remaining ranks are determined generically, using the exclusion of tied dimensions for a circular cutoff, and the first full-rank radius and a quantitative basin follow.
- 2026-12-29 14:32:30 UTC · Reduced the rank problem to a rectangular convolution with row phases. Investigated a possible equal-size block and obtained an explicit gradient-flow tube from the shear Hessian.

See [Zhang, Stillinger and Torquato](https://arxiv.org/abs/1508.04728), [the ordered and disordered patterns study](https://arxiv.org/abs/2404.16819) and [the earlier row calculation](https://github.com/QingyunQian/OpenProblemHunter/blob/4c9b08a1468c649bfb7df8142aa87d4a02ccf4de/problems/statistical/PC-006105-slider-basin/proof.md).

- 2026-12-29T22:35:20+08:00 · The rank sweep produced no tied dimension. The strict adjacent floor inequalities exclude it for every size.

## Reproduction record

- 2026-12-29T22:41:21+08:00 · Checked open and closed Physics Commons issues for PC-6105. Same-problem records include [#12029](https://github.com/OpenRSI-Foundation/physics-commons/issues/12029).
- 2026-12-29T14:45:08.497539+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `6b0b156a6cc4ff384600d8c7e2ec9592ac5823864ae99a7e54a0e64373863676`
- Saved output SHA-256 `62fe022c1be1e08f8b5b8e0ac57a13781f34ed60352a3a9beb3425551cd2daeb`
