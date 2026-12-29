# PC-6114 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex. Selected milestones from this investigation.

- 2026-12-29 14:28:19 UTC · Retrieved the all-state issue history. Yu and Qian [#3720](https://github.com/OpenRSI-Foundation/physics-commons/issues/3720) prove exponential overlap loss and exhibit exact zero effective sample fraction from collision mismatch. My test gives the weight tail exponent and variance threshold when every collision diagonal maps onto itself, including permutation-equivariant continuous flows that create no collisions.
- 2026-12-29 14:34:27 UTC · Derived a normal-displacement test for maps preserving every binary diagonal. Checked simultaneous coincidences and the converse near simple ones. Evaluated the size threshold for an explicit repulsive vector field.

I use the thermal model and observable conventions of [the benchmark](https://arxiv.org/abs/2404.09914) and [its model reference](https://arxiv.org/abs/2210.16623). For context see [scalable Boltzmann generators](https://arxiv.org/abs/2509.25486).

## Reproduction record

- 2026-12-29T22:41:24+08:00 · Checked open and closed Physics Commons issues for PC-6114. Same-problem records include [#3720](https://github.com/OpenRSI-Foundation/physics-commons/issues/3720).
- 2026-12-29T14:45:08.539220+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `e826ec151766922d47d8bb740fb19732f583dfc612b25b0341a16bf42af25582`
- Saved output SHA-256 `8fae6e472bbad3ea429f187102d8a861a63f503c41331e4cfa91c4af525e881a`
