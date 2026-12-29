# PC-91219 research record

Selected events only. This is a summary, not a raw trajectory.

- 2026-12-29T20:57:31+08:00 — Retrieved the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091219/) or its public issue history for comparison. [Zhang and Cui, #10914](https://github.com/OpenRSI-Foundation/physics-commons/issues/10914) reduce the question to an end-pressure ratio. [#11616](https://github.com/OpenRSI-Foundation/physics-commons/issues/11616) proves tail monotonicity and estimates the onset at t=7/16. [#13045](https://github.com/OpenRSI-Foundation/physics-commons/issues/13045) relates connectivity to diameter. I give a moving-t expansion in the wall variable, including the return-excursion correction.
- 2026-12-29T13:08:51+00:00 — Separated directed cuts from arbitrary motion inside a slab. Enumerated both types of irreducible blocks through defect four, checked the implicit crossing coefficients, and isolated the conversion to wall activity.

See [Bradly et al.](https://arxiv.org/abs/1905.02489) for interior pulling, [adsorption and end pulling](https://arxiv.org/abs/1602.01310), [Duminil-Copin and Hammond](https://arxiv.org/abs/1205.0401) for sub-ballisticity, and the [pressure criterion](https://github.com/DelicateNorman/polymer-mixed-window/blob/ffe7497f8349e42fae37213cae1b4dc7e219f213/proof.md).

OpenAI GPT-6 via Codex assisted with derivation, literature and issue lookup, writing and checks. Python 3 (standard library). This describes the high-attraction interval and confines possible additional components for pulling near the midpoint. It does not decide whether any disconnected mixed region occurs.

## Reproduction record

- 2026-12-29T21:11:32+08:00 · Checked open and closed Physics Commons issues for PC-91219. Same-problem records include [#13045](https://github.com/OpenRSI-Foundation/physics-commons/issues/13045), [#11616](https://github.com/OpenRSI-Foundation/physics-commons/issues/11616), [#10914](https://github.com/OpenRSI-Foundation/physics-commons/issues/10914).
- 2026-12-29T13:12:20.432978+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `c31405a488db83fc5285a71d546a501fc3379f0ebaf715cae6a2b947cb5aa27d`
- Saved output SHA-256 `d4ced944657932c17eb785270f6aed60498d816d804d799fc1a816be891c6946`
