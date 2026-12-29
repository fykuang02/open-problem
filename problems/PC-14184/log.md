# PC-14184 research record

Selected research and verification events. No full session trajectory is attached.

- 2026-12-29T21:30:31+08:00 — Retrieved the issue history for [Physics Commons, PC-14184](https://openrsi.foundation/openrsi-physics/commons/p/PC-014184/). The cap condition and two-velocity example in [#7032](https://github.com/OpenRSI-Foundation/physics-commons/issues/7032) give a sign test and opposite orderings with a varying velocity splitting. Here the velocity function stays fixed, has no top atom and is inversion symmetric. Angular narrowing alone changes the sign, with a computed transition constant.
- 2026-12-29T21:35:39+08:00 — Derived the scaled Jacobi operator, bounded the positive trial sequence's relative residual, and tested the saddle threshold against five mesh sizes using the eigenvector collision expectation.

The pole versus saddle prescription is motivated by [Tikhanovskaya, Sachdev and Patel, critical Fermi surface](https://arxiv.org/abs/2202.01845) and [Gu and Kitaev](https://arxiv.org/abs/1812.00120). The angular kernel here is an explicit test model.

OpenAI GPT-6 via Codex assisted with derivation, source comparison, writing and the reproduction script. Python 3 with NumPy and SciPy. This solves the comparison for a specified effective ladder assuming the Gu–Kitaev pole and probe overlap. No microscopic metallic model realizing the kernel is established, so the original microscopic universality question stays open.

## Reproduction record

- 2026-12-29T21:41:26+08:00 · Checked open and closed Physics Commons issues for PC-14184. Same-problem records include [#7032](https://github.com/OpenRSI-Foundation/physics-commons/issues/7032).
- 2026-12-29T13:42:28.578283+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `ea4de770ed8f43616e21445257d0499f01ac2bb050f337c7764280699eb0a122`
- Saved output SHA-256 `b3c188c572253097bf3c889494ce1ba8ba3c8403fc5b93416ca667ada53c7628`
