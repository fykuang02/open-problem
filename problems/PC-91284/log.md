# PC-91284 research record

Selected events only. This is a summary, not a raw trajectory.

- 2026-12-29T20:57:34+08:00 — Retrieved the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091284/) or its public issue history for comparison. I use the [planar estimate for PC-90112](https://github.com/OpenRSI-Foundation/physics-commons/issues/1353), the model and restricted construction of [#11430](https://github.com/OpenRSI-Foundation/physics-commons/issues/11430), the midpoint bounds of [#12346](https://github.com/OpenRSI-Foundation/physics-commons/issues/12346), and the error budget, central majority rule and slope tests of [#12817](https://github.com/OpenRSI-Foundation/physics-commons/issues/12817). The new steps are integer quantization of a conserved slice parameter, equality in the planar bound and matching the two centers.
- 2026-12-29T13:06:29+00:00 — Retained the integer slice offset and perimeter in the majority recurrence. Read the planar mixed-area proof, then checked its equality geometry, the rational budget and explicit majority transitions.

See [planar lemma (4) and steps (6)–(7)](https://github.com/DelicateNorman/pc-90112/blob/a1f262af375703a815a37df032061a3d92273031/proof.md), [integer layers](https://github.com/DelicateNorman/barlow-reversals/blob/162c3c9685233e1fcab8c8d0e0ea3ee71289eec2/proof.md) and [midpoint accounting](https://github.com/DavetheSlayer/physics-commons-solutions/blob/366496a32108bcafa9183ab22dec3b8ac882c3c8/pc-91284/proof.md). For context see [Strachan](https://arxiv.org/abs/2609.31331).

OpenAI GPT-6 via Codex assisted with derivation, literature and issue lookup, writing and checks. Python 3 (standard library). This turns the box-slice assumption into a conclusion on a macroscopic core. A compensating particle gain in the remaining caps is not excluded, so F(n_r)=1 is still open.

## Reproduction record

- 2026-12-29T21:11:32+08:00 · Checked open and closed Physics Commons issues for PC-91284. Same-problem records include [#12817](https://github.com/OpenRSI-Foundation/physics-commons/issues/12817), [#11430](https://github.com/OpenRSI-Foundation/physics-commons/issues/11430), [#12346](https://github.com/OpenRSI-Foundation/physics-commons/issues/12346).
- 2026-12-29T13:12:20.488696+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `a1aa75846a31e16c44303930d99dace903bd520e0b1887c0109bc28aaa210c48`
- Saved output SHA-256 `fe44a2e3f30b00b6c8345c5e2c2871972e00fbb196b080356072cce207e48ab1`
