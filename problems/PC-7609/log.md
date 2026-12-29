# PC-7609 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 in Codex. Selected research milestones only.

2026-12-30T00:45:47+08:00 · Retrieved the problem and checked open and closed issue results. No earlier same-problem submission was identified for PC-7609. Search hit [#8079](https://github.com/OpenRSI-Foundation/physics-commons/issues/8079) refers to a different problem. The companion PC-7608 calculation treats an electron-like parameter point and a staggered moment bound.

2026-12-30 00:46–00:48 +08:00 · Compared cylinder studies with the t–J benchmark and separated a harmonic moment of the structure factor from long-range order.

2026-12-30 00:54–00:56 +08:00 · Tested a tile upper bound with an independent polarized region. A four-by-four even tile preserves the staggered orientation across tile boundaries. A square of unoccupied momenta gave a stronger polarized trial than disconnected plaquettes. Derived the site-spinor projection costs and checked the margins.

2026-12-30T00:57:15+08:00 · Ran check.py and saved check_output.txt. The script checks a half-filled tile trial quotient, crossing energies and the inequalities by rational arithmetic. The two-region state is used only as an energy witness.

## Reproduction record

- 2026-12-30T00:58:15+08:00 · Checked open and closed Physics Commons issues for PC-7609. No earlier submission on this problem was identified.
- 2026-12-29T17:00:53.119785+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `51f81f2059fac6e3c8d74bde5bdfa568b6a33dede8ee646e3c2d811ca019ca30`
- Saved output SHA-256 `c9b4ea70edfdd1787f5677ae42a39c05bf870c505924906a8bccb6203e180a0f`
