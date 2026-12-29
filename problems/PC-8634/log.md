# Research record for PC-8634

Feng-Yuan Kuang (Huazhong University of Science and Technology). Research assistance by OpenAI GPT-6 in Codex. Selected events only.

- 2026-12-29 14:27:45 UTC · Retrieved the open and closed issue search. [#2537](https://github.com/OpenRSI-Foundation/physics-commons/issues/2537) and its review [#2542](https://github.com/OpenRSI-Foundation/physics-commons/issues/2542) find sum frequencies for conserved switches and separate bound and continuum interactions. I use their thermal-quench setting and the free asymptotic covariance formula. The construction here has a connected hopping graph, all dot orbitals mobile and a physical interaction mixing bare bound and continuum sectors.
- 2026-12-29 14:30 UTC · Examined contact-preserving nonlinear changes of variables as an alternative to a conserved switch. At symmetric channel center the lag derivative cancels. An inner-site detuning makes it nonzero. Tested the CAR identity and derivative on finite systems.
- 2026-12-29 14:38:59 UTC · Prepared the note and ran `python -B -X utf8 check.py`. The finite checks test a CAR identity and pole and coefficient formulas. Persistence at infinite lead length follows from the scattering and continuity argument. The output is saved in [check_output.txt](check_output.txt).

## Reproduction record

- 2026-12-29T22:41:18+08:00 · Checked open and closed Physics Commons issues for PC-8634. Same-problem records include [#2542](https://github.com/OpenRSI-Foundation/physics-commons/issues/2542), [#2537](https://github.com/OpenRSI-Foundation/physics-commons/issues/2537).
- 2026-12-29T14:45:06.645695+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `ab6d0e8d5340d2ebdd1bb13b94d2d3e443636e4bcb188cc0d7ae8bb047318ca0`
- Saved output SHA-256 `e29a4ddba989fc5daa86a539463e2ca80ca0c8a859f5edce8f78b0063a432180`
