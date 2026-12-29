# PC-15137 research record

29 December 2026, UTC+08. Selected milestones, with private account details and paths omitted.

- 20:56–20:58. Checked the current candidate inventory, issue search, accepted reports and pinned material. Reviewed the problem statement and posing literature.
- 20:58–21:01. Read #2800's excess-energy convention and the finite-bath conditioning estimates. To handle growing bath volume considered a fixed local energy and a bath relative-entropy correction, evaluated through local source pressures.
- 21:08–21:11. Used a truncated local-source ball and a marginal repair to control the full trial space. Proved convergence of imaginary-time insertions from real-time local convergence using a damped strip estimate. Added a separate conventional excess-energy result for a conserved interface. Ran `python -B check.py` on a quantum end spin and classical Ising exterior. The local and excess energies at length 40 agreed with the transfer-matrix limits to within 10^(-7), while the two conventions differed by about 0.1055.

## Reproduction record

- 2026-12-29T21:11:42+08:00 · Checked open and closed Physics Commons issues for PC-15137. Same-problem records include [#2800](https://github.com/OpenRSI-Foundation/physics-commons/issues/2800).
- 2026-12-29T13:12:23.434555+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `ce1cf8943dcca28cb472f3a2d0c6ee05d0cc6152d399af8404afa234d5f6f8a1`
- Saved output SHA-256 `33338e675c52656425e6b953d8dc203fe5c0f5db0fba48e1236c3539b5b9ab2e`
