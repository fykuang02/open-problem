# PC-2260 research record

29 December 2026, UTC+08. Selected technical operations.

- 20:28–20:31. Inspected the problem statement, Physics Commons accepted record, GitHub issue history and earlier materials. Compared #6745 with the all-later-window definition and the extended Heisenberg benchmark.
- 20:33–20:34. Checked the effective dimension argument of Short and Farrelly. Looked for a spatial plateau with fixed local couplings and a controlled long-time RMS.
- 20:47–20:49. Chose a positive rank-zero probe so the stationary RMS and every later time window admit bounds from the first moment. Constructed the two coupled symmetric blocks and a dimer remainder. Tested small magnetic-zero spaces at tolerance 0.515. At eight sites the first sampled window was already too weak for a useful positive lower bracket.
- 20:49–20:50. Changed the benchmark to 0.495 at ten and twelve sites. Replaced individual midpoint windows with a residual-phase FFT and a trapezoidal and interpolation error allowance to cover all earlier real times up to a monotone cutoff. Ran `python -B -I -X utf8 check.py`. The largest cutoff was 1513.247 and the twelve-site spin-zero bracket was 0.588–0.592.
- 20:50 onward. Wrote the separate large-plateau lower bound and stationary-mean hypothesis. Kept the finite spectral tests distinct from a proof of non-Abelian ETH.

## Reproduction record

- 2026-12-29T20:45:23+08:00 · Checked open and closed Physics Commons issues for PC-2260. Same-problem records include [#6745](https://github.com/OpenRSI-Foundation/physics-commons/issues/6745).
- 2026-12-29T12:53:10.622449+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `a109b7835f6db2c3a044c187f6e5f2cb2a9fb4d2de9162a6ad3fb345b0bb5c1e`
- Saved output SHA-256 `c42c0dc6a3d6f61c1fb39f3b3146230ca2e3e3795f01a1d490ed023ff24ad757`
