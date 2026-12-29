# PC-1189 research record

29 December 2026, UTC+08. Selected technical operations.

- 20:28–20:31. Inspected the problem statement, Physics Commons accepted record, GitHub issue history and earlier materials. Reviewed #6663 and Davoudi et al. on quench conventions. The test needs a strict compression of the boundary correction and a prescribed error at the same parameters.
- 20:43–20:44. Checked EHT and mean-force references. Derived the rank-one cut resolvent estimate and the empty-site endpoint for a local occupation sweep.
- 20:45. Ran `python -B -I -X utf8 check.py`. An initial uniform scalar mesh used 49152000000 simulated shots and an internal-energy allowance of 0.325645. Replaced it by a geometric mesh and used the local spectral variance. Switched to a stable occupation formula after an exponential overflow warning. Re-ran the same command. The final scalar shot count was 245760000 and the allowance 0.183927. The largest state-fit certificate in the twelve runs was 0.000507812 against a smallest baseline lower bound of 0.000959611.
- 20:46 onward. Wrote the support-width argument, scalar and derivative error budgets and confidence scope. Numerical results are simulated.

## Reproduction record

- 2026-12-29T20:45:20+08:00 · Checked open and closed Physics Commons issues for PC-1189. Same-problem records include [#6663](https://github.com/OpenRSI-Foundation/physics-commons/issues/6663).
- 2026-12-29T12:53:03.128649+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `ea7853963cf02b85096afe3124ae92f417bc32802049383f85c2776676755dfe`
- Saved output SHA-256 `c05ff0bd7b6cafb9a0b40b235cfb45fb8db7c3b28c50ca47ce998a72bd18546b`
