# Research log · PC-90904

Selected research events. OpenAI GPT-6 via Codex assisted with the source comparison, derivation, code and manuscript.

- 2026-12-29T22:28:08+08:00 · Reviewed the issue history. I use the equilibrium setting of [#7734](https://github.com/OpenRSI-Foundation/physics-commons/issues/7734) and the occupation method in [#13457](https://github.com/OpenRSI-Foundation/physics-commons/issues/13457). Its low-temperature amplitude upper scale U log(e/U) becomes U^(15/14). [#11320](https://github.com/OpenRSI-Foundation/physics-commons/issues/11320) discusses reflection positivity and the infrared sum rule. I do not assume that the sum rule closes.

- 2026-12-29 14:29 UTC · Compared particle-hole occupation bounds with the centered cubic residual. The occupation estimate alone retains a logarithm at the Fermi surface.
- 2026-12-29 14:30 UTC · Used the signed spectral weight and free propagation to isolate the low-energy term. Checked the shell balance with w=h^(1/7) and the sign of the opposite-spin density contraction.

- 2026-12-29T14:33:17+00:00 · Ran `python -B -X utf8 check.py` twice. The outputs agreed. The finite Fock-space script tests operator identities and the signs in the staggered commutator. The scale estimates use the three-dimensional dispersion analytically.

```text
Two spins and 256 Fock states. CAR, density contraction and interaction commutator passed.
```

## Reproduction record

- 2026-12-29T22:41:18+08:00 · Checked open and closed Physics Commons issues for PC-90904. Same-problem records include [#13457](https://github.com/OpenRSI-Foundation/physics-commons/issues/13457), [#11320](https://github.com/OpenRSI-Foundation/physics-commons/issues/11320), [#7734](https://github.com/OpenRSI-Foundation/physics-commons/issues/7734).
- 2026-12-29T14:45:06.799526+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `01592deda994575ffc8ecf7e787428c6d9d405803fd32ef172fd437ad3cb9cfd`
- Saved output SHA-256 `c1d4a977322eac70732c05e89489d27154de6447dfe9c1b56973a64724fe42e3`
