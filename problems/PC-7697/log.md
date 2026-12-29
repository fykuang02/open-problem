# Research log · PC-7697

Selected research events. OpenAI GPT-6 via Codex assisted with the source comparison, derivation, code and manuscript.

- 2026-12-29T22:28:05+08:00 · Reviewed the issue history. I use [#4795](https://github.com/OpenRSI-Foundation/physics-commons/issues/4795) for the corrected projector convention and the commuting comparison, parity masks and polar identification of [#10983](https://github.com/OpenRSI-Foundation/physics-commons/issues/10983). That result reaches 0.99. I combine a shared-support estimate with an exact tiling incidence count.

- 2026-12-29 14:30 UTC · Compared the common-filter angle with the union-support estimate. Counted the overlapping wheels in the triangular dual and evaluated the endpoint polynomials.

- 2026-12-29T14:32:03+00:00 · Ran `python -B -X utf8 check.py` twice. The outputs agreed. The script checks the dual incidences, masks and strict numerical margins by exact arithmetic.

```text
22/25 lower bound rounded down to millionths 32137
89/100 lower bound rounded down to millionths 254900
93/100 lower bound rounded down to millionths 816428
```

## Reproduction record

- 2026-12-29T22:41:18+08:00 · Checked open and closed Physics Commons issues for PC-7697. Same-problem records include [#4795](https://github.com/OpenRSI-Foundation/physics-commons/issues/4795), [#10983](https://github.com/OpenRSI-Foundation/physics-commons/issues/10983).
- 2026-12-29T14:45:06.840368+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `cc258996e99b2824aa38897c5c879370a984432fdb0d2368dc47795bba1406b5`
- Saved output SHA-256 `e02bee9c0be142255c5452f2da6f2dee5b1c6b8007f00cea3569dcfb3ea41e79`
