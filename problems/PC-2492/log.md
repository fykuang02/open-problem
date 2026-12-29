# Research log · PC-2492

Selected research events. OpenAI GPT-6 via Codex assisted with the source comparison, derivation, code and manuscript.

- 2026-12-29T22:28:02+08:00 · Reviewed the issue history. [#4866](https://github.com/OpenRSI-Foundation/physics-commons/issues/4866) gives moment and frequency reconstruction bounds and small-cluster checks. I isolate a thermodynamic inelastic contribution that is absent in the one-particle response, using exchange parity and the repulsive two-particle pole.

- 2026-12-29 14:28 UTC · Checked previous spin sum rules and the frequency range outside one-particle transitions.
- 2026-12-29 14:36 UTC · Compared spin and one-particle insertions. Exchange oddness removes the entire initial interacting block from the upper sideband calculation. Retained a smooth high-frequency bin to control the activity remainder.

- 2026-12-29T14:38:57+00:00 · Ran `python -B -X utf8 check.py` twice. The outputs agreed. Finite-volume checks compare the selected transitions of the complete opposite-spin sector against the plane-wave formula, including the zero at q=0.

```text
q/(2pi/L) [0, 0] B 0.0
q/(2pi/L) [1, 0] B 0.001278928
q/(2pi/L) [2, 1] B 0.005407384
q/(2pi/L) [3, 3] B 0.011776978
```

## Reproduction record

- 2026-12-29T22:41:21+08:00 · Checked open and closed Physics Commons issues for PC-2492. Same-problem records include [#4866](https://github.com/OpenRSI-Foundation/physics-commons/issues/4866).
- 2026-12-29T14:45:07.186823+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `e677769d35efc5498f00c660bec289994d7599397ce675f6fb229759b167fbbf`
- Saved output SHA-256 `90ba183ab475b9e5a8d5c855cbdc8d6afe6e9b3547acf172fbe98d5ac9273e06`
