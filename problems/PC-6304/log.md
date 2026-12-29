# PC-6304 research record

29 December 2026, UTC+08. Selected technical operations.

- 20:55–20:58. Inspected the filtered Physics Commons inventory, statement and accepted records. Queried GitHub issue history via fetch60.py and compared pinned materials via read_prior.py. [Issue 280](https://github.com/OpenRSI-Foundation/physics-commons/issues/280) excludes dispersionless bands and gives a first-power bound for one dispersive orbital.
- 20:58–21:01. Checked the thermal clustering and Planckian references. Considered a density-preserving local frame change to remove the linear perturbation, and the separate case of a nonzero zero-velocity atom.
- 21:08–21:10. Checked Salmhofer's Theorem 1 and the weak-integrability-breaking reference. A conjugated Hamiltonian need not retain finite range. Instead computed the first-order shifted moving-probe defect and tested the contribution of the fixed flat spectral subspace.
- 21:11–21:12. Wrote the uniform estimates and ran `python -B -I -X utf8 check.py`. All nine cancellations agreed within 1e-11. The flat-band near-origin mass exceeded 0.25 for all four sampled times, reaching 0.25021461 at 1000. No finite-time power law was fitted.

## Reproduction record

- 2026-12-29T21:11:35+08:00 · Checked open and closed Physics Commons issues for PC-6304. Same-problem records include [#280](https://github.com/OpenRSI-Foundation/physics-commons/issues/280).
- 2026-12-29T13:13:48.727114+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `ed6f4e30c4179a73d1170c8aca9bbba634e6c1483c2972aa54a5f33f4360e315`
- Saved output SHA-256 `5f5560edbccabdcafd34116c3c1da8ff4c1f3b408307423d86d41dfcfbcf8126`
