# Research log for PC-4354 H20

26 December 2026, UTC. This log summarizes the research and verification runs. The [time-stamped excerpts](trace/session.jsonl) and their [manifest](trace/manifest.json) retain selected public events from the primary Codex session. The selection omits private material, other projects, account activity, parallel sessions, and parts of the tool history. It is incomplete. Several exploratory calculations in the excerpts were superseded.

## Development

- 14:09–14:30. Started from the [H20 problem](https://openrsi.foundation/openrsi-physics/hubbard-2d/H20/), the [OpenRSI stability reduction](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H20-pseudospin/NOTES.md) and [Haoyu Sun's momentum bound](https://github.com/DavetheSlayer/pc-4354-hubbard-2d/blob/954400481071d2ed437e4cccb216c8e62ae80710/h20/REPORT.md) from [#8024](https://github.com/OpenRSI-Foundation/physics-commons/issues/8024). Conditioning on the entire opposite-spin occupation pattern led to a common matrix and an anti-Hermitian norm estimate. Separating odd displacements and nearest neighbors extended this first argument to 0.460 for sides from 80. A direct count over 93,148,960 momentum pairs checked the folded sums in that calculation.
- 14:39–14:49. Rechecked the matrix order, the spin averaging and the covariance argument. Tested spectral projections for sampled occupation configurations. These sample results could not control arbitrary configurations. Positive diagonal weights in the trace estimate and a separate free kinetic energy comparison gave better numerical margins. Estimates with a simplified structure factor still needed a bound valid for every admissible state.
- 14:49–14:54. Used a square root of the kernel deficit to define the observable in the covariance estimate. A positive trigonometric kernel transferred finite multipliers to larger lattices. A numerical search with NumPy and SciPy suggested the 321 triples in [multipliers.txt](spectral/multipliers.txt). The first integer calculation used a grid of side 512 for all sides from 1024.
- 14:55–15:03. Switched to a trial at the target particle count via the shifted energy ordering. Direct smaller grids gave stronger finite-size results. A grid of side 384 sufficed for the tail. Corrected the display of upper bounds to round upward. The exact rational decisions did not depend on the printed decimals.
- From 15:25. Reviewed the operator proof and its transfer to all sizes and repeated the certificate runs. Wrote an additional all-grid audit using a distinct cosine scale, 20 geometric terms and direct multiplication in the Bernstein basis. The independent full-grid calculation confirms the reported coefficient and margin for each size. On the 187 finite grids its margin floors differ from the main calculation by one or two units of $10^{-15}$. The revised proof specifies the zero mode, signed convolution indices and the distinction between exact symmetry and rounded output.

## Checks

Commands from the H20 directory, with Python 3.14.0 and NumPy 2.4.3 on the verification machine.

~~~text
python -I -B -S verify.py
python -I -B -S audit_grid.py
python -I -B spectral/verify_spectral.py --jobs 6
python -I -B spectral/audit_transform.py
python -I -B spectral/audit_all.py --jobs 5
~~~

The earlier [output](check_output.txt), the [spectral verifier output](spectral/check_spectral.txt) and the [three-case audit](spectral/audit_output.txt) were reproduced line for line. The [additional audit](spectral/audit_all_output.txt) verified every direct case and the tail reference. The main lower margin at side 52 is 133881903928 in units of $10^{-15}$. The uniform tail margin is 267603817829 in the same units. Both concern the density inequality in the [proof](spectral/README.md).

The finite scripts test arithmetic. The reductions in the written proof, including grid transfer, require mathematical review. The parent PC-4354 checker addresses a separate ground-state question. We did not submit these scripts to that checker or formalize the new argument in Lean.
