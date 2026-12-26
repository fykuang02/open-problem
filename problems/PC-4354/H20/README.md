# PC-4354 · H20 · Minimum pseudospin at weak repulsion

Feng-Yuan Kuang · Huazhong University of Science and Technology

[Proof and thresholds](spectral/README.md) · [Integer certificate](spectral/multipliers.txt) · [Main output](spectral/check_spectral.txt) · [Full arithmetic audit](spectral/audit_all_output.txt) · [Work log](log.md) · [Redacted research excerpts](trace/)

For the nearest-neighbor repulsive Hubbard model on periodic $L\times L$ squares with $4\mid L$, hopping $t>0$ and hole doping $1/8$, every ground vector at total particle number $7L^2/8$ is annihilated by the staggered on-site pair annihilator. The result also holds in the balanced ground space.

| Minimum side $L$ | 20 | 24 | 28 | 32 | 36 | 40 | 44 | 48 | 52 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Upper endpoint of $0<U/t\le U_{\max}$ | 0.370 | 0.440 | 0.470 | 0.485 | 0.494 | 0.501 | 0.505 | 0.508 | **0.510** |

This partial result for [H20](https://openrsi.foundation/openrsi-physics/hubbard-2d/H20/) extends the weak-coupling regime of [Haoyu Sun's #8024](https://github.com/OpenRSI-Foundation/physics-commons/issues/8024) and uses the electron-stability idea of the [OpenRSI H20 proof](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/tree/a1992a2d6795ab26172d34e8d69c8484cf523824/H20-pseudospin). We combine both spectral bounds for a conditional one-body matrix with a comparison of particle sectors and a variance estimate for a Fourier kernel with signed coefficients. The derivation is self-contained. There is no claim of d-wave order, a result for all repulsive couplings, or an end-to-end Lean proof.

## Reproduction

From the present directory, with Python 3.10 or newer and NumPy installed, run the following commands in order.

~~~text
python -I -B spectral/verify_spectral.py --jobs 6
python -I -B spectral/audit_transform.py
python -I -B spectral/audit_all.py --jobs 5
~~~

The [main verifier](spectral/verify_spectral.py) checks the finite inequalities for all 187 sides from 20 to 764 in steps of four and for a separate reference grid of side 384. The proof transfers this last certificate to every admissible side from 768 onward. For a short test run `python -I -B spectral/verify_spectral.py --tail-only`. The [complex transform audit](spectral/audit_transform.py) independently checks the cases $L=40$, $L=52$ and the common tail. The [all-grid audit](spectral/audit_all.py) reads the finite claims in the archived main output and recomputes bounds on every grid. The scripts need no network or optimization software.

The [earlier argument](EARLIER.md) through $U/t=0.460$ and its [review](REVIEW.md) are included for comparison. The top-level `verify.py`, `audit_grid.py` and `check_output.txt` belong to that earlier calculation. All files for the $0.510$ proof are under [spectral](spectral/).
