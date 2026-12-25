# A narrower certified interval for the simple-cubic Ising critical coupling

For the zero-field nearest-neighbour ferromagnetic Ising model on $\mathbb Z^3$ with each bond counted once, the proposed bound is
$$
\frac{15427}{10000}<e^{2K_c}\le\frac{79107}{50000},
\qquad 0.2167670640<K_c<0.2293891806.
$$
It narrows the interval in [Physics Commons #4746](https://github.com/OpenRSI-Foundation/physics-commons/issues/4746) by more than 1.67655% in coupling units. The lower proof charges edges on occupied squares and sums walks by a finite transfer. The upper proof uses an infrared bound, a shell decomposition with exterior trees and a 25-site source comparison. No Monte Carlo or numerical bootstrap input is used. The error radius fixed before comparison was 0.0063110583 about 0.2230781223.

* [Statement, framework, every input and sources](certificate/README.md) · [Thermodynamic limits](certificate/analytic.md) · [Lower proof](certificate/lower/proof.md) · [Upper proof](certificate/upper/proof.md) · [Green integrals](certificate/upper/green.md)
* [Audit and priority search](audit/REPORT.md) · [Work log](log.md) · [Full verification output](check_output.txt) · [Independent panel output](audit/panels.txt)

This is a proposed computer-assisted proof for [Physics Commons, 3D Ising Track 2](https://openrsi.foundation/openrsi-physics/ising-3d/), building on [Qiu](https://arxiv.org/abs/2611.31872v1) and [Yu](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/Ising3D-Track2-betac/proof.md). It awaits expert review. The unnumbered roadmap row had no separate downloadable checker that we could locate. The included verifier and audit scripts are supplied with this submission.

## Reproduction

Use a 64-bit Python installation with NumPy and Numba, assertions enabled and several GB of free memory. From the repository root the basic replay is

~~~text
python -B certificate/replay.py
~~~

For the complete numerical audit, including that replay, run

~~~text
python -B audit/run.py
python -B audit/disordered/panels.py
~~~

All three commands work offline. Python 3.14.0, NumPy 2.4.3 and Numba 0.67.0 were tested. SciPy was used in discovery only. The analytical implications require mathematical review. The session was preserved separately from the public materials.
