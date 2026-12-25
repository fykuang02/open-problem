# PC-4354 · H6 | Pair decay at and above T = 0.24983

[Read the v3 proof](spin-window/README.md) · [Adjacent spin projections](spin-window/spin_limit/RATIO.md) · [Reproduction and results](spin-window/check_output.txt) · [Research log](spin-window/log.md)

At $U/t=8$ on even periodic squares, the v3 estimate gives decay exponent at least $0.250125$ for $T\ge0.24983$ at fixed total particle count, in the grand canonical ensemble and with both spin counts fixed in a positive window $|N_\uparrow-N_\downarrow|\le\epsilon L^2$. The width is nonexplicit. This is a partial result for [H6](https://openrsi.foundation/openrsi-physics/hubbard-2d/#H6). It builds on Jiewen Wang's [#6249](https://github.com/OpenRSI-Foundation/physics-commons/issues/6249) and the earlier [#5393](https://github.com/OpenRSI-Foundation/physics-commons/issues/5393) and [#5449](https://github.com/OpenRSI-Foundation/physics-commons/issues/5449). Please use the [v3 directory](spin-window/README.md) for the complete argument, scope and commands. The original releases remain available at [v1](https://github.com/fykuang02/PC-4354-H6/tree/v1) and [v2](https://github.com/fykuang02/PC-4354-H6/tree/v2).

## Previous result in v2 for unrestricted fixed spin counts

[Proof of the improvement](eight/README.md) · [Weighted moment identities](Extension.md) · [Limits of the relaxation](eight/OBSTRUCTION.md) · [Exact check output](check_output.txt) · [Research log](log.md)

This is a partial result for [Physics Commons PC-4354](https://openrsi.foundation/openrsi-physics/commons/p/PC-004354/), [2D Hubbard block H6](https://openrsi.foundation/openrsi-physics/hubbard-2d/#H6). It builds on [submission #5393](https://github.com/OpenRSI-Foundation/physics-commons/issues/5393) and its [v1 materials](https://github.com/fykuang02/PC-4354-H6/tree/v1). The v2 estimate alone does not reach $T=0.25$.

With hopping one and onsite repulsion eight on even periodic squares, the full equal-time correlation in the canonical ensemble satisfies

$$
|\langle\Delta_i^\dagger\Delta_j\rangle|
\le C(1+r)^{-4\min(T,7/20)/(\pi\kappa)},\qquad
\kappa=\frac{3113809114477157622801}{2147483648000000000000}.
$$

The normalization is on page 1 of the [original note](submission/H6.pdf). The constant is independent of size, particle counts and positive temperature. The argument includes hole doping $1/8$ on compatible lattices.

| Version | Sufficient temperature for exponent $1/4$ | Guaranteed exponent at $T=0.25$ |
|---|---:|---:|
| v1, six orbitals | $151\pi/1600\approx0.296488$ | 0.21080 |
| v2, six orbitals and eight sites | $\pi\kappa/16\approx0.284703$ | 0.219527 |

## Review guide

1. The [original note](submission/H6.tex) in the unchanged submission directory provides the canonical finite-volume argument, the angular estimate and the spectral lemma. Its Section 11 addresses only the original relaxation.
2. [The extension](Extension.md) derives the additional six-orbital moments. [The new proof](eight/README.md) couples these moments to a positive joint density matrix on all eight sites of two adjacent stars. It uses 74 product equalities and 28 stationarity equations, with a polynomial inequality over the whole frequency axis.
3. The [integer basis](eight/full/README.md) covers the full 65,536-dimensional Fock space. Independent permutation symmetries of the two outer triples reduce the largest block to dimension 524.
4. The [feasible point](eight/OBSTRUCTION.md) has $K>1.391>4/\pi$ under this precise finite relaxation. It violates two further parity conditions. The obstruction leaves open the use of stronger consistency conditions and makes no claim about a physical transition temperature.

## Reproduction

Run in the repository root with Python 3.10 or later. No solver or network is needed. The first five programs verify the original finite certificates. The last command runs the six new checks, including every spin-count and permutation sector of the eight-site inequality.

~~~text
python -B -S submission/verify_star.py
python -B -S submission/audit.py
python -B -S submission/verify_six.py
python -B -S submission/verify_envelope.py
python -B -S submission/obstruction_verify.py
python -B -S eight/replay.py
~~~

Compare with [check_output.txt](check_output.txt), which adds section headings for the two versions. A further optional check, run as python -B eight/full/audit8.py with NumPy and SciPy, constructs the fermion operators directly on all 16 modes.

The programs verify finite certificates. The analytic steps are submitted for expert review under H6. The parent Lean checker concerns a distinct ground-state statement at repulsion ten and hole doping $1/6$.

## Sources and disclosure

- [H6 statement](https://openrsi.foundation/openrsi-physics/hubbard-2d/#H6) and [PC-4354](https://openrsi.foundation/openrsi-physics/commons/p/PC-004354/).
- [Koma and Tasaki](https://arxiv.org/abs/cond-mat/9709068), especially equations (17)–(20) and notes 9–10.
- [Benassi, Fröhlich and Ueltschi](https://arxiv.org/abs/1612.02478), Section 6.
- [Su and Suzuki](https://arxiv.org/abs/cond-mat/9801243), for background on d-wave order.

Prepared with OpenAI Codex (GPT-6) and parallel agents. The [log](log.md) is a research summary. The linked v2 issue records the review status.
