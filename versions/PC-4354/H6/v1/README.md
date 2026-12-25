# PC-4354 · H6 | Uniform decay of d-wave pair correlations

[Proof (13 pages)](submission/H6.pdf) · [TeX](submission/H6.tex) · [Check output](check_output.txt) · [Work log](log.md) · [Block H6](https://openrsi.foundation/openrsi-physics/hubbard-2d/#H6)

For the square-lattice Hubbard model with nearest-neighbor hopping 1 and repulsion 8, on even periodic squares in the canonical Gibbs ensemble, the proposed bound is

$$
|\langle\Delta_i^\dagger\Delta_j\rangle|
\le C(1+r)^{-400\min(T,7/20)/(151\pi)} .
$$

Here $r$ is the distance between closest periodic images. The normalization of $\Delta$ is on page 1. The constant is independent of size, particle counts and positive temperature. The proof allows fixed total number or fixed counts for each spin, including density $7/8$ on every compatible square.

| Argument | Sufficient temperature for exponent 1/4 | At T = 0.35 | At T = 0.25 |
|---|---:|---:|---:|
| Sections 1–5, all real U | $1/\pi$ | 0.27489 | 0.19635 |
| Four orbitals, U = 8 | $\pi/10$ | 0.27852 | 0.19894 |
| Six orbitals and spectral moments, U = 8 | $151\pi/1600$ | 0.29512 | 0.21080 |

The strongest threshold is about **0.29649**, meeting the first H6 target. The second target at 0.25 is open here. No physical transition temperature or zero-temperature order follows. This is a partial result on [Physics Commons PC-4354](https://openrsi.foundation/openrsi-physics/commons/p/PC-004354/) for expert review under H6.

## Where to check the argument

- Sections 2–4 use Koma–Tasaki complex rotations. Translating both centers after splitting the bonds into matchings permits a uniform heat equation bound for the angular term. No symmetry is assumed for the perturbed Gibbs state.
- Section 5 gives an entirely analytic proof for the first row. Section 6 supplies a local commutator identity and a separate four-orbital estimate.
- Sections 7–10 prove the strongest bound. The finite-volume frequency argument works on the full Fock space with the canonical projection in the trace. An exact six-orbital inequality and a global polynomial inequality in band energy and frequency reduce the radial coefficient to at most $158288955408243/104857600000000 < 151/100$. The rounded rational coefficient is used throughout the statement.
- Section 11 and [the supplementary derivation](submission/obstruction.md) give independent evidence about the method's limitations. A feasible moment point at $27/20$ rules out reaching $4/\pi$ solely from the specified relaxation. The point is not claimed to be a Hubbard Gibbs state.

## Reproduce

Run from the repository root with Python 3.10 or later. All five programs use only the standard library.

```sh
python -B submission/verify_star.py
python -B submission/audit.py
python -B submission/verify_six.py
python -B submission/verify_envelope.py
python -B submission/obstruction_verify.py
```

The first two scripts concern the four-orbital comparison only. The third checks all 4,096 integer pivots in 49 blocks. The fourth checks 136 Bernstein boxes and the exact band average. The last reads [rational input data](submission/obstruction_data.py) and checks 144 positive definite Hankel coefficient matrices for the limitation in Section 11. Rounded decimals are for orientation only. All certificate decisions use integers or exact fractions. These local tests do not verify the entire mathematical argument.

To typeset the included PDF, use `tectonic --untrusted submission/H6.tex`. A TeX installation may need to fetch standard packages and fonts on the first run.

## Sources

- [Physics Commons PC-4354](https://openrsi.foundation/openrsi-physics/commons/p/PC-004354/) and [2D Hubbard block H6](https://openrsi.foundation/openrsi-physics/hubbard-2d/#H6).
- [Koma and Tasaki](https://arxiv.org/abs/cond-mat/9709068), especially equations (17)–(20) and notes [9] and [10].
- [Benassi, Fröhlich and Ueltschi](https://arxiv.org/abs/1612.02478), Section 6.
- [Su and Suzuki](https://arxiv.org/abs/cond-mat/9801243), for background on d-wave long-range order.

Research draft prepared with OpenAI Codex (GPT-6) and parallel Codex agents. The proofs and priority have not been independently confirmed by Physics Commons. The parent Lean milestone concerns a different zero-temperature problem at repulsion 10 and hole doping 1/6.
