# PC-3580 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T11:27:50+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003580/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T11:39:47+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared the gap and small-field susceptibility in DSL against the pulsed-field summary of Yu et al. Used the subtracted Landau determinant and a thermal winding sum to separate the velocity dependence from a two-field inequality. I tested its scale with a single-point calibration and integrated the thermally activated intraband weight.

No same-problem issue was located. Dai, Senthil and Lee give the low-field, low-temperature susceptibility. I derive a finite-field ratio bound uniform over anisotropic velocities and mode multiplicities and compare with the low-temperature summaries in Yu et al. The transport test uses the same gap.

## Verification

- 2027-01-02T11:38:14+08:00 · Study file modification time.
- 2027-01-02T11:40:56+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy checks quadrature refinements and the weak-field coefficient, solves the single-point velocity calibration and compares two representations of the Drude integral.

**Scope.** Restricted free quantum-disordered pair sector with illustrative parameter choices. The reported values are approximate and sensitive to background subtraction. No exclusion of a smaller component, determination of the electronic pseudogap or fit of interacting dissipative conductivity.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-003580/) · [Dai, Senthil and Lee](https://arxiv.org/pdf/1906.01656) · [Yu et al.](https://arxiv.org/pdf/1509.06206) · [Jana](https://arxiv.org/abs/cond-mat/9607053) · [Agterberg et al.](https://arxiv.org/abs/1904.09687) · [Michael et al.](https://arxiv.org/abs/2505.03358)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
