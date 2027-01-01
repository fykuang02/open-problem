# PC-8363 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T07:27:02+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008363/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T07:38:36+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I compared the reported density sweep and source symmetry with the actual four-orbital model. I retained the momentum-dependent interlayer matrix and worked at fixed mean filling via the chemical potential supremum. I used secant inequalities in place of differentiating an asymptotic remainder. To constrain the endpoint I compared hole-state trial energies and tested a sign-weighted orbital commutator against a binned Pauli cost. I checked both the source and zero-source compressions on an eight-mode Fock space.

The identifier search returned an unrelated challenge. Beyond the bias window discussed by [Wei et al.](https://arxiv.org/pdf/2604.07185), I use a local Schrieffer–Wolff expansion, keeping both orbitals, to control the source response uniformly in volume through second order. A separate stationarity inequality and energy trials constrain the horizontal endpoints of the proposed curves.

## Verification

- 2027-01-02T07:37:59+08:00 · Study file modification time.
- 2027-01-02T07:41:46+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Integer and rational checks bound the orbital costs and trial comparisons. NumPy tests the second-order compression against transformed source and interaction legs, and compares finite-block free energies at four biases. This is a transformation check only.

**Scope.** The joint high-bias and shrinking-source limit does not settle the zero-source Bethe–Salpeter instability at each fixed bias. I do not determine a transition temperature or establish or exclude a dome.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-008363/) · [Wei, Liu, Yang and Jiang](https://arxiv.org/pdf/2604.07185) · [Field-induced pairing](https://www.nature.com/articles/s41467-025-67880-5) · [Qiu and Yao](https://arxiv.org/abs/2603.11235) · [Bravyi, DiVincenzo and Loss](https://arxiv.org/abs/1105.0675)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
