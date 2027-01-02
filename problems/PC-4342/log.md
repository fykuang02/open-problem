# PC-4342 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T15:29:25+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004342/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T15:50:21+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared the reported finite-size roots to the relative polynomial basis in the sphere norm. A constant fit to a positive coefficient did not recover the values. I factored all paired evaluations, isolated the five-particle exception, and found that two unpaired variables determine the degree-ten extension after fusing a third pair. Comparing two coefficients forced the negative polynomial ratio. I then proved injectivity by the maximal pairing restriction and interpolation. The independent sphere norm calculation uses opposite leading basis signs. I checked dominance by matching pairs and singles and obtained the root coefficient by removing outer pairs. A direct full expansion was avoided by separating the lift through the discriminant from the local tests. The code then solved the remaining low levels using sorted exponent tuples. After the 14- and 16-particle runs, I added a distinct zero-center test for the fusion identity, reran all five sizes and compared the integer orbit counts. Larger Gram values alone supply no existence test.

I found no earlier same-card solution. Sreejith et al. reported numerical mixings at N = 8, 10 and 12. Full pairing, a five-particle exclusion and six-particle compatibility fix the parameter without fitting. A discriminant extension argument and finite integer certificates give two additional sizes, with λ₁₄ ≈ −0.17464884 and λ₁₆ ≈ −0.17275316.

## Verification

- 2027-01-02T15:51:44+08:00 · Study file modification time.
- 2027-01-02T15:52:34+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Checks translation-invariant multiplicities, both relative polynomials, exact sphere Gram matrices, all coefficients of the six-particle specialization and the limiting squared parameter. Generates and replays integer coefficient tests at every required level through N = 16. Use ordinary Python with assertions enabled.

**Scope.** Existence for arbitrary particle numbers, a positive bulk gap and adiabatic continuity remain open. The exceptional pure A line is unresolved at odd M = N/2. The sign convention for the mixing is stated in the proof.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-004342/) · [Sreejith, Fremling, Jeon and Jain](https://arxiv.org/pdf/1809.06325) · [Stacks Project, Cohen–Macaulay rings](https://stacks.math.columbia.edu/tag/00N7) · [Stacks Project, Krull intersection](https://stacks.math.columbia.edu/tag/00IP)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
