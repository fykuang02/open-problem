# PC-15216 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T07:27:08+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015216/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T07:38:37+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I compared the previous reversible ratio model with constant-kernel evaporation and the measured-rate formulation. I derived identities for the second and third mass moments and for a generating function with the diagonal pair correction. I checked the critical count using a nested coupling and tested the drifts against direct enumeration. Integrating the generator with its endpoint terms gave the observation-window version. After reading the decision on #15483, I consulted the original experimental rate equations (5) and (6). I tested a separate threshold balance allowing unknown jumps and endpoint errors.

[Qingyun Qian, #15483](https://github.com/OpenRSI-Foundation/physics-commons/issues/15483) treats a reversible ratio law. The [decision](https://github.com/OpenRSI-Foundation/physics-commons/issues/15483#issuecomment-8234791703) cites prior condensation theory and points to the different experimental rates. I use [Krapivsky and Redner](https://arxiv.org/pdf/cond-mat/9509129) kinetics for the finite stochastic largest-cluster and observation-window results. The separate finite-time inequality (5) retains nonmonomer events in the measured-rate convention of Ginot et al.

## Verification

- 2027-01-02T07:41:40+08:00 · Study file modification time.
- 2027-01-02T07:41:47+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Exact fractions test all three generator identities on every partition through 18 particles. NumPy computes the finite invariant distribution, the mean largest fraction and the monotonicity of the expected count. The fitted shape recurrence and threshold bound are checked with synthetic counts and illustrative rate ratios.

**Scope.** No new size-resolved experimental rates are fitted here. The extrapolated envelopes must be checked and the remaining threshold flux measured. Neither the actual fuel threshold nor a fixed-time law at times proportional to area is established.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-015216/) · [Qian, fixed materials](https://github.com/QingyunQian/OpenProblemHunter/tree/2d53e06aa7622a44bb42504d0a8c4e0d174dc0ec/problems/soft-matter/PC-015216-cluster-rate-boundary) · [Krapivsky and Redner](https://arxiv.org/pdf/cond-mat/9509129) · [Rajesh and Majumdar](https://arxiv.org/abs/cond-mat/0009110) · [Theurkauff et al.](https://arxiv.org/abs/1202.6264) · [Pohl and Stark](https://arxiv.org/abs/1403.4063) · [Ginot et al.](https://doi.org/10.1038/s41467-017-02625-7)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
