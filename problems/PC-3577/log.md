# PC-3577 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T15:29:28+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003577/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T15:50:21+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I checked the 64-run study and its two structural lemmas. A norm bound that discards the peak size yields a square-root loss. I retained the pair vector in the sum of norms, with separate hole and singlet budgets for the two operator orders. The first small-sector test has only one hole. To probe extended coherence separately I used quadratic column phases, then compared their Fourier concentration with the Parseval constraint for arbitrary phases.

[Xiao Huang, #6167](https://github.com/OpenRSI-Foundation/physics-commons/issues/6167) isolates the on-bond baseline and studies boundary and width effects by finite diagonalization. Here I use a number-conserving commutator with shifted bond pairs, a hole-counting sum rule and an explicit spread over many momenta. The uncertainty approach draws on Pitaevskii–Stringari and Momoi.

## Verification

- 2027-01-02T15:51:44+08:00 · Study file modification time.
- 2027-01-02T15:52:25+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Projected fermionic matrices at one hole, t/J=3 and axial twist 0.37 check the Ward commutator, both quadratic budgets as combined in the estimate and the oscillator identity. The separate phase check uses five lengths and two synthetic peaks.

**Scope.** The density response condition is not proved uniformly. A phase modulation may enlarge the tensor unit cell. Neither the comparison at converged bond dimension nor the existence of a two-dimensional PDW is settled.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-003577/) · [Xiao Huang #6167 proof](https://github.com/xiaohuang-6/ipeps-dmrg-pdw/blob/7e8b5e1757d58a9f099cb6aa75e2739e493b0e64/proof.md) · [PDW review](https://arxiv.org/abs/1904.09687) · [Chen, Haldane and Sheng](https://arxiv.org/abs/2311.15092) · [Yu and Zhu](https://arxiv.org/abs/2609.37191) · [Pitaevskii and Stringari](https://arxiv.org/abs/cond-mat/9210023) · [Momoi](https://arxiv.org/abs/cond-mat/9602138)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
