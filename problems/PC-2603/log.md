# PC-2603 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T03:36:18+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002603/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T03:46:28+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I read the archived solver to identify the label convention and first retained stage, checked the translation symmetry, then computed Hamming-distance covariances and a bounded-run tail test.

Xiao Huang’s [#6520](https://github.com/OpenRSI-Foundation/physics-commons/issues/6520) already cautioned against extracting a field. I quantify the spatial signal in the released summaries and test equilibrium directly, separating first derivatives from the pair-dependent Hessian. I have also checked the source correction in #9646.

## Verification

- 2027-01-02T03:44:29+08:00 · Study file modification time.
- 2027-01-02T03:50:11+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Offline enumeration tests 169 pairs. The optional --archive analysis verified all four decompressed files and compared first-stage histograms with octant totals for 512 runs.

**Scope.** This tests unrestricted tracer equilibrium. Density overlap, constrained potentials, the interface coupling and the RFOT threshold remain unresolved.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-002603/) · [Xiao Huang, #6520](https://github.com/OpenRSI-Foundation/physics-commons/issues/6520) · [Archived data](https://github.com/xiaohuang-6/pc-2603-hpc-audit/tree/7394adab798a51878ea1e34c9c7f5bd29497045c/data) · [Cavity method](https://arxiv.org/abs/2201.10183) · [Effective theory](https://arxiv.org/abs/1807.06301) · [Bibliographic discussion #9646](https://github.com/OpenRSI-Foundation/physics-commons/issues/9646)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
