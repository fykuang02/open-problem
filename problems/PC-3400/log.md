# PC-3400 work log

24 December 2026, UTC. [Problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-003400/). The page and prior-issue query was recorded at 11:56:08 by the local lookup script. No matching submissions appeared in the contribution index or GitHub search. The search covered commutator bounds for thermal transfer and the established spin-mirror construction. At 12:01:01 the one-particle mirror phases were tested at three lengths and the controlled rotation identity was checked.

Compressing the commutator onto a fixed input direction gives an ancilla witness. A static mirror reads a global parity invisible in every proper marginal. A separate controlled protocol tests the overlap with a maximally entangled spatial subspace.

At 12:01:19 dense five-site checks verified the adjoint Pauli identities with both Hamiltonian evolution and a controlled swap sequence. The error follows analytically from the random phase-flip channels.

The first manuscript write was at 12:02:03. Run `python -I -B -X utf8 check.py` and compare the result with [output.txt](output.txt). This is an expert-review problem with a local consistency test.

[Research excerpts](trace/original.jsonl) include timestamped search or page results, exploratory computations, file-write excerpts and local checks. They are selective. The outputs for web calls retain returned arXiv links. Exploratory commands may include rejected trials. File-write excerpts show the beginning of a write. Intermediate calculations were not independently recorded beyond the saved tools and paper. Local paths and unrelated metadata are omitted.

## Independent check

At 2026-12-24T19:56:08+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-003400/), contribution index and GitHub searches were checked. The search returned 0 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T20:15:46+08:00 to 2026-12-24T20:15:46+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).

## Revision for [review #6580](https://github.com/OpenRSI-Foundation/physics-commons/issues/6580#issuecomment-8035866400)

25 December 2026, UTC.

- 05:42:35–05:42:54. Re-read the stabilizer definition and Theorem 1, Eqs. (4)–(6), in [arXiv:2608.19315](https://arxiv.org/pdf/2608.19315), and the mixed-state version in Eqs. (S47)–(S48). The estimate in (1) follows from the two input expectations. This attribution also separates the existing dephasing protocols from the two spatial constructions here.
- 05:43:39. Reworked the opening and scope to claim a partial result for specified evolutions. Derived the mixed-ancilla implication and the relation of the commutator compression to the stabilizer average. Added a non-Pauli check and a saturation test at each allowed two-pair Schmidt rank.
- 05:44:04–05:44:05. Ran `python -I -B -X utf8 check.py` twice. Both returned zero with identical output and no standard error. The earlier outputs agree. The added stabilizer average and commutator slice both gave −0.099005202, and Schmidt ranks 1 to 4 all saturated the two-pair bound.

[Revision excerpts](trace/updates.jsonl) supplement the original records.
