# PC-90127 research record

29 December 2026, UTC+8. Selected milestones.

* 20:57–21:00. Checked the problem card, recorded community claims and supporting materials. Compared the proposed test with the base restrictions and coupling regimes there.
* 21:00–21:14. Derived the real-field angular envelope and the finite-cover completion. Consulted Watanabe on tree comparisons, coupling monotonicity and strict deletion. The problem card's reference to Cao and Xiao was available but I could not directly check that manuscript.
* 21:14. Ran `python -I -B -X utf8 check.py` on a seven-edge multigraph. The exact tangent separation and partial matching completions passed. Saved `check_output.txt`.
* Derived a finite feasibility criterion from monotone iteration, including the case when the infimum is zero.

The finite checks are illustrative. The paper gives the analytic proof and states where strict comparison remains unresolved.

## Reproduction record

- 2026-12-29T21:11:42+08:00 · Checked open and closed Physics Commons issues for PC-90127. Same-problem records include [#12398](https://github.com/OpenRSI-Foundation/physics-commons/issues/12398), [#4269](https://github.com/OpenRSI-Foundation/physics-commons/issues/4269), [#2077](https://github.com/OpenRSI-Foundation/physics-commons/issues/2077), [#2271](https://github.com/OpenRSI-Foundation/physics-commons/issues/2271), [#1709](https://github.com/OpenRSI-Foundation/physics-commons/issues/1709).
- 2026-12-29T13:15:59.766274+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `aa1dd263b771a7f956db681d70ad55eef95dca474e39f42cd870925cfd89e859`
- Saved output SHA-256 `2839992f36a8be7fb8db060187c9681ddbbc27d3249ca8a69459fc8661680352`


## Revision after [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13751#issuecomment-8206406279)

2026-12-30T17:59:57+08:00 · Read [Cao–Xiao, Zenodo 25270017](https://zenodo.org/records/25270017/files/ising-cumulants-on-random-lifts.pdf?download=1), especially pp. 2, 5–7, 15–16, and [Watanabe, Appendix E.7](https://arxiv.org/pdf/2612.02542#page=193). The earlier note had not credited the deterministic coverage in the first paper. Removed the duplicated extrema from the claim. Derived connected completions with extra sheets and the signed interval bound. Exact matching checks ran through depth four and 729 direct triangle sums passed the modulus test. Previous hashes refer to the old script. Revision supported by OpenAI Codex.

2026-12-30T18:00:20+08:00 · One initial trial grid contained an angle tuple outside the sufficient interval. The direct comparison therefore uses tuples whose tree intervals stay inside the hypotheses. No claim is made about the excluded cases.

## Second revision after the [priority review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13751#issuecomment-8220267359)

- 2026-12-31T00:29+08:00 · Checked [Watanabe v2](https://arxiv.org/pdf/2612.02542v2#page=20), Lemma 3.3 and Proposition 3.5 on pp. 20–21. His family gives strict decrease with the sheet count. The earlier revision understated that input.
- 2026-12-31T00:30+08:00 · Read [Cao and Xiao](https://zenodo.org/records/25270017/files/ising-cumulants-on-random-lifts.pdf?download=1#page=14), especially pp. 5–7 and 14–16, including Proposition 6.2. With a single cyclic permutation away from a connected remainder the all-degree existence claim is already covered. Withdrew it in the manuscript and issue draft.
- 2026-12-31T00:31+08:00 to 00:33 · Examined what the original endpoint witness can add. A multiplicity bound alone does not certify a lift where no path tree fits. Used strict convexity at sibling branches to move leaves and reduce the maximal label count, balancing targets across prefixes on complete graphs. Counted labelled matchings for a fixed root, separating the connected lists by the size of the component at that root.
- 2026-12-31T00:34+08:00 · Ran python -I -B -X utf8 check.py. Completed witnesses for n from 4 to 8 at 4, 13, 55, 280 and 1713 sheets. Two exact tangent comparisons passed for n=4. The four-sheet star enumeration gave 5184 successful rooted embeddings and 4608 connected lists.
- 2026-12-31T00:35:37+08:00 · Rechecked the endpoint labels, dimension-four cyclic orientation, and scope of the capacity bound. Drafted the correction and added the new proof with OpenAI Codex assistance. These are finite tests in support of the analytical argument.
