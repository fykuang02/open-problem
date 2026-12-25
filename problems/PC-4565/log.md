# PC-4565 research log

* 2026-12-23 20:00:41 UTC. Compared #2903 and #722. Use a one-qubit Clifford at each free end, matching the symmetric-label action of the mirrored gate. The symmetric chain Pauli labels identify with one full Laurent sector on a ring. The three end-label cyclic determinants are units 1,z^{-1},z. Reversal symmetry in the recurrence can then force the first local return to coincide with global label recurrence for every length.

* 2026-12-23 20:02:34 UTC. The all-length formula follows by separating ordinary eigenvalue roots, the constant root with quadratic order of contact, and the order-three roots giving a Jordan block. For lengths 2–25 checked the full physical propagation directly against the folded one, then added a separable-quotient order test for the prediction. All tests passed.

[Tool excerpts](trace/events.jsonl) give UTC times, selected searches, file operations and offline checks. Only source URLs from search outputs are included there.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004565/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T04:09:50+08:00 to 2026-12-24T04:09:50+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
