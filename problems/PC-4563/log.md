# PC-4563 research log

2026-12-28 UTC. Selected technical record. The card calls for expert review.

- 12:39–12:40. Read the problem, issue search, accepted review and [Qian's proof](https://github.com/QingyunQian/OpenProblemHunter/blob/0e1e4b88610c0dd35f3fddcb747fbc9e7bdeaecf/problems/PC-004563-result/proof.md) with Get-Content. Identified the quadratic trace tests and two-control mixing lower bound as reusable inputs.
- 12:40–12:42. Checked arXiv [1509.06543](https://arxiv.org/pdf/1509.06543), [2105.08022](https://arxiv.org/pdf/2105.08022) and [2612.13676](https://arxiv.org/pdf/2612.13676) via web search and PDF text, especially Conjecture 8.1, Table I and supplement VI. Searched for “dual unitaries dimension controlled generic brickwork singular 2026 gates parameters”. The targeted search does not establish priority.
- 12:42–12:44. Derived the simultaneous specialization for all directed pairs. Recorded both successive limits, the rank of the diagonal map on connected orbits, and the separate local lower bound. The comparison is confined to the generic controlled locus.
- 12:44:24. Ran `python -B -I -X utf8 check.py`. The exact regression checked 1536 overlap series and 18459 support partitions. Saved stdout to `check_output.txt`.
