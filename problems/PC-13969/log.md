# PC-13969 technical record

29 December 2026, UTC+8. Redacted technical milestones.

* 20:28–20:29. Read the problem and accepted index, checked the same-question issue search. Looked up chromatic roots of random graphs and the Galois question. Power sums give a lower bound on the nonreal fraction. They leave the total multiplicity of rational factors largely unconstrained.
* 20:36. Inspected the algebraic survey and finite graph Galois computations. Used values at negative arguments to estimate the zero count in a growing disk.
* 20:40–20:41. Checked [Sokal's disk estimate](https://arxiv.org/abs/cond-mat/9904146). Used insertion in an acyclic ordering to obtain the needed lower bound at minus one, and a circle centered at minus one to avoid any rational-root multiplicity assumption.
* 20:41–20:42. Ran `python -I -B -X utf8 check.py`. Orientation counts, insertion, power sums and the disk inequality passed on 1,099 graphs. Wrote out the estimates and separated the degree conclusion from the unresolved Galois statement.

## Reproduction record

- 2026-12-29T20:45:30+08:00 · Checked open and closed Physics Commons issues for PC-13969. No earlier submission on this problem was identified.
- 2026-12-29T12:53:15.619738+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `ef85d140a5c3ef4212b7684b82017fc8c6d201f2039ac87a075381c6972cadc5`
- Saved output SHA-256 `0c124b2459afd58a71c790193190368228012e07d225b5609ac00d6c1698ba2d`
