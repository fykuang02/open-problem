# PC-4238 · Research record, 23 December 2026 UTC

* 2026-12-23 12:32:18 UTC. Read challenge #4755. Specify the conditional Pauli distribution explicitly. The averaged Pauli weights in a Clifford compilation are self-dual at fugacity 1/3. Differentiation should force extensive input support even for arbitrary circuit depth. Combine this with product tests on separated light cones to obstruct whitening at shallow depth.
* 2026-12-23 12:33:57 UTC. The first-encounter count can lose a factor of two when two occupied wires enter one gate. Replaced an initial threshold estimate by the chord bound on one minus the attenuation using v at least half the input weight. This yields the uniform constant (1-exp(-2c/3))/4. Exact Clifford sums verified the self-dual mean through eight sites.
* 2026-12-23 12:34:47 UTC. A second resonant Trotter step has bounded Pauli propagation through every contiguous segment. This lets the local test work at arbitrary depth after an admissible choice of the noise rate. Checked the support invariant under nineteen steps in the small-ring examples.
* 2026-12-23 12:54:52 UTC. At final duplicate screening read #5507 and its proof at 70a276f, posted 12:46:29 UTC after this local Clifford draft. Its g=1,h=2 moving pair differs from the g=2,h=1 bounded-support example but both obstruct whitening for special Clifford steps. Retain independent self-duality argument. Extend to arbitrary ZZ angles at g theta=pi/2 using computational dyad sectors, including all admissible noise schedules.
* 2026-12-23 12:54:52 UTC. A noisy inactive coordinate has even or odd final flip parity. In each sector the edge contribution is a product over inactive coordinates. One-active-neighbor factors occur an even number of times and two-neighbor factors average over paths or one exceptional cycle. A centered-score bound retaining the final Z attenuation is essential at arbitrarily large depth.
* 2026-12-23 12:56:02 UTC. Correction during the non-Clifford extension: left and right crossing phases occur on different matching parities. They need not coincide. Couple their inactive histories by a cyclic shift for isolated active sites. For larger components use a signed partition deletion bound instead of assuming positivity of every sector. The numerical split at a=0.32 has room in both inequalities.
* 2026-12-23 12:58:11 UTC. Added the general-angle centered-score proof, valid for every rate in the specified uniform Pauli regime. Independent matrix-unit sums and Pauli transfer agree through six sites. Rational arithmetic verifies that the worst large-component deletion cost is below 0.864 of the available gap at the splitting point.

[Tool events](trace/events.jsonl) record selected web lookups, source edits and local verification with UTC times. Commands are relative to this directory. Personal paths were removed. Research notes are marked log. The trace is a selection and does not cover every action.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004238/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:58:22+08:00 to 2026-12-23T20:58:25+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
