# PC-90630 research log, 23 December 2026, UTC+08

- 16:26:18. Selected after the program prior.py 90630 and catalog check. Issue 5028 posed this question. Issue 5307 concerns Gaussian ancilla counts and expressly leaves this question open. Read the four sources linked from the card and searched for degradable and symmetric states. Candidate class for equality includes arbitrary products of two-mode Gaussian states with at most one mixed symplectic mode per pair. Check the orientation of the simulation maps before assembling the proof.
- 16:27:35. Derived the crossed allocation entropy argument using conditional entropy and the maps from the larger side to the smaller side. The first test failed the symplectic identity because a prototype scaled the vacuum by 1/(1−t). Corrected to sqrt(1−(t/(1−t))²), after comparing the required covariance and commutator. Ran python -I -B check.py. All 125 exact checks passed, including singular blocks and negative determinants.
- 16:28:29. Wrote the conditional entropy proof, explicit channel including singular input blocks, unequal-split example and comparison. Checked the excess identity and finiteness when purifying systems are infinite dimensional. No claim for general full-rank mixed covariances.
- 16:50:32. A refreshed repository search revealed contemporaneous submission 5351. Read its attached proof. Its retained-port lower bound covers independent passive pairs even with opposing orientations when paired with separate purifier assignment. Added an explicit active two-mode squeezer family outside the direct passive splitter realization, a local covariance invariant and an exact test with opposite idlers. The general product proof and saturation identity are unchanged.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090630/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T16:57:56+08:00 to 2026-12-23T16:57:57+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0. [Tool excerpts](trace/README.md).
