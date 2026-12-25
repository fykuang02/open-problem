# PC-90675 · Research record, 23 December 2026 UTC

* 2026-12-23 12:26:09 UTC. Read #5286 and the annealed purity recursion. A gate viewed as a polynomial admits an exact identity-gate evaluation by reweighting Haar. Tilting away from identity creates a negative two-step term, whose mass loss competes with spatial diffusion. Consider a tube of width order sqrt(n) and strength H/n.
* 2026-12-23 12:26:09 UTC. Factoring the Laurent generating function into two geometric series proves positivity of the fundamental solution despite the negative memory. For coarse block sums the half-moment cost of changing measure tends to one. This avoids assigning independent random weights to directed paths.
* 2026-12-23 12:27:14 UTC. Verified the positive kernel and forcing identity exactly for three dimensions. Used columnwise Gaussian bounds on the same positive majorant to justify taking a minimum for near and far blocks. The result gives milestone 2 and an exponential lower-deviation bound, without a variance claim.
* 2026-12-23 12:41:55 UTC. Tracked the local dimension explicitly. The span of the cut swap orbit is right-translation invariant and has real dimension at most q^8. Its reproducing kernel has second moment at most q^8. Taking b=H/n and the tilt d=alpha^2 H/n permits n=N0 q^8, yielding a lower bound of order q^-8 for the speed gap.
* 2026-12-23 12:42:33 UTC. Set the universal block parameters H=32, R=12 and N0=2^40. Rational inequalities check the cost and both spatial tail constants. No numerical input is required for the bound.

[Tool events](trace/events.jsonl) record selected web lookups, source edits and local verification with UTC times. Commands are relative to this directory. Personal paths were removed. Research notes are marked log. The trace is a selection and does not cover every action.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090675/) was checked against the contribution index and the issue search on 2026-12-23. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-23T20:48:00+08:00 to 2026-12-23T20:48:00+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0. [Tool excerpts](trace/README.md).
