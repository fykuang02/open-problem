# Research log for PC-4889

- 2026-12-24 11:58:18 UTC  Read the problem, references and public contribution search. No earlier matching submission found. Integrating the dipolar potential along the long axis gives a negative interaction between suitably separated parallel copies. For quantum states the main obstacle is the positive short-distance singularity. Test a transverse localization argument controlling the cost by the measured width and longitudinal pair count.

- 2026-12-24 11:59:03 UTC  The angular factors are 2-3u and u(2-u), with u=(x²+3y²)/(2r²). Smearing a Coulomb potential and taking negative transverse second derivatives produces a bounded positive-definite minorant. The longitudinal integral of the dipole term is (z²-x²)/(x²+z²)². A dyadic choice of the cutoff shell controls the marginal logarithm in the localization error.

- 2026-12-24 12:00:10 UTC  The sign check and independent longitudinal quadrature passed. For near-annulus pairs both radii must be comparable to the chosen shell to incur the logarithm. With this split, summability of projected pair counts gives a subsequence of radii where the localization error is smaller than the two-copy energy gain. The statement explicitly retains the measurable row hypotheses.

## Independent check

At 2026-12-24T19:55:22+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-004889/), contribution index and GitHub searches were checked. The search returned 2 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T20:15:43+08:00 to 2026-12-24T20:15:45+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).
