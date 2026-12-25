# Research log for PC-10205

- 2026-12-24 11:58:20 UTC  Read the problem, references and public contribution search. No earlier matching submission found. Compare the translation-invariant bilinear level-one charge with the physical current. The nondecaying tail spoils its norm as a charge density. Check the local commutator equations and the small-kappa force variance to quantify the time scale on which ballistic transport must persist.

- 2026-12-24 12:03:27 UTC  The three-spin coefficient at sites 0,r,r+s is f(r+s)[b(r)+b(s)]+f(r)[b(r+s)-b(s)]. Requiring it to vanish at r=1 fixes the whole kernel from b(1). A smooth cutoff at R of the resulting coth kernel gives squared force norm O(kappa²/R) per site, extending the current plateau lower bound to the scale kappa^-2 and giving a uniform Abel conductivity bound.

- 2026-12-24 12:04:08 UTC  A six-site open calculation verifies the single-spin end correction, all three-spin coefficients and the normalized force variance. An exponential regulator now gives a simpler proof than the piecewise-linear cutoff and an explicit fixed-kappa Abel bound by taking R proportional to inverse frequency. Retain a range test of each regulator for comparison.

- 2026-12-24 12:04:21 UTC  The initial pure exponential regulator has a fixed-range cost O(R^-2) that does not give the uniform joint limit. Flattened it to one out to distance 1/kappa before starting the exponential tail. The strip of Fourier coefficients then has a clean uniform estimate and unchanged fixed-kappa long-range asymptotics.

## Independent check

At 2026-12-24T19:56:03+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-010205/), contribution index and GitHub searches were checked. The search returned 0 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T20:15:42+08:00 to 2026-12-24T20:15:42+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).
