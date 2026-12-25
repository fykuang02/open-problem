2026-12-24T11:58:28.8749536Z Examined the bilocal momentum examples in the harmonic chain source. The Fourier symbol of a cubic difference potential is a symmetric Laurent polynomial after removing three stretch factors. Test whether its restriction to one zero momentum accounts for all nonlocal residues of the generator.
2026-12-24T12:07:15.2589566Z On xyz=1 the generator coefficients simplify to 2P/U for ppp and (1+x)P/U for p rr, with U=(x-1)(y-1)(z-1). Remove P(1,1,1) by the nearest-neighbour cubic. The remaining residue at x=1 is the multiplier of an even quadratic charge times momentum. Subtracting one ordered bilocal leaves a Laurent polynomial in canonical q,p.
2026-12-24T12:08:23.4288266Z The first symbolic test failed from a reversed sign in the test denominator, using 1-1/w instead of 1/w-1. After correcting it, all Laurent and reconstruction checks passed. The bilocal expression differentiates to a local current formula that avoids assigning any value to the prefix pole on a finite periodic ring.
2026-12-24T12:11:08.9029502Z The local command python -I -B -X utf8 check.py passed for every tested pattern. The three-bond multiplier is -24-6(w+1/w).

## Independent check

At 2026-12-24T19:54:59+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-009491/), contribution index and GitHub searches were checked. The search returned 0 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T20:15:50+08:00 to 2026-12-24T20:15:52+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).
