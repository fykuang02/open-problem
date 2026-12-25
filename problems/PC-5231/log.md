# PC-5231 research log

- 2026-12-24 10:44:12 UTC  Read the problem page and the prior-submission search from the public catalogues and GitHub. No matching earlier solution found. I will shift the droplet energy to zero and use the number of interfaces for diagonal dominance. A small fixed-order shift of a droplet costs order L hops. I need a uniform separation proof and a lower bound that does not drop the reverse process.

- 2026-12-24 10:47:09 UTC  A direct Gershgorin separation would require V>3. Closed virtual paths of length less than N have zero net winding, so replace the short returns by those of a Hermitian reference with both hops sqrt(pq). Its one-droplet ground root is below the two-cluster Gershgorin edge V-2 for V>2-pq by a two-dimensional trial. The imaginary part of the reference Schur complement controls all possible complex roots to the left of this edge.

- 2026-12-24 10:48:14 UTC  A center-of-mass congruence handles odd shifts. For even nonzero shifts the first density harmonic gives a lower bound 2 cot(pi/L) on the hop count. The scalar reference factor has real part at least one. Comparing momenta 0 and pi then keeps the positive odd-shift contribution. Ran python -I -B -X utf8 check.py for N=3 and 5. At V=1.9, gamma=0.4 the N=5 width and gap were 0.06358018 and 0.83293430. A finite N need not yet have L eigenvalues to the left of the auxiliary cut.

## Independent check

At 2026-12-24T18:42:03+08:00 the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-005231/), contribution index and GitHub searches were checked. The search returned 1 issue hits, including any unrelated matches. The catalogue listed 0 prior solutions for this question.

From 2026-12-24T19:00:42+08:00 to 2026-12-24T19:00:43+08:00 ran python -I -B -X utf8 check.py in the problem directory. Exit code zero. The [output](output.txt) matched after normalizing line endings and trailing whitespace. This is a local test for an expert-reviewed problem. [Tool records](trace/README.md).
