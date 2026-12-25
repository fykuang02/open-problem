- 2026-12-24T05:50:59.4502576+08:00 Read the card and #3208 including the pinned proof, checked the three listed arXiv records and searched for dissipative gap closure in free chains. The earlier interacting Ising example is a fixed-size Floquet–Davies calculation. A first idea with one band and particle number would leave the isolated charge exactly constant. Instead take two dispersive bands with quartic splitting and an interband charge. Use independent continuum baths coupled through first differences. Test if the isolated stationary-phase exponent 1/4 changes to 1/2 at any fixed nonzero coupling.

- 2026-12-24T05:51:32.9549651+08:00 Derived a damped 2 by 2 propagator from the Lorentzian retarded kernel. Independent band reservoirs remove the cross-noise term at every temperature. The common imaginary shift cancels in the product. Added the simultaneous scaling variable eta/(g^4 t). Ran python -I -B -X utf8 check.py. A square drive gives D = 0.0771250992543 from Fourier coefficients, apparent D = 0.0771209155895 at k = 0.01 including transient amplitude error. The scaled density is 1.00001032928 at 200000 periods.

- 2026-12-24T06:08:32.7279723+08:00 Rechecked the order of limits after writing the proof. At fixed N the k=0 component is exactly conserved. The power law assumes the infinite chain first. The two leading coefficients require a visible initial coherence and the thermally occupied fields only cancel for the specified off-diagonal charge.

## Independent local rerun and source check

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005162/) was checked against the contribution index and the issue search on 2026-12-24. This is an expert-reviewed question with no supplied program. The scripts here are local checks.

- 2026-12-24T06:10:56+08:00 to 2026-12-24T06:10:57+08:00. Ran `python -I -B -X utf8 check.py`. Exit code 0. Compared [output.txt](output.txt) with the new output, ignoring line endings, the UTF-8 signature and trailing white space. They agree.

Environment used for the rerun was python 3.14.0, numpy 2.4.3, scipy 1.17.1, sympy 1.14.0, mpmath 1.3.0, numba 0.67.0, threadpoolctl 3.6.0. [Tool excerpts](trace/README.md).
