# PC-14893 research record

2026-12-26. I checked [the question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014893/) against [Muratov and Simon](https://arxiv.org/pdf/2612.00414#page=2). The local estimate and the distinction between a lattice minimum and the unrestricted crystal problem are important. I checked [Muratov and Novaga](https://arxiv.org/pdf/2610.29732#page=4), including the Coulomb normalization. Their lattice theorem provides the optional stronger conclusion. No matching Commons submission appeared in the search available for this study.

I first compared the scale of one extra particle to the least positive excess of the trace of the pulled-back periods. Using a zero-mean kernel allows the extra particles to be averaged with zero interaction energy. The inequality for the trace would have the wrong scale below a compatible particle number. The argument therefore singles out positive increments.

I checked the local curvature independently by splitting the two cubic sectors and bounding the differentiated Gaussian sums with rational arithmetic. The [script](check.py) uses Machin's identity, alternating series and Taylor bounds, and a geometric tail. The [output](check_output.txt) also checks sample arithmetic thresholds. It does not run the global optimization proof of Muratov and Novaga. The new contribution is the incompatibility and energy comparison in Sections 1–2 of the [proof](README.md).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
