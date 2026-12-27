# PC-4148 verification record

Read the statement, the fluctuation studies and in particular the speed convention in Appendix B of the Lorentz-gas comparison. Checked project status and contribution snapshots and the all-state issue search. No earlier issue for this number was found. Searched for low-density tracer moment and high-dimensional Lorentz-gas fluctuation calculations.

I started with the single impact. Independent proposals for a second impact do not automatically describe a fixed Poisson environment. I counted the earlier swept volume, checked the condition for shadowing, and separately bounded the incidence angle on a return to the first sphere. The variance requires retaining the squared transverse-angle term even though the angle has zero mean. I checked the coefficient order before substituting the large-dimension asymptotic for the tube volume.

Running `python -I -B -X utf8 check.py` with SymPy gave the quadratic coefficients 4/3, -704/45 and -64/15 for the three scaled observables. See [output](check_output.txt). There is no supplied checking program. The expansion does not control a fixed-density remainder.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
