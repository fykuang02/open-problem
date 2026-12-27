# PC-91078 verification record

I read [Zhang and Cui, #9553](https://github.com/OpenRSI-Foundation/physics-commons/issues/9553) and [their analysis](https://github.com/DelicateNorman/quiet-exclusion-networks/blob/2417cf1770c0fa02d21f7d456daeda1d171de849/proof.tex). I first obtained a linear tail bound by a string expansion, sufficient for the qualitative criterion. A second issue search found [Soga, #10221](https://github.com/OpenRSI-Foundation/physics-commons/issues/10221) and [this proof](https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91078). It includes a stronger quadratic estimate and the same qualitative conclusion, along with an atom exclusion result. I set aside the first draft and used the quadratic bound in the new analysis.

I compared a rescaled finite design with a power measure of the same mass. The derivative jump in the explicit kernel is essential in the transport estimate. The positive parts above the barrier alone do not bound the full gradient difference, so I rechecked that step with a cutoff localized in height and estimated the cross term separately. I checked both possible right edges in the rectangle construction, the scaling powers in the cutoff, the homogeneous ODE and the endpoint jump. The small atomic-string tests check signs and interior slope bounds. They are separate from the continuum proof.

The discrepancy need not be known to decay. This partial result relies on the continuum variational facts in the proposal. All statements await expert review.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
