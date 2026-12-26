# PC-10562 research record

Examined the continuum charge discussion, low-temperature trajectory plots and cutoff warnings of the source. Tested whether fixed momentum actually forces spatial concentration. A modulated latitude allows all of momentum, energy, deficit and transverse totals to be matched. Then used the exact quartic current, a one-sided interpolation bound and a finite iteration over tail cuts. The step from a small tail to a bound one cut to its left is crucial for packets with a sharp edge. Checked the sign of the moving-frame term and the extension constant. The result has no finite-temperature extrapolation. The numerical example is a test profile, not a claimed observed trajectory.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
