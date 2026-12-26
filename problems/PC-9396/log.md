# PC-9396 work record

Compared the axis reported from spin resonance with the stacking direction selected by an earlier electronic estimate. Chose the diagonal as a test axis and separated the bond-scale ratio from a Cartesian transport ratio. Tested a row-noise model first by the exchange current norm, then by the resolvent variational principle to avoid a formal large-noise elimination. Checked explicitly why the diagonal kernel cannot inflate the trial cost. The calculation uses dimensionless exchange units. No attempt was made to fit unmeasured dephasing amplitudes or explain the absence of low-temperature magnetic order using an infinite-temperature measure.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
