# Research record for PC-90865

Read the revised cubic identity of #8026 and the packet estimates of #13051. The direct density norm estimate loses a power of volume. A shifted packet preserves rank one and permits the centered-cell cancellation at the two-derivative endpoint. The even and contiguous Slater occupations isolate the effect of narrow shells under weaker regularity.

Executed `python -I -B check.py`. The check enumerates the two Slater probes on finite grids and compares the contracted Gaussian lattice sum to a closed Gaussian integral. These are numerical checks of identities, independent of the limiting argument.

~~~text
N 64 Slater modes 32 contracted coefficient 0.0005527437
N 128 Slater modes 60 contracted coefficient 0.0004489795
N 256 Slater modes 124 contracted coefficient 0.0005527437
~~~

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2027-01-01 01:31:11 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
