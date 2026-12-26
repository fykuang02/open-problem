# PC-14055 research record

Read the problem and the related spin-correlation and reflection-positivity literature linked in the manuscript. A single equal-time uncertainty estimate with a slowly varying spin charge would only give logarithmic suppression. The useful change was to build a time-dependent field and use a uniform quadratic energy bound at each instant. Checked that the time-reversed reflection reverses the internal field and that arbitrary crossing fields cost a nonnegative surplus in the singular-vector basis. Chose the bond-centered harmonic extension so the temporal term is exactly a bond source. Integrated the quadratic action on both sides of the insertion and bounded the fourth powers uniformly. The finite calculation checks the bond norm and field energy by direct matrix operations and the quadratic coefficient by quadrature. It does not check an exponent by fitting a short chain. The matching lower bound remains open.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
