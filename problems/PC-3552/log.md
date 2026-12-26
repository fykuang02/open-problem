# PC-3552 research record

I checked Chatterjee's two perturbations, the single-bond threshold mechanism and Pei's normal-coordinate proof of link limits. The comparison here requires only the gradient identity and the tail of a one-variable Gaussian sign. The factor from differentiating a Hermite polynomial is important. It makes the test coordinate a multiplicity-biased sample, so the high-order part of all support entries is controlled without a spatial summation cost. I separately handled the possible loss of a support point after differentiation. The numerical check uses a square with independent normal bonds. The score and one bond are projected independently via the layer-cake formula for the minimum and the directly satisfied signs. These tests do not address positivity of the limiting defect.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
