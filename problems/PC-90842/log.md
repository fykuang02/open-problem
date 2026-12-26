# PC-90842 research record

The free-mode second moment first gives a linear gap ceiling. Trying to improve it by bounding the full residual fails because its anticommutator weight is exactly one quarter. I kept the output frequency window and summed the residual weight over all input modes before estimating it. This allows sitewise normal ordering and the ordinary local semicircle law.

The critical sign is the thermal weight of the column of a matrix element. For a positive free frequency factor I moved it to the right, canceling the sea contraction. For a far negative sum I used a projected Laplace integral with the opposite sign in the exponential. I repeated the check for the adjoint, kept each dyadic partition fixed through the two limits, and used the exact disorder model with vanishing diagonal. The small-system test checks both signs and the non-real eigenvector convention. No identification of a free density at fixed nonzero coupling is inferred.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
