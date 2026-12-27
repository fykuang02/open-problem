# PC-12910 verification record

Read the official page, the rate conditions after Theorem 1.7 of Chatterjee and Dey, and related continuum and greedy-path literature. Checked current contribution and status snapshots and the all-state issue search. The search hit for PC-4265 was unrelated. No same-number issue was found.

A single shortcut across a large box tests the integral of L but does not address the logarithmic gap. I used repeated smaller shortcuts with a transverse search radius set by the quadratic Euclidean detour cost. I checked the additive error separately for short distances and carried a uniform intercept to the next shell. For the other direction I assigned each fast edge to only one endpoint to obtain independent vertex weights. The integrated list bound breaks down in dimension one, where the interval strong law works directly.

Running `python -I -B -X utf8 check.py` gave a detour allowance of 39/8192 of the edge scale and success probabilities 0.00891206, 0.00779180 and 0.00754874 for the finite horizontal examples. See [output](check_output.txt). No supplied checker. The unresolved range of logarithmic exponents is stated in the note.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
