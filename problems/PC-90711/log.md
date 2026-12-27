# PC-90711 research record

I used the regular equilibrium dynamics and the Palm specification from the proposal. I replaced the discontinuous weighted current by a conditional average over smooth contact components. I checked the contact and trace terms separately, including differentiation of the tag. The toy quadrature checks algebra only. No large-time exponent is inferred from simulated collisions.

I checked the problem statement, the project status and accepted contributions, and searched open and closed GitHub issues by problem number. This record summarizes the research and verification. The manuscript awaits expert review.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
