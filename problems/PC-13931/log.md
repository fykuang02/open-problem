# PC-13931 research record

Read the current kernels and decay arguments of McRoberts and Moessner, the classical soliton work and the multi-stage crossover discussion of McCarthy et al. The screening, noise and comparable-size terms can be distinguished by rescaling the slope rather than the autocorrelator. I tested the proposed per-event interpretation against bounded event losses. To avoid relying on independent exponential modes I replaced diagonal killing by a general reversible collision operator. The second derivative of the Laplace transform makes inversion absolutely integrable. Numerical tests check both an effective kernel and noncommuting finite matrices.

This analysis is conditional on a kinetic model. It does not extend the microscopic early-time spin-wave result in PC-13930 to an established microscopic late-time law. The physical width range, conditional encounter flux and temperature powers remain unknown.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
