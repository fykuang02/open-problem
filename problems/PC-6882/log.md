# PC-6882 · Local study and scope

I read the high-temperature preparation equations and the discussion of the initial impulse in [the original study, Appendix C](https://arxiv.org/pdf/1903.01421), the later numerical work [on a nonuniform time grid](https://arxiv.org/pdf/2504.12367) and [on rescaled coordinates](https://arxiv.org/pdf/2504.06849), and the [random-initialization analysis](https://arxiv.org/pdf/2608.20623). The last analysis assumes a structure of aging. It does not supply a finite-temperature response theorem. I have not established priority.

The subtraction formula alone could allow a finite limiting overlap with zero impulse response. Keeping the whole positive covariance of two histories bounds this cancellation by the scalar plateau criterion. The limit of the early contribution uses an upper limit at fixed cutoff first. Taking the cutoff to be a fixed fraction of the age would not give the inference about an impulse at zero. A separate test with rooted trees allows arbitrary time and clarifies which injected components can survive without a direct pulse.

The scripts check that a projected evolution has the causal factorization used by the proof. The direct update of the covariance includes the norm of the forcing and its cross terms. The comparison uses independent impulse and integrated forcing matrices. This time discretization approximates finite times only and is not a late-time extrapolation. The measured response at finite time cannot identify a transition. The inverse-temperature variable is the preparation parameter throughout. No zero-field preparation identity is assumed for a model with a random external field.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
