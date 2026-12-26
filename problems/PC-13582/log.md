# PC-13582 research record

The infinite pendulum diffusion construction has hyperbolic ingredients absent from this fixed-end chain. I chose six bonds because its frequency module has a single primitive resonant direction, suppressed at fourth order by parity. I compared the rotating-wave projection against Henrici and Kappeler and derived the sextic coefficient by the homological equation. The direct cosine product rule avoids a fitted resonant amplitude. The script evaluates the full list of contractions, the Hessian curvature and the constrained optimum.

An initial finite-order argument only controlled near-resonance trajectories. The global excursion bound follows from controlling every transverse action up to exponential time and using the whole continuous interval of longitudinal positions. Near-separatrix librations approach the constant but the proof does not interchange the infinite-period and zero-energy limits. The restrictions to pure quartic springs, fixed ends and five moving masses matter.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
