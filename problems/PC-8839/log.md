# Work log for PC-8839

- 2026-12-26. Read the problem, checked the official contributions and the all-state issue search, and compared the mass disorder in Dhar and Lebowitz with random pinning in the mathematical literature.
- A harmonic primitive alone left a residual of order beta in root mean square. This gave only a big-O area bound at frequencies of that same order. Direct division by all sums of four frequencies also lacked a volume-uniform bound.
- Instead, remove the diagonal in the harmonic primitive and use finite-time harmonic averaging twice, on the primitive and the odd residual. This needs qualitative nonresonance in infinite volume. Developed a mass variation argument and an algebraic independence test for the squares of localized eigenvectors. Adapted the one-dimensional ratio integral to changes of mass at fixed spectral parameter.
- Numerical targets are the commutator sign, the residual identity for the full generator, disappearance of the harmonic zero mode, and the trace formula for the linear Abel coefficient. No simulation is used to extrapolate to zero frequency.
- Ran `python -B -I check.py` with NumPy. Site counts 5, 8 and 21 gave slopes 1.9710888, 4.9661801 and 27.1568210. The five-site expansion canceled all 5 quadratic and 15 quartic resonant monomials. These are individual samples, with no disorder extrapolation.
