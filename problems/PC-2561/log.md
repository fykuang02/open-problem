# Work log for PC-2561

- 2026-12-25T18:35+08:00 Reviewed the unpinned beta-FPUT problem and the exclusions from earlier batches. Targeted the oscillatory work term at zero static force.
- 2026-12-25T18:37+08:00 Consulted the forcing paper and looked for harmonic hydrodynamic results. Kept the equilibrium response order of limits separate from fixed-amplitude hydrodynamics.
- 2026-12-25T18:43+08:00 Checked Proposition 5.2 of the unpinned harmonic treatment and momentum parity in the velocity-flip literature. Reviewed the resolvent estimate for arbitrary sources to control the transient at every length.
- 2026-12-25T18:45+08:00 Ran `python -I -B check.py` with NumPy 2.4.3 and SciPy 1.17.1. Quartic Galerkin checks passed at degrees 3 and 5. Direct harmonic time integration and the resolvent calculation agreed at 16.13903542.
- 2026-12-25T18:47+08:00 Completed the analytic estimates for the thermodynamic limit and the finite observation window. Checked the force and time normalization and the dependence on positive flip and bath rates. The nonlinear remainder is uncontrolled as the volume grows.
