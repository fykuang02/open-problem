# Work log · PC-1393

Times are UTC+8, 25 December 2026. Public work log.

- 16:53. Read the live founding entry and searched the issue tracker. No prior result for this number was identified.
- 16:54–16:55. Read the spin-chain transport reference and the two-flavour Hubbard comparison. Neither fixes a full charge-state preparation at nonzero defect density for N >= 3. Choose a homogeneous independent charge mixture and specify the bias inside the doublon sector.
- 16:56. Target the initial transferred polarization in an expansion uniform in U times time. A Taylor expansion of the full Hamiltonian at zero time alone cannot resolve the separation between virtual and resonant hops.

- 16:58. Separated charge channels by the energy change U(m-n+1). Checked the cited papers and searched for SU(N) doublon and hole transfer. To control the clean background beyond second order use independent bond variables and the first hop on each of the two transition amplitudes. Plan a finite-chain test retaining triples as intermediate states.

- 16:59. Ran python -B -I check.py. All 20 occupancy enumerations and the four-site checks passed. Added a separate first-root bisection. For N=3, x=0.01 the leading root is 2.442351468. Proved monotonicity of the normalized leading contrast on the first lobe.
- 17:05. Following an independent scope check, compared equal-bias transfer with equal-initial-polarization transfer. The two have different leading signs for small scaled times at N=3. Added the analytic N=4 threshold and checked N=3 through 9 numerically.
