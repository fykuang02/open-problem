# PC-1840 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T12:31:40+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001840/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T12:42:15+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I checked the AFMC dispersion and earlier lattice-cutoff analysis, separated midpoint-cell errors from the folded faces, and compared sectors with equal free shift and equal parity. I tested the asymptotic coefficients with numerical sums over the full zone and checked the removal matrix elements using the rank-one normalization.

[Xiao Huang #6509](https://github.com/OpenRSI-Foundation/physics-commons/issues/6509) describes a simulation-shard audit. Building on the lattice tuning in Jensen et al. and the cutoff issues discussed by Werner and Castin, I compute a second-order face-folding term after the common first-order shift cancels. It yields an analytic few-body target at the same measured momentum.

## Verification

- 2027-01-02T12:38:40+08:00 · Study file modification time.
- 2027-01-02T12:42:59+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy groups all zone momenta in each of two pair sectors and solves their finite-volume secular equations on five grids up to 193³. It compares both the scaled pole splitting and the logarithmic thermal-weight ratio with analytic predictions.

**Scope.** Only two specified removal contributions at N=2, fixed physical box and temperature. They can be Boltzmann suppressed. The many-body continuation, growth in N and normal-state pseudogap remain open.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-001840/) · [Jensen et al.](https://arxiv.org/pdf/2408.16676) · [Werner and Castin](https://arxiv.org/pdf/1204.3204) · [#6509](https://github.com/OpenRSI-Foundation/physics-commons/issues/6509)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
