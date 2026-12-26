# Work log · PC-2050

- Checked the problem page, accepted list and issue search. Read the edge motivation, the translation pairing and the competing strong-coupling pictures. I focused on what the exact degeneracy alone can diagnose.
- Mapped the interaction on a ring before dropping the Jordan–Wigner boundary sign. The mixed spin sectors give a positive ground pair. Applying positivity a second time in the transverse basis decides which sector wins with the opposite boundary condition.
- A trial calculation at $N=6$ gave a small nonzero diagonal dimer amplitude. The global spin interchange moves between sectors when $N/2$ is odd, so setting that amplitude to zero for all sizes would be incorrect. I separated the two congruence classes and used a time filter for the two noncommuting compressed observables.
- Ran `python -B -I -X utf8 check.py`. The direct Clifford and spin constructions agreed for both twists. With unit shortest-range coupling, at 18 spins the gap was 0.9234552 and the two amplitudes had magnitudes 0.8285808 and 0.0042785. See [output](check_output.txt). No fit is used in the analytic tests.
