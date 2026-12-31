# PC-8755 · research summary · 2027-01-01

Feng-Yuan Kuang with OpenAI GPT-6 via Codex. This redacted summary is not a full session trajectory.

Read the subsequential harmonic decomposition and the flower and maximum-principle estimates. Comparing a deterministic exterior observation with a finer flower exploration led to two opposite bounds on prediction error. I checked harmonic sweeping and stopped Green potentials on concentric disks. The calculation does not test lattice convergence.

I use the flower estimates of Avérous et al. and #10678. The interior level is fixed during mesh refinement. I have not excluded a random harmonic remainder for centering by the unconditional mean at c>√2.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2026-12-31 21:26:44 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
