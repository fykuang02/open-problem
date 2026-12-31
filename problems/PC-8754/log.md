# PC-8754 · research summary · 2027-01-01

Feng-Yuan Kuang with OpenAI GPT-6 via Codex. This redacted summary is not a full session trajectory.

Read the previous anisotropic RSW construction and the missing symmetric-domain step. Re-expressed the component count with an auxiliary Ising spin. At the free-fermion weights this gives independent Ising copies with shared rim signs. I used a radial exchange to detect winding, and tested the resulting trace identity on a cylinder by direct enumeration. The lower bound uses critical Ising full-plane two-point and FK crossing inputs.

I use the isoradial Ising correlation and RSW theorems, and the finite spin comparison and quad reduction in #7803. Other interior Δ values are not covered.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2026-12-31 21:23:37 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
