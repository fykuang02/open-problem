# PC-13626 · research summary · 2027-01-01

Feng-Yuan Kuang with OpenAI GPT-6 via Codex. This redacted summary is not a full session trajectory.

Read the accepted solution and the source of Pei version 5. The limiting case in its geodesic calculation is three colors. I tested keeping the leaf size large but shrinking the splitting gap. I then replaced short return estimates by interleaved walk counts and optimized a higher power of the Fourier remainder. A floating-point parameter scan was followed by exact rational verification of the three new pairs.

The argument relies on Pei’s unrefereed version 5, including its field bound, trial and onset arguments. I do not prove a uniform result below dimension 24.

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2026-12-31 21:23:37 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.

## Review follow-up · 2027-01-02

[Review by Xiao Huang, #20018](https://github.com/OpenRSI-Foundation/physics-commons/issues/20018). The repeated-contact argument in the three-color case now uses the lattice-degree bound explicitly, proves the scalar inequalities and separates zero and one contact. The dependency on Pei’s unrefereed version 5 remains.

Prepared with GPT-6 via Codex. The original fixed version remains accessible. This note records a revision and does not replace the original research history.
