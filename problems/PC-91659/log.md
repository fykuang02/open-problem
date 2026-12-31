# PC-91659 · research summary · 2027-01-01

Feng-Yuan Kuang with OpenAI GPT-6 via Codex. This redacted summary is not a full trajectory.

Read Li and Shi’s Proposition 0.6, the wall comparison in Section 6 and the open transition constant in Remark 6.3. Replaced the Gaussian wall comparison by conditional walk excursions. A uniform two-site test on residue classes works in boxes with at most order N^(1/4) sites. Normalized the occupation weights by the periodic core fraction and checked the capacity convention against the random-walk Green asymptotic. The exact program checks a killed-walk example and scalar optimization.

I added a derivation of the known coverage lower bound (0.12) of Li and Shi using their tilt, with a single tilted cloud and a Hölder comparison. The finite check tests the tilted mean and the resolvent equation. It does not resolve the fixed-shift window formula (6.11).

## Local reproduction

The command `python -B -X utf8 check.py` was run in this directory. The repeat run at 2026-12-31 21:26:45 UTC matched the [recorded output](check_output.txt). This checks the selected examples or inequalities only.
