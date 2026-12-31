# Research record for PC-837

2026-12-31 22:42:48 (UTC+8). Redacted summary of this derivation and test, not a raw session transcript.

Checked #38 and the static slope and curvature reports #3683 and #14785. Ground degeneracies obstruct a direct smooth-curvature test, so kept the exact switch measure. Removed the high-frequency part by counting the nonzero double commutators and balanced the resulting bound with the seam error.

Ran `python -B -X utf8 check.py`; see [recorded output](check_output.txt). The script checks the local incidence count and the orientation and weight of a crossing atom.
