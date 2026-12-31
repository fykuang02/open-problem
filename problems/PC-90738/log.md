# Research record for PC-90738

2026-12-31 22:40:45 (UTC+8). Redacted summary of this derivation and test, not a raw session transcript.

Compared the models in #5735, #6363 and #13461. Used the uniform comparison at the vacuum and finite t. Expanding the integrated density near both minima avoids nonuniformity of the log kernel. Differentiating the many-body remainder directly would be invalid, so used secants instead.

Ran `python -B -X utf8 check.py`; see [recorded output](check_output.txt). The check verifies angular, Jacobian and factorial coefficients only.
