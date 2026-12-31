# Research record for PC-12852

2026-12-31 22:40:01 (UTC+8). Redacted summary of this derivation and test, not a raw session transcript.

Examined the first-variation and width bounds in #2833, and the scope of #4673. Retuning the first-variation estimate alone gave a smaller gain. Keeping the full one-site boost produced a scalar quadratic in reciprocal speed. Sampled the resulting inequality to pick a rational target, then switched to exact interval Bernstein certificates.

Ran `python -B -X utf8 check.py`; see [recorded output](check_output.txt). Checks all polynomial signs with rational arithmetic after using the cited width and slice lemmas.
