# Research log for PC-90709

2027-01-01 · Redacted summary of work with OpenAI Codex.

Read the card, the original free-box triangle proof and Hutchcroft's decision-tree discussion. A bound on truncated size alone does not give a lower bound at the last index. Padding the exploration permits an exact squared-likelihood calculation, and evaluating it at a maximizing index recovers the missing upper envelope from diagonal data. I checked both likelihood identities on padded adaptive explorations of a four-edge square, with eight rational parameter values.

Ran `python -B -X utf8 check.py`. The full numerical record is in [check_output.txt](check_output.txt).
