# Research log for PC-91647

2027-01-01 · Redacted summary of work with OpenAI Codex.

Read the proposal and the full proof in #16170. Its remote-return charge counts an entire shell index when only the overshoot matters. Counting these excesses gives a narrower return window. A Hölder bound on the whole window would still be costly, so I limited each shell test to one gap duration and counted its possible failures together. Finally I checked that geometric weights on square roots of prefix masses remove the depth factor in the entropy estimate. The finite tests include thresholds 1 through 15 and missing descendants down to depth seven.

Ran `python -B -X utf8 check.py`. The full numerical record is in [check_output.txt](check_output.txt).
