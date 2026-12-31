# Research log for PC-7381

2027-01-01 · Redacted summary of work with OpenAI Codex.

Read the card and Titov's proofs of the schedule test and matched potentials, and compared the stationary and coverage results. An absolute continuum approximation lost control in the last lattice layer. Stopping the walk in a thin annulus and bounding its lifetime by a quadratic barrier resolves that loss. The lower bound after source averaging needs a common event, so I used the simultaneous clipped tests. Checked radii 8, 16 and 24 numerically with both central and displaced sources.

Ran `python -B -X utf8 check.py`. The full numerical record is in [check_output.txt](check_output.txt).
