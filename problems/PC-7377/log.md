# Research log for PC-7377

2027-01-01 · Redacted summary of work with OpenAI Codex.

Read the card, both same-card solution records and Chen's macroscopic and outer estimates. The terminal law only gives an error of order little-o of the volume. To extract the next scale I first considered a jump-count martingale, then switched to the product of linear factors to avoid assuming a separate odometer limit. Testing a quartic exposed the one-step lattice defect. Subtracting the squared radius corrects it. The finite test uses 81 sites and 12 stopped event steps for two labels.

Ran `python -B -X utf8 check.py`. The full numerical record is in [check_output.txt](check_output.txt).
