# Research summary

Compared the graph exhaustion in #15515 with the graph obtained by eliminating the four-defect variables. Enumerated all run types. The check collects conductances from the original additions for small gaps and compares them with each retained edge and the predicted boundary weight, including the two-face corner.

Reproduction command in this directory is `python check.py`. See [recorded output](check_output.txt) for the numerical results. The calculation is a consistency check. The argument is in [the note](README.md).
