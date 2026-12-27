# PC-5213 verification record

Compared the question with pp. 5 and 12 of the saturation paper and the high-density simulations in the Lille thesis. Checked project status and contribution snapshots and the all-state issue search. No same-number submission was found. The existing coexistence criterion leaves this Strauss case undecided.

I tried treating full cells as independent. That fails when an adjacent exterior deficit still depends on point positions. I kept all such terms in the single-cell estimate and used a two-copy exchange with a buffer. Rechecked the distinction between a cell with K points and one with K+1. Extended the count cutoff to the ceiling for nonintegral K.

Running `python -I -B -X utf8 check.py` gave 0.0020067192 for the example and preserved the joint deficit in all 20 trials while changing individual totals in all 20. See [output](check_output.txt). This is a local test and no official checker is supplied.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
