# PC-5492 research log

2026-12-26. Read the source on scale-time renormalization and the proof linked by #8848. To test a different mechanism I used overlapping refinable stencils and retained the intermediate child state in the kernel. I checked the entire covariance recursion at rational precision and used temporal independence to handle finite-range spatial dependence. The universality statement is weak convergence with a variance normalization.

A second reading replaced a pointwise slice estimate by the fourth moment after coloring. The problem page, project contribution index and all-state issue search were checked by number. The article search was targeted. This record summarizes the study and is not a full session export. The computational check uses `python -I -B check.py` from the study directory. Complete numerical output is in [check_output.txt](check_output.txt).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
