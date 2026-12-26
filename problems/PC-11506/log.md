# PC-11506 research record

2026-12-26. Read the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011506/) and checked the initial conditions, clock and activity-band discussion in [Dickman, Rolla and Sidoravicius](https://arxiv.org/pdf/0910.2725#page=10). The original work reports the revival and band motion. No same-question contribution was identified in the issue search.

The new tests retain dead runs, condition once at a later time, and replace exact alternation by independent disordered blocks with fixed mass. These test three different explanations for the rise. The first-mode propagation estimate uses a per-run statistic to keep the four correlated time increments together. The update counters check the exact activity balance and an unconditioned drift identity.

Ran the [single-thread experiment](check.py) and retained the [output](check_output.txt). Paired contrasts show a fixed-group rise for alternating and balanced starts. Finite grids and population selection both limit interpretation. The estimates do not establish a singularity or predict an asymptotic peak time.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
