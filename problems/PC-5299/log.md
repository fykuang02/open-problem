# PC-5299 verification record

Read the official question, the two liquid studies and background on hopping diffusion and Markov coarse graining. The contribution and status snapshots and all-state search gave no earlier submission for this number. The search also returned unrelated issues for PC-90599.

I first compared positive real frequency diffusivities. This by itself would not control the observed crossover in time. I bounded the corrector on a complex sector, separated the external-flux residual from the basin-mass change, and used a deformed contour to get a relative time-domain estimate. A split site tests whether an exact shape claim could hold without fast equilibration. No molecular trajectory data were used.

Running `python -I -B -X utf8 check.py` with NumPy gave relaxation rates 2.227998 and 10.772 for the equal split at unit internal conductance. The largest sampled relative MSD error was 0.0105209 there and 0.00000813727 at conductance 10000. See [output](check_output.txt). There is no supplied checker.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
