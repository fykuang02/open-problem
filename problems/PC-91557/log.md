# Research summary for PC-91557

31 December 2026, China Standard Time (UTC+8). This is a dated summary of Codex-assisted work. A complete session trajectory is not included.

17:47–17:49. Read the problem statement, proposal, linked sources and available same-problem submissions. Relevant links and dependencies are in the manuscript.

17:48–17:50. Compared the proposal's single-time trace test with a square of a difference of two exponentials. A negative term required a comparison of bond sensitivities at different heat times. Used the half-line resolvent convolution and then a Bessel integral to control that ratio. A Python and SciPy search for the three-time coefficients suggested times near 0.870 and 0.602. The final proof uses rounded rational parameters and independent interval checks.

17:52–17:53. Recorded the trace interior argument, endpoint derivative control and the numerical consequence. Checked the modified Bessel integral against DLMF 10.32.2.

17:57:14. Ran the local Python 3 check with assertions enabled. See [check.py](check.py) and [recorded output](check_output.txt). This check does not establish the full analytical proof.
