# PC-91019 research record

I compared the hidden-chain question with [#9134](https://github.com/OpenRSI-Foundation/physics-commons/issues/9134), in particular the truncation and energy estimates in its Sections 3–10. I checked the cap at the balanced budget split, integrated the Gaussian envelope and tested the two-direction curvature normalization for asymmetric fluxes. The numerical quadratures are diagnostics. The estimates in the manuscript are uniform over finite state spaces.

I checked the problem statement, the project status and accepted contributions, and searched open and closed GitHub issues by problem number. This record summarizes the research and verification. The manuscript awaits expert review.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
