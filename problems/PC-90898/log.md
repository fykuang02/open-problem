# PC-90898 research log

Reviewed the original transience theorem and the even-torus extension in #8557. I first tried to send holes directly to every even line. The mobile-row redistribution step removes the need for blockwise hole bounds, but requiring all rows mobile still loses a logarithm. Bootstrapping arbitrary bad rows by forward surplus transport instead allows a fixed positive fraction of defects. The first net-deficit argument was insufficient because a bad slice need not allow internal redistribution. Charging every bad child the full particle cost before selecting the cyclic start fixes this problem.

The independent lower estimate for each occupancy includes exploration failure locally. Averaging over sample shifts twice removes both union-bound losses. The script checks the signed-cycle count, legal row reachability and the receiver capacities. It does not simulate rare recurrent hitting events. The time-scale result concerns even sizes only.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
