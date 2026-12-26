# PC-15451 research record

Started with the square-lattice binary synchronization bound and the Nishimori identity for two temperatures. Independent erasures count two identical parities reached around a cycle as separate opportunities. Conditioning on two exactly observed plaquette edges permits a stronger replacement of the last two readings. Randomizing the first pair makes the correction depend only on the number of failing two-edge masks.

A comparison on unrestricted four-terminal partitions failed on alternating blocks. Planarity excludes exactly this state in the square lattice. The remaining 30 marked states reduce to five polynomials. Tested the closest inequality at fixed comparison density 0.499999. The trial squared reliability 0.50355 failed, so the final choice is 0.50354. Verified it with exact rational arithmetic and checked the repeated-channel gain separately by summing the four possible observations at several biased priors.

No infinite-volume inference interchange is needed. All replacements take place in finite boxes, with an ordinary full-lattice percolation bound only at the last step. The result excludes order at every temperature over a larger disorder range than the individual-edge test. It leaves equality versus strict inequality of the two thresholds undetermined.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
