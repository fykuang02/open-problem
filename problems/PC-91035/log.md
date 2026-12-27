# PC-91035 research record

I checked the [river-gap proof](https://github.com/DelicateNorman/river-gap/blob/1e4fc432d880ecad4a66e9044949b78b42823a9b/proof.md) against the earlier coefficient question. The new argument uses exact optimality twice, first for random pooling and then for two signed shortcuts. I checked clipped squares, repeated use of a link after merging, and the last subunit band. The script enumerates rooted trees and tests the shortcut inequality on all minimizing trees in two small squares.

I checked the problem statement, the project status and accepted contributions, and searched open and closed GitHub issues by problem number. This record summarizes the research and verification. The manuscript awaits expert review.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
