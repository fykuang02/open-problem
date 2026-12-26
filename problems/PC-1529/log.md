# PC-1529 · Local research and checks

Read the original definition and Question 7.1 in Krishnan and Ray. Their separate question about a positive density of redrawn weights involves many defect components and is not used here.

Following the path edge by edge would condition strongly on the disorder. The useful replacement is to condition off an entire star and count changed labels by near ties. Forcing a competition with a monomer on that star has probability proportional to the same offset difference, even if it is tiny. This gives a summable budget because the origin constraint creates exactly one other endpoint. Bad local environments are handled by a union bound over paths before seeing the optima.

The enumeration is independent of the cached deletion recursion. Offset checks include the sign of the deletion cost and feasibility under both origin constraints. The exponential-law example isolates the small-offset scaling rather than estimating path tails. The first argument gives a uniform first moment and finiteness in every joint limit, with no estimate on the useful size of the constant.

A second pass strengthened the radius bound. The weight in the star comparison must be independent of all the star variables. Using the original distance directly could violate this condition. Erasing a two-step neighborhood solves this at bounded cost, giving an exponential radius bound after absorption and annealed localization by shell deletion. A separate review checked the independence, the first-crossing sum, and the argument for disconnected graphs. The grid test stresses the two deterministic inequalities, independently of how the matching produces a cost field. It cannot test the tail estimate.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
