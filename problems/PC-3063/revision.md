# PC-3063 revision record

The [review on #5547](https://github.com/OpenRSI-Foundation/physics-commons/issues/5547#issuecomment-8006840504) supplied both objections and suggested the direct first return and the later marker guard. I adopted those corrections and fixed every selector weight to zero in the Hamiltonian under test. The [original text](https://github.com/fykuang02/PC-3063/blob/c1e0ff95fa9f13f7f75aab1c1c5e2702b4b7e33e/README.md) and original research traces concern v1. This revision was prepared with OpenAI Codex and Python.

## Left boundary

A literal leftward deposit at site 1 would leave the chain. Leaving an intermediate return-control vertex at that site would instead give two predecessors. The [new test](boundary_check.py) reproduces this second failure at length four, including the predecessor at site 2 outside the intended history. It also checks a second negative control. Even with the direct turn, checking only marker bit 1 on subsequent turns makes the first outgoing vertex reachable in reverse by two rules. The second bit removes this extra edge.

The turn consumes one step as before. In the corrected construction a full sweep still has twice as many steps as tape sites. The first turn also executes the sign-controlled report if the machine just halted.

## Selector weights

For the tested Hamiltonian, every selector has coefficient zero. At length four on the stationary example the two sign selectors sum to a diagonal with seven ones and twenty-two zeros on the path. Its first two diagonal entries differ, so it even fails to commute with path adjacency. Keeping the selectors as independently tunable members of the term family suffices for the sector argument.

## Reproduction

On 24 December 2026 at 05:19 UTC+08 the following commands were run in the corresponding file directories with Python 3.14.0.

- `python -B -I -X utf8 check.py` reproduced the [original output](output.txt). This checks the rational gate and dephasing identities but does not check the full boundary dynamics.
- `python -B -I -X utf8 boundary_check.py` generated [these results](boundary_output.txt) using only the standard library. The 576 small transition tables vary a running state's moves at the delimiter and two binary symbols. Each was tested on one input per length from 2 through 5 and for both signs. There were 4,608 paths and 112,748 vertex visits. Each incoming edge test permits candidate controls, overwritten symbols and pre-turn bits that need never have occurred on the forward orbit. The test also compares every completed sweep to direct machine evolution.

These are finite checks of the revised rules. They do not establish a statement about the halting problem by finite sampling. The general reverse-image and large-size arguments are in the [revised proof](README.md).
