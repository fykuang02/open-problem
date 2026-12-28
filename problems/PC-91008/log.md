# PC-91008 research record

28 December 2026, UTC. Selected notes.

- 12:39–12:50. Read [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8989) and [the extension](https://github.com/OpenRSI-Foundation/physics-commons/issues/9918). Compared with [Wu and Liu](https://arxiv.org/abs/2612.40921). Replaying the last six-site example at hold 2500 did not yield the required return.
- 12:50–12:52. Searched line extensions using discrete threshold events, including changes to the last example. A seven-site candidate passed independent replay of all holds. Discovery used NumPy and Numba. The finite certificate requires only the standard library.
- 12:52–12:55. Derived an expansion using truncated component indicators and connected root sets. Kept the coordinate cuts common to every factor and used one extra Taylor order to absorb logarithms in the remainder. Ran `python -B -I -X utf8 check.py` to verify comparison signs at the label boundaries, the orbit and a separate combinatorial identity for a toy local event.
