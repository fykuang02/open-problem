# Research record for PC-5594

28 December 2026 UTC. Selected technical milestones.

- 15:40–15:41. Compared the case asked on the problem card with [Qian's five-level result](https://github.com/OpenRSI-Foundation/physics-commons/issues/6582), its reviewer notes and background on Floquet-Lindblad expansions.
- 15:41–15:42. Tested qubit Bloch matrix projections in Python using NumPy and SymPy. Checked the fourth-order projected double commutator for elliptic and circular jumps and identified a sign change with the drive axis.
- 15:42–15:44. Developed a separate rational series test by solving the periodic equation for the micromotion matrix directly. Corrected a test that had wrongly required the nonzero second-order average to vanish. Interpolated the degree-six coefficient at the transition.
- 15:44–15:45. Ran the standard-library certificate, checking 27 fourth-order cases and the nine interpolation points. [Saved output](check_output.txt).
- 15:45–15:47. Recorded the gauge, the general cubic-order obstruction in dimension two and the distinction between ordinary and complete positivity. No official checking program is available.

This records methods and checks. The exact coefficient identity at equality uses the linked finite certificate.
