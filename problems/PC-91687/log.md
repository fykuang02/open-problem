# PC-91687 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T07:27:05+08:00 · Read the catalogue and checked the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/15746) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T07:38:36+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I checked the hardness preprint and Qian’s cutoff. A direct Euclidean norm on transverse fields did not exploit the soft and hard modes. I expanded the rotated exchange, retained conditional flips as a separate term and used their adjacent output occupancy in the repulsion estimate. This gave a one-body least squares test with a rational minimizer. I compared the cubic residual on scaled inputs and checked the orientation and shift against full spin matrices.

[Qingyun Qian, #18685](https://github.com/OpenRSI-Foundation/physics-commons/issues/18685) gives a sector cutoff under transverse norm O(n^(−2−η)). I retain Qian’s repulsive-sector estimate and introduce a rational local rotation, then use the repulsion to bound conditional flips and pair creation in sector energy norms. The new criterion includes the old one at u=0 and also handles much larger noncollinear defects.

## Verification

- 2027-01-02T07:32:46+08:00 · Study file modification time.
- 2027-01-02T07:41:46+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy constructs chains through eight spins and tests the saturation matrix, one-flip remainder, relative block estimates on the chosen examples and the tail energy identity. The two-defect test extends to 128 sites using the linear system only.

**Scope.** The unrestricted cap-four QMA question is open. The algorithm still requires a small total longitudinal deficit and does not enlarge the softest transverse scale.

## Sources

[Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15746) · [Qian, fixed sector proof](https://github.com/QingyunQian/OpenProblemHunter/blob/e804bf494e7805475d0df795b5d99aaa188cfbe8/problems/quantum-information/PC-091687-saturation-sector-truncation/submission/solution.md) · [Peng and Wu, uniform Heisenberg chains](https://zenodo.org/records/25697128)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
