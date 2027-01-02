# PC-90543 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T13:33:54+08:00 · Read the catalogue and checked the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/3765) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T13:44:00+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Read Ma’s corrected deformation proof and checked how its tangent relates to the density commutator. A simple angular trial gave 5/2 for doubling. I searched numerically for a stronger radial multiplier and vector field, then established the 13/6 certificate by rational arithmetic. I derived mixed moment and energy matrices under a first-gap assumption and enumerated the low shells.

[Yue Ma #13047](https://github.com/OpenRSI-Foundation/physics-commons/issues/13047) gives one trial per momentum. I use that proof’s intermediate deformation bound as input, recover a static lower bound via the exact current, design a rational angular trial and derive a conditional Gaussian moment factorization that counts additional occupations even inside shared momentum sectors.

## Verification

- 2027-01-02T13:45:03+08:00 · Study file modification time.
- 2027-01-02T13:45:20+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Verifies the degree-four inequality by five rational evaluations and exact completion of squares, then checks the improvement threshold and occupation counts.

**Scope.** The doubled-momentum bound uses #13047 without an extra gap hypothesis. The counting theorem requires first-gap saturation. Lower spectral bounds, exact multiplicities and general multiple higher quanta remain open.

## Sources

[Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3765) · [Yue Ma #13047](https://github.com/OpenRSI-Foundation/physics-commons/issues/13047) · [Fixed deformation proof](https://github.com/yuema137/physics-commons-tasks/blob/2778effaecbf8b3e26ce19c5a43c98ffa219e720/results/pc-090543-three-body-gaps/triples.md) · [Brooks](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/secondorder-energy-expansion-of-bose-gases-with-threebody-interactions/E696FC797BE64E50E62534A4EADA691D)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
