# PC-3549 research log

2026-12-28 UTC. Selected technical record.

- 13:34–13:35. Read the problem card, accepted assessment and [Qian and Yu's proof](https://github.com/QingyunQian/OpenProblemHunter/blob/c33d3eaf06dee43afd0709ecd29bf20c1c5d58ae/problems/PC-003549-singlet-orbit-fixed-window/proof.md). Identified the larger invariant manifold in the relative-weight comparison.
- 13:39–13:43. Constructed a filtered singlet and a maximal-spin clock multiplet. Derived the nearest-neighbor coupled equations in the classical principal symbol. Used a bounded total penalty to isolate the eigenvalue. Searched for recent unstable spin-chain orbits, exact scars and thermodynamic Dicke-state scarring. Checked arXiv 2408.10301, 2508.04763, 2409.00258, 2611.29754, 2209.05527, 2212.12046 and 2604.13164.
- 13:44:24. Ran `python -B -I -X utf8 check.py` and saved stdout. Exact small-spin identities and numerical tests of the homoclinic integral and linear modes passed. Checked [the Melnikov criterion](https://www.fer.unizg.hr/_download/repository/Perko_L_-_Differential_Equations_and_Dynamical_Systems_%5B3ed%5D_%28570c%29_%5B34%5D.pdf#page=431).
- 13:44–13:46. Wrote the uniform product-chart continuation argument and the coherent overlap estimates. The integrated upper bound uses a phase mesh and costs a factor of order L. Recorded the dependence of the simplicity penalty on length and the distinction between density suppression and probability concentration.
- 13:53:47. Replayed the isolated Python check and compared normalized stdout byte for byte with the saved file. It matched.
