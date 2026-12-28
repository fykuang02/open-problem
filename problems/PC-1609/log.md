# PC-1609 research record

28 December 2026 UTC. Selected technical milestones.

- 15:40–15:41. Read the question and the accepted summary of [Chen, #7503](https://github.com/OpenRSI-Foundation/physics-commons/issues/7503), including the distinction between exact dynamical moments and numerical tests of distinct eigenstate cycles.
- 15:43–15:47. Retrieved the [pinned earlier calculation](https://github.com/Schuture/physics-commons-solutions/blob/2e4a3440ec215ef3244ea28ac6d74884eef496a6/swarm/PC-001609/solution.md) and considered filters supported on the first few harmonics. Compared the [tensor matrix model for graph independence](https://arxiv.org/abs/1910.04343) with the local gate ensemble.
- 15:47–15:49. Developed the time averaging and graph contraction estimates for repeated labels. Checked the role of triangular projections in passing from Fourier tests to interval bins. Compared earlier full ETH and free probability results.
- 15:49–15:51. Used SymPy to check low harmonic constraints and evaluate three-replica cycle contractions. Checked exact rational values across multiple lengths and isolated the terminal transfer identity.
- 15:51–15:54. Reduced products of site translates by commuting disjoint letters and checked the separation criterion in time. Formulated the finite integer certificate for all path lengths. Ran the [checker](check.py) at 15:54 UTC. [Saved output](check_output.txt).
- 15:54–15:58. Documented the noncrossing closure proof and the separate weighted three-cycle computation. Checked the source comparison, the oriented gate-order criterion and the fixed-bin scope.

No official checker is supplied. The exact code certifies the transfer identities in Section 6 and checks the determinant weights. The large-dimension argument in Sections 2–5 is analytic.
