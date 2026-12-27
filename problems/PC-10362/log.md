# PC-10362 research record

27 December 2026 UTC. Edited research notes, no full conversation attached.

- 19:09–19:11. Consulted [the question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010362/), Commons records and the problem-number GitHub issue search. No matching submission appeared.
- 19:17–19:19. Consulted [Lachièze-Rey](https://arxiv.org/pdf/2606.22940) and checked the scope of [Boursier and Leblé](https://arxiv.org/abs/2611.17174). Considered whether small-frequency control excludes radial atoms. It does not suffice in a general stationary process. Kept a distinction between infinite-volume and finite-system claims.
- 19:26–19:28. Checked Corollary 4.1 and searched for prior window-shape and randomly positioned lattice results, including [Kim and Torquato](https://arxiv.org/pdf/1610.03922) and [Janáček](https://arxiv.org/abs/math/0703415). Derived an angular estimate uniform down to near-circular windows. Checked phase, weights and Ginibre coefficient using [Python 3.14 quadrature](check.py), [output](check_output.txt).
- 19:28–19:30. Wrote the proof, including the positive-frequency restriction argument for bounded offsets and a square-lattice test for sharpness under just the growth assumptions. No implication of a lattice spectrum for the Coulomb plasma is intended.

## Final local check

27 December 2026, 19:30–19:32 UTC. The problem-number search of Physics Commons issues using the GitHub API returned no matching issue at the final check. From this directory the command `python -B -I -X utf8 check.py` reproduced [the saved output](check_output.txt) after line-ending normalization. This is a local calculation, subject to independent review.
