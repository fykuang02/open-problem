# PC-9422 research record

27 December 2026 UTC. Edited record. No full agent session export is attached.

- 18:06–18:09. Checked [the question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009422/), the Commons inventories and GitHub problem-number lookup. No earlier same-number submission appeared. Read the comparison of momentum relaxation in [the GHD perspective](https://arxiv.org/pdf/2311.03438). Searched for direct nonequilibrium rapidity measurements of the two cradle protocols and transverse excitation kinetics.
- 18:09–18:11. Read the transverse map in [Møller et al.](https://arxiv.org/pdf/2006.08577), the energy-balance caveat in [the dissipative GHD study](https://arxiv.org/pdf/2212.12349), and the dipolar energy scales in [Tang et al.](https://arxiv.org/pdf/1707.07031). Checked [the BBGKY treatment](https://arxiv.org/pdf/2408.00593) and [the expansion study](https://arxiv.org/pdf/2510.05212) for limitations of a purely elastic interpretation.
- 18:16–18:17. Considered an energy budget. Opposite transition directions can cancel in that statistic. Derived a family of periodic probes with a uniform center-spread bound, then used translated smooth bins for the signed transfer spectrum. Parametrized the elastic triplet shell and solved for two oppositely directed transverse fluxes with matching low moments.
- 18:17–18:21. Implemented and ran the original check.py in Python 3.14. The [results](check_output.txt) include an approach to the sharp constant, exact matched moments and a numerical angular average. Wrote the force correction and limitations in [README.md](README.md). The examples do not use measured nonequilibrium rapidity trajectories.

## Revision for [#12006](https://github.com/OpenRSI-Foundation/physics-commons/issues/12006#issuecomment-8174452439)

29 December 2026 07:38 UTC. The entries above refer to the [original version](https://github.com/fykuang02/open-problem/blob/c72ffb86731e6c19899cb72c1351bbc16b9b4944/problems/PC-9422/log.md).

Read Møller et al. (arXiv:2212.12349, pp. 7 and 29) on the neglected shifts of all local rapidities. Restricted the transverse diagnostics to the kinetic closure without backflow. Added a conditional error estimate by coupling the two full outgoing measures. Checked explicit four-particle synthetic examples at three displacements with the same total energy change and momentum. They test sensitivity to spectator motion and are not microscopic Bethe-equation solutions.

Run `python -B -I -X utf8 check.py` here to reproduce the [revised output](check_output.txt). The checks are finite diagnostics.
