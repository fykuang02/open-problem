# PC-603 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T08:34:48+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-000603/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T08:50:03+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I checked the Hubbard and direct exchange literature and separated planar jellium and hard-core fluid proposals from the requested solid. I used satellite profiles with opposite signs to retain kinetic overlap and neutral transition densities. I bounded the electrostatic remainder by cancelling charge moments and controlled longer hops with the commutator of two bond operators. I tested the normal-ordering contraction against direct spin-summed Fock matrices.

The identifier search found two different problems, [#7066](https://github.com/OpenRSI-Foundation/physics-commons/issues/7066) and [#7198](https://github.com/OpenRSI-Foundation/physics-commons/issues/7198), and no matching solution. Beyond the Hubbard examples of Tasaki and the extended-Hubbard exchange mechanism of Kollar, Strack and Vollhardt, I tie the entire interaction tensor to one bare Coulomb kernel and control its mixed and long-range terms in a prescribed orbital geometry.

## Verification

- 2027-01-02T08:43:23+08:00 · Study file modification time.
- 2027-01-02T08:50:15+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy integrates the radial bump profile, builds all Coulomb integrals on a four-site plaquette and compares direct normal ordering with the neutral square. It tests the local lower bound, a mixed bond matrix element and the spin-zero-projection excitation gap. A plaquette does not test the bulk limit.

**Scope.** This is an engineered one-orbital projection. The orbitals are not proved to describe the low-energy band of the unprojected Coulomb solid or any actual ferromagnetic material. Only zero temperature is addressed.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-000603/) · [Tasaki, dispersive model](https://arxiv.org/abs/cond-mat/9509063) · [Tasaki, overview](https://arxiv.org/abs/1901.02617) · [Kitamura et al.](https://arxiv.org/abs/2603.01922) · [Kollar, Strack and Vollhardt](https://arxiv.org/abs/cond-mat/9511060)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
