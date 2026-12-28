# PC-12074 research log

2026-12-28 UTC. Selected technical record.

- 14:38–14:39. Reviewed the problem, prior-issue search, accepted assessment and [Chen's analysis](https://github.com/Schuture/physics-commons-solutions/blob/65460ebae4b9763c670a70f205690178afdd08cf/swarm/PC-012074/solution.md), especially the tracking tests in section 4.
- 14:38–14:42. Targeted web and arXiv lookup for square-lattice Rydberg critical quenches, energy distribution tails and time-dependent energy localization. Checked the original proposal and related works listed in the [analysis](README.md), including the total-variation theorem of [Yu and Wei](https://arxiv.org/pdf/2510.14160). No exhaustive priority claim.
- 14:41–14:42. Derived the one-sided affine energy comparison, checked soft-blockade constants at several detunings, then tested a rectangle of initial and final detunings with rational endpoint bounds.
- 14:42:53. Completed `python -B -I -X utf8 check.py`. The bond count and variational energies passed the finite checks. Saved normalized output.
- 14:43–14:44. Documented the transfer estimate, the product-state tail and the limits of overlap tracking. Rechecked prior issue and assessment details. The tests do not determine oscillation lifetimes.
- 14:52–14:53. Added a mesh-independent bound on normalized step overlaps and the extension to approximate eigenvectors with cumulative residuals. At 14:53:30 reran the checks, including an exact rational bound at the illustrative hard-blockade detuning $-0.115$.
- 14:54:44. Replayed the isolated check. LF-normalized stdout agreed byte for byte with the saved output. Verified the local links and the prior issue references.
