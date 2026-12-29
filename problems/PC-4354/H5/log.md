# Research log · PC-4354 H5 · 29 December 2026

Feng-Yuan Kuang · Huazhong University of Science and Technology

## Question and sources

We checked the [H5 target](https://openrsi.foundation/openrsi-physics/hubbard-2d/H5/)
and [the revised submission by Xiao Huang](https://github.com/OpenRSI-Foundation/physics-commons/issues/10299).
We asked what follows at fixed small hopping from the public
[finite-block theorem](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H05-plaquette-order-to-range/Solution.lean#L81242-L81274).
The [main note](README.md) gives the source version and normalizations.
The doublet has the balanced spin counts needed for the trial
comparison. The two integer calculations check its isolation and
matrix element without importing an eigensolver output.

## Development

1. We first considered aligning the phase in disjoint regions. Cutting
   all links between those regions gives a boundary cost. A smooth
   outcome-dependent twist that vanishes at the boundary makes the
   leading cost quadratic in the gradient. The cell parity estimate
   saves another power of the hopping on each weak edge.
2. The measurements change particle number. An estimate based only on
   centered fluctuations misses a possible systematic drift. We bounded
   its density separately and applied normalized single-spin channels,
   drawing on the method of [H7](https://github.com/OpenRSI-Foundation/physics-commons/issues/9465).
3. For the charge-sector comparison we normalized the block shifts
   jointly, with a smooth cutoff away from zero. We checked that successive
   shifts stay in the trace-preserving region and that the first drift
   cancels between the two signs up to the required error.
4. To obtain spectral information for the exact ground states we used
   a supporting slope of the balanced energy and local variations, related
   to [H15](https://github.com/OpenRSI-Foundation/physics-commons/issues/13479).
   The two signed first moments do not suffice in finite volume. We
   controlled their negative tails in the thermodynamic limit before
   passing to the physical momentum-resolved weights.
5. For almost stationary states we extended the energy-window approach
   of [H14](https://github.com/OpenRSI-Foundation/physics-commons/issues/10610).
   We used distant products, a fixed-charge pattern and a buffer for
   spin counts. Eighth moments compensate for conditioning on an exact
   count pair. A common resolvent filter then keeps all displacement
   estimates in one interval at each chosen momentum.

## Verification and limits

Parallel Codex agents helped develop and review the cell calculation,
charge-sector argument, count repair, momentum construction and spectral
estimates. We checked the spin-sector conversion and the order of limits
against the pinned source. We reran all three scripts with Python 3.14
in ordinary and optimized modes. [The output](check_output.txt) records
the finite tests. The proofs for growing volume require expert review.
We did not compile the external Lean project again. The exact ground-state
statement controls a small momentum region. The ordered subspaces have
a specified bound on energy density and interval width, with no proof
of intersection with the exact ground space.

[Selected timestamped excerpts](trace/session.jsonl) and the
[redaction manifest](trace/manifest.json) record parts of the primary
session, including early reasoning communicated in progress reports,
proof drafts and integer tests. They omit private information and other
projects. Timestamps are in UTC. The publication materials contain
neither the raw conversation nor a complete export.
