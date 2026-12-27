# PC-5434 research record

UTC, 27 December 2026. Edited research log. No full agent transcript is attached.

- 17:10–17:11. Read the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005434/) and checked the Commons inventory, status and the all-state issue lookup for PC-5434. No prior submission surfaced.
- 17:14–17:16. Read the three-dimensional comparison around Fig. 16 of [part I](https://arxiv.org/pdf/1508.04749) and the Hessian and phase volume discussion around Eqs. (17)–(18) of [part II](https://arxiv.org/pdf/1508.04728). Searched for FCC/BCC entropic selection and rank/zero mode results for stealthy crystals. I found no direct exclusion bound at 0.80 in this scan.
- 17:14–17:16. A preliminary numerical scan with 150000 common points (NumPy default_rng seed 1) suggested distinct rank orderings at 0.58 and 0.80. Replaced that estimate with deterministic outward rounding in two horizontal directions and interval counting in the third. Ran [check.py](check.py) using Python 3.14, standard library, obtaining the [integer bounds](check_output.txt). The numerical scan does not enter the proof.
- 17:16–17:18. Derived the free-energy comparison using high singular coordinates and Gaussian trial volumes. Deleting a surface-order number of trial sites avoids the need for equal particle counts in two unstrained conventional cells. Recomputed the two strict gaps with an explicit unmatched fraction. Left the full phase diagram open.

Reproduce the certificate with `python -B -I -X utf8 check.py`. Each row reports 100 times chi, direct lattice, mesh, and the two bounds for a million times the mean rank.
