# PC-90988 research record

2026-12-28 UTC. Selected technical milestones.

- 14:37–14:38. Read the problem card, [proposal #8880](https://github.com/OpenRSI-Foundation/physics-commons/issues/8880), the assessment and [#9741](https://github.com/OpenRSI-Foundation/physics-commons/issues/9741). Searched for related period results and checked [Teunisse and van Hecke](https://arxiv.org/abs/2512.15449). No exhaustive priority claim.
- 14:42–14:46. Checked the proposers' [cell construction and single-defect argument](https://github.com/DelicateNorman/reciprocal-hysteron-rings/blob/53fa522efdf3fe9889990e1a6f67d3a1b1ffbd36/proof.tex). Tested short modifications of nearly alternating chains in exploratory Python runs with NumPy and Numba. No asymptotic lower construction resulted and none of these finite runs enters the proof.
- 14:46–14:51. Examined possible saturation of the passage bound and propagation in intervals without forced sites. Identified the local reciprocal score restriction and analyzed multiple walls on a completely ordinary ring.
- 14:51–14:54. Used two distinct counts according to the colors prohibited at opposite ends. Checked that boundary disappearance cannot be treated as deterministic interior motion. Applied the departure comparison only on surviving walls or fully interior bonds.
- 14:54–14:55. Implemented the finite audits of local switches, endpoint positions and cyclic label counts. Ran `python -B -I -X utf8 check.py` at 14:55:25 and saved [the output](check_output.txt).
- 14:55–14:57. Documented the fixed-site argument, both boundary cases and scope. The result concerns forced-site density for multicycles. It does not improve the unrestricted interval for the limsup.
- 14:57:30. Replayed the isolated checker and confirmed the saved output byte for byte after newline normalization. Through 14:58, extended the proof to the spacing of sites constant at one or both reversals by examining excursions of the second site of a short interval.
