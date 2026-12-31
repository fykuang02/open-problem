# PC-12300 / C2 research log

The parent session retains the machine record. This local log records decisions and evidence from the C2 branch in UTC on 2026-12-31. Times for the initial steps are approximate.

- 08:42:55. Assignment received for independent research on tilted Ising interfaces. Scope restricted to this local directory. Read the critical thinking and paper lookup instructions. Reviewed the current task and prior workspace files.
- 08:43–08:45. Consulted the collection, C2 record, Commons issue search and the source of the accepted #9017 submission. Read Laslier and Lubetzky v2 on tilted periodic geometry. Identified the local density hypothesis in #9017 theorem 3 and the difference between torus and pinned boxes.
- 08:45–08:46. Explored coding jagged physical columns. A common large air gap can survive along a whole set of exceptional columns. Switched to projecting every plaquette, retaining a partial honeycomb matching and encoding the discarded part using connectedness. Obtained a candidate exact bubble coefficient by counting along body diagonals.
- 08:46–08:48. Checked actual Ising contour conventions, inspected KOS and Sheffield sources, and derived the cost-two injection. First considered a lower bound via resampling variance. Found a stronger collision argument by jointly rooting two independent copies and bounding paired entropy.
- 08:48–08:49. Checked that translation-ergodicity and tail triviality should be distinguished. Read Aggarwal on arbitrary simply connected domains and single-row edge statistics. Use the arbitrary-domain theorem to prove replica independence directly. Extended the argument to any two positive fixed slopes with rounded period windings.
- All input files ending .ref are raw research references held locally. No downloaded source was executed. No numerical Ising values, Monte Carlo results or bootstrap data were used. No upload or posting.
- 08:49–08:53. Wrote proof of anti-concentration and the pressure gaps. Used deletion of incompatible contours to derive the first pressure correction directly. The first geometric test failed because I split the projected rhombus on its long diagonal. Corrected the checker to use the short diagonal between the two obtuse corners. The exhaustive checks then passed.
- 08:53–08:55. Read the separate B2 draft for an independent check. Reviewed the C2 proof for boundary losses, the role of bounded intercepts and the correct periodic contour sector. Confirmed proposition 6.23 in the HTML source. Added the aggregate two-copy collision inequality on ordered finite sheet pairs.
- 08:55–08:57. A second proof of independence uses staggered pairs of square-lattice sites so that no diagonal term enters Sheffield's nearest-neighbor hypothesis. Checked the definitions of simply attractive, bounded-difference and extremal measures in the source. Kept the arbitrary-domain route as an independent argument. Added square-grid geometry checks and a guard against disabling Python assertions. Final run passed. See verification.txt.

## Reference trail

The [task record](https://openrsi.foundation/openrsi-physics/commons/p/PC-012300/) and the [collection block](https://openrsi.foundation/openrsi-physics/ising-3d/C2/) set the target. The GitHub title search for PC-12300 returned [#9017](https://github.com/OpenRSI-Foundation/physics-commons/issues/9017). Its source revision was 0a43a6c966827ce6a53a4df932e9f5d9d3f78cd2. The search terms included 3D Ising tilted pinned interfaces GFF finite box, lozenge tiling entropy maximizers, and Ising bubble pressure expansion. No exact duplicate was identified in this search. This is a limited literature comparison.

The source versions examined include [Laslier and Lubetzky v2](https://arxiv.org/abs/2611.16943v2), [Kenyon, Okounkov and Sheffield](https://arxiv.org/abs/math-ph/0311005), [Sheffield](https://arxiv.org/abs/math/0304049), and [Aggarwal](https://arxiv.org/abs/1907.09991). Their use and the distinction between pinned and periodic geometries are given in README.md.

- 08:59 UTC. Clarified the two-end path argument and the translated strip counts after a second geometry review.

## Independent pre-submission audit, 31 December 2026 (UTC)

10:29–10:38. Removed an attempted second proof via adjoining triangles to a conditioned domain. Two consecutive attachments can create additional edges in the induced triangular subgraph, so the arbitrary-domain theorem would require further work. Only the product Gibbs and split-grid extremality proof is used. Checked Sheffield's Theorem 9.1.1, the sine-kernel convention and the periodic contour convention of Laslier and Lubetzky v2. Rechecked #9017. No theorem for a fixed positive temperature in the actual pinned box is claimed. The supplemental pinned tests enumerate two small patches with different rounded seams. The priority search is limited to accessible sources and public issue records.

## Reproduction and review

Run from this directory with Python 3.14. These are supporting checks for expert review. They do not certify the infinite-volume arguments.

```text
python -I -B verify.py
python -I -B pinned.py
python -I -B pinned.py 17
```

[Recorded output](checks-run.txt) · [Research log](log.md) · [Redacted research trajectory](trace/README.md)
