# B2 research log, 2026-12-31

Local working notes, China standard time. A separate parent run preserves the session. These notes are an index of work and provenance. No messages, publications or repository pushes were made here.

* 16:42–16:44. Read the project rules, B2 statement, participation instructions, PC-10886 snapshot, previous B4 and C5 drafts. Compared Huang 2612.02399v2, Wang 2612.02303v2 and the earlier non-Gaussianity work. Huang claims the main scaling limit. A proof importing it would not independently settle B2.
* 16:44–16:45. Retrieved Xu NR-2026.1742 via the public raw-text endpoint for prior-art comparison. Local Xu-source.ref is a private reference copy and is excluded from any deliverables. Xu already treats the central lattice local limit of a bulk cube and exact conditioning. Switched to the internal square section and lattice saddlepoints on diverging scales.
* 16:45–16:47. Compared recent work on critical fields, magnetization tails and pressure with the 21 PC-10886 entries in the parent snapshot. Checked boundary comparison inputs from Ding–Song–Sun and spatial input references. Derived a lattice Fourier estimate under real tilt and a two-term saddlepoint expansion. Preliminary result reported to parent. No simulation or bootstrap data entered the argument.

* 16:47–16:49. Wrote README.md and trace.md. Extended the internal square result to the ordinary cube. Derived a first relative correction from the exact finite saddle with uniform second-order remainder. Used a finite-window comparison to obtain the pressure and the logarithmic moderate-scale rate. Identified Huang's normalization change through Corollary 6.3.
* 16:49–16:51. Checked Xu sections 23–26 in detail, including the coinciding far-tail coefficient. Derived and wrote bridge.md. Cancellation between cell pressures gives the limiting conditional bridge without using the unique scaling field.
* 16:51–16:53. Wrote check.py. Exhaustive interacting-cube checks and independent-spin algebra passed. Replayed and compared check.txt after normalizing line endings. Wrote audit.md and an initial finite-difference estimate in rate.md. No claim of exhaustive novelty. Raw Xu reference checksum SHA256 b102926ba434e67de1c781ed52c71d7b1f6823a8a01717b7d5971fef1fab42ed.
* 16:53–16:55. Cross-reviewed the parallel C2 proof. Checked the zero-end contour conventions in Laslier and Lubetzky, §6.6.1, and local-statistics hypotheses in Aggarwal, theorem 1.5. Sent scope and notation suggestions to the parent, no C2 file edits.
* 16:55. Replaced the finite-difference estimate by direct comparison of first derivatives and a Taylor polynomial with Bernstein's interior inequality. The fixed-partition absolute error now has power a with one logarithmic factor, improving the preliminary a/2. Rechecked local links, formula delimiters and test replay.


- 16:59. Guarded the checker against silently disabled assertions.

## Independent pre-submission audit, 31 December 2026 (UTC)

10:29–10:38. Checked the claims against the B2 target, #10056, #14658 and the new B1 issue #15908. Added a local Sobolev compactness argument, a second preprint route to (S), and explicit attributions to Xu for central conditioning, Huang for slab recovery and Goel for bulk pressure. Checked preprint statements and the normalization changes, without independently proving entire upstream papers. The novelty claim excludes those earlier results. The exact moderate-deviation conditioning and finite-window expansion need (S) and no unique limit. Optional later consequences state their additional inputs. The priority search is limited to accessible sources and public issue records.

## Reproduction and review

Run from this directory with Python 3.14. These are supporting checks for expert review. They do not certify the infinite-volume arguments.

```text
python -I -B check.py
python -I -B independent.py
```

[Recorded output](checks-run.txt) · [Research log](log.md) · [Redacted research trajectory](trace/README.md)
