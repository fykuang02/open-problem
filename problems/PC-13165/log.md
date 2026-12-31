# 3D Ising C4 research trail · 31 December 2026, Beijing

- 16:42–16:44. Read the collection and participation instructions, current PC-13165 file and four issue records. Retrieved the proofs of Yu #4726, Huang #5658, Bai #8671 and Abylkairov #15721. The planar slab bound does not apply within the boundary height range of a curved saddle. The target selected was the one-normal excursion rate. Compared [planar maxima](https://arxiv.org/abs/1901.04980) and [planar tail results](https://arxiv.org/abs/1907.07173).
- 16:44–16:47. Considered tilt comparisons and a cut in the residual field as in the earlier PC-13161 density proof. Switched to the filled labels of Yu to avoid counting thermal droplets. Use every component meeting the inner cube, sum the perimeters before estimating volume, and stop the exploration of the pinned plus cluster. A union over deterministic thresholds avoids conditioning the Gibbs kernel on the small-volume event.
- 16:47–16:50. Use the minority connectivity norm in place of Euclidean distance so oblique paths pay the right cost. The one-sided bound uses a small-contact shell, the other a pinned FK seed and FKG. For homogeneous connections, within-face boundaries give bounded contacts on a thin shell. Splitting fractional vectors in dimension three loses a logarithm per round. Corrected the preliminary single logarithm to a squared logarithm.
- 16:50–16:54. Wrote the proof. Checked [Cerf and Pisztora](https://www.numdam.org/item/AIHPB_2001__37_6_643_0.pdf) Theorems 1.1 and 1.3. Kept the fixed-tolerance diagonal argument separate from the conditional quantitative input of Bai. Changed the starting radius in the growth estimate to three fifths so the constants work.
- 16:54–16:59. Ran the exact small-box checker. Replaced a vacuous hole test as described in checks.md. Cross-review of the stopped history, perimeter counting, recursion and imported estimates led to more explicit upper boundary sampling and a diameter threshold in the tile estimate. The proof concerns the rare-event region, leaving the typical scale unknown. No sampling or bootstrap estimates were used.

The local visible session archive includes the searches, attempts and tool results. This digest is only an index to that work.

## Independent pre-submission audit, 31 December 2026 (UTC)

10:29–10:38. Compared the recorded thread #4726 to #8671 and the other results #5658 and #15721 with planar pillar and maximum papers. The claim concerns a rare excursion with a specified nearest-neighbor separator. Rechecked the Peierls gain, simultaneous surface counting, deterministic union over stopping levels, subadditivity, fractional-vector splitting, the diagonal scale and the use of a finite all-minus subbox. The general rate proof uses the stated Cerf–Pisztora assumptions. The optional explicit scale depends on the stated upstream estimates of #8671, which have not been independently proved in full. A second script checks conditional probabilities for both planar and stepped cuts. The priority search is limited to accessible sources and public issue records.

## Reproduction and review

Run from this directory with Python 3.14. These are supporting checks for expert review. They do not certify the infinite-volume arguments.

```text
python -I -B verify.py
python -I -B recheck.py
```

[Recorded output](checks-run.txt) · [Research log](log.md) · [Redacted research trajectory](trace/README.md)
