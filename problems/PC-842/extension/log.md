# PC-842 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology), assisted by OpenAI GPT-6 via Codex. Local times on 2026-12-30 (UTC+08:00). This is a dated summary of work and tests.

- 18:27:09. Read the question, the earlier 36-template note and the all-state issue comparison. The interval in #14726 supersedes both old endpoints.
- 18:27–18:28. Read #14726, its proof notes, and the two signed input tables at c3858a0ae9c986f64f0a4b4d2c7119c028ab557d. Examined the earlier transfer code and the new parent shapes. No downloaded code was executed. The upper tables have two segments.
- 18:28:35–18:28:55. A local reconstruction using my earlier boundary maps found 476406 columns. Missing source entries are zeros. The full first-deletion row set has more rows than the nonzero support.
- 18:29. Tested martini parameters near the zero of the generator sign. The singleton residuals quickly became negative when tightening the endpoints. Simply improving star parameters did not give the target. Looked at slack by template and considered whether surpluses could be used before reaching the maximal patches.
- 18:29:53–18:30:09. Constructed sparse transition lists for the one-site deletions. Kept the full boundary space, including nonplanar words. Explored a triangular pass redistributing residual child by child. A uniform split including surplus performed better on the hexagon branches than propagating only deficits.
- 18:30–18:31. Used Python, NumPy and SciPy for numerical exploration. Reduced the deficit share of parents on branches with the lowest terminal slack and routed surplus evenly. The unweighted choice failed for an upper shift of 0.5 in units of 1e-6 from the original grid. Integer weights with too few significant digits also failed for the lower endpoint. Selected 0.52425178 and 0.52459075 with positive margins on all maximal templates in the exploratory test.
- 18:32:39–18:33:00. Ran python -B check.py DIRECTORY with the hash-pinned data. The exact calculation uses integer floors, including for negative balances. All three segments passed. The two A-singleton columns on each segment failed before redistribution. The minimum scaled slack on maximal templates rounded down was respectively 155769, 510801 and 96309.
- 18:33–18:35. Checked Corollary 2.3 in Bollobás and Riordan and the ghost consistency argument against the published formulations. Wrote the proof, documented the integer recurrence, and added a guard on the number of port labels. At 18:35:12 a fresh Python run of the final script completed, agreeing with check_output.txt on every line. The script emits all input hashes and the three output-table digests.

The earlier theoretical lemmas are cited inputs. The computed bounds await independent expert review.
