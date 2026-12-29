# PC-3497 research record

29 December 2026, UTC+08. Selected technical operations.

- 20:28–20:31. Inspected the problem statement, Physics Commons accepted record, GitHub issue history and earlier materials. Compared #6751 with the latent-field question. Kept the same single-copy experiment and changed the accuracy scale.
- 20:33–20:34. Checked Calabrese–Lefevre, Jin–Korepin and error-exponent context. A single typical-band bound loses the sharp exponent. Sorted binning can exploit the small-atom tail after the first large atoms.
- 20:35–20:36. Wrote the projection inequality and split the sorted-bin argument at R = c/6. Ran `python -B -I -X utf8 check.py`. The 500 projection tests and 1000 rate tests passed. At XX length 14 and four bins the measured excess was 0.218484377. These finite checks do not establish the spectral input.

## Reproduction record

- 2026-12-29T20:45:20+08:00 · Checked open and closed Physics Commons issues for PC-3497. Same-problem records include [#6751](https://github.com/OpenRSI-Foundation/physics-commons/issues/6751).
- 2026-12-29T12:53:02.500398+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `784462527e4632d0c74d8ca40d4e492b6adf4a81b384a92c73dc4cd2a1c1d32f`
- Saved output SHA-256 `3671b13a09cddbb8b5cf8475df1da53f2e6a358c6a957c3fdceceae34e88b54e`
