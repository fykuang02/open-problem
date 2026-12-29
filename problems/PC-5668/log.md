# PC-5668 research record

29 December 2026, UTC+08. Selected technical operations.

- 20:55–20:58. Inspected the filtered Physics Commons inventory, statement and accepted records. Queried GitHub issue history via fetch60.py and compared pinned materials via read_prior.py. Compared the tracial theorem in [issue 4296](https://github.com/OpenRSI-Foundation/physics-commons/issues/4296) with the face issue in #2978.
- 20:58–21:01. Checked non-Abelian ETH sources. The small-Casimir estimate need not be small at finite polarization. Considered a polynomial expansion around a vector of nonzero means.
- 21:06–21:08. Checked the weighted norm argument at nonzero polarization and the row-centered pair formula for exchange chains. Ran `python -B -I -X utf8 check.py`. The exact limiting residual variance in the chosen exchange example was 7685/7938. Four finite permutation contractions and five collision tests agreed.

## Reproduction record

- 2026-12-29T21:11:39+08:00 · Checked open and closed Physics Commons issues for PC-5668. Same-problem records include [#4296](https://github.com/OpenRSI-Foundation/physics-commons/issues/4296), [#2978](https://github.com/OpenRSI-Foundation/physics-commons/issues/2978).
- 2026-12-29T13:12:21.215504+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `9560c9456305572eb35494884753032ab8757629751032a7e163bd1b63efcd32`
- Saved output SHA-256 `2a386583d11fb5e9428de0fa67633186c105a3c5fdeb8c626efa428c56e0a259`
