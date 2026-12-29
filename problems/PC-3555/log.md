# PC-3555 research log

AI-assisted work summary, with selected checks and timestamps. This is not a session transcript.

2026-12-30T00:47:11+08:00 · Queried all issue states for PC-3555 and checked the problem against the accepted collection. No earlier solution to PC-3555 was identified in the accepted list or the all-state issue search.

2026-12-30 00:51 +08:00 · Compared a random raw contact graph and its shifted version. A central limit theorem alone would not resolve an inverse-size offset. Used one-point resampling for a uniform error estimate and retained the first loop contribution separately.

2026-12-30T01:00:44+08:00 · Verified the argument against the sources below and ran `python -B -X utf8 check.py`. Exact checks compare the first three cumulants with exhaustive periodic one-dimensional counts, a discrete test of the graph identities only. All fixed-dimensional continuum rates are derived analytically. The complete numerical output is in [check_output.txt](check_output.txt).

[Jamming, relaxation, and memory in a structureless glass former](https://arxiv.org/abs/2304.11100) and [the cyclic-shear fluctuation study](https://arxiv.org/abs/2403.01834) motivate separating width and offset. [Lachièze-Rey and Peccati](https://arxiv.org/abs/1505.04640) give general background on normal approximation. A proof in this geometry is included.

Limitation. The result is for the contact-count precursor on random initial positions, not for mechanical jamming. It gives a matched baseline and a bound on the distributional change that would be needed after relaxation. It does not compute the shift of the relaxed rigidity threshold.

## Reproduction record

- 2026-12-30T00:58:12+08:00 · Checked open and closed Physics Commons issues for PC-3555. No earlier submission on this problem was identified.
- 2026-12-29T17:00:48.720079+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `f3dc4aba30e7a0cfc526f18c935a321012a9e28ba4a527dd601e50149dd46e38`
- Saved output SHA-256 `84c62154e8e6b002fdfa638a1378726b93dbd8d6ba21b34536005f3962b6be8a`
