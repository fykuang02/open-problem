# PC-4463 revision record

2026-12-29 07:38 UTC. Response to [the review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12064#issuecomment-8175260727). OpenAI GPT-6 via Codex. Selected technical summary, with the earlier work record below.

Verified the SHA-256 of the source PDF, extraction of the four original vector paths and agreement with the embedded numerical subset. Added a pure-power grid search on one window and evaluated the frozen exponent on every window. Removed all algebraic extrapolations from the script and manuscript. Re-ran with the source PDF under isolated Python 3.14.

---

## Historical record of the original draft

The revised manuscript and output above supersede any earlier findings or descriptions of the checks.

### Work log for PC-4463

2026-12-28, UTC. This is a work record, not a session transcript.

- 11:13–11:14. Read PC-4463, the issue and accepted-thread snapshots (no prior results) and the Physics Commons instructions. Searched for finite-size jamming gap logarithms and opened [arXiv:2011.10899](https://arxiv.org/abs/2011.10899).
- 11:14–11:15. Downloaded the [v3 PDF](https://arxiv.org/pdf/2011.10899) by curl. Local default Python lacked PDF packages. Used Poppler `pdftoppm -png -f 10 -l 10 -r 118` and bundled pypdf to inspect the figure, axis ticks, paths, and Eqs. (9)–(12). The paired rescaling preserves the bulk power, which prompted a separate fixed-rank calculation.
- 11:15–11:16. Interpolated the four paths using Python. Tested paired and horizontal-only logarithmic shifts. Chose a square-root correction by matching the shift range. Explored amplitudes 20 through 200 in steps of 20. On 0.5 to 2 the raw-path rms was about 0.01643 at 140. Kept the simpler end-matched 100 for comparison, giving 0.01754 against 0.01727 for Eq. (12).
- 11:16–11:17. Built an offline grid and a digest-checked PDF reader. Dropped a −0.5 window endpoint that would require extrapolation on the stored grid. Ran `python -B -I -X utf8 check.py` with and without the PDF path. Grid comparison 0.01720 against 0.01717. Maximum shift difference over integer sizes 0.009975 dex. Reported the competing rank exponents with separate matching assumptions.
