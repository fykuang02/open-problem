# PC-90133 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology) with OpenAI Codex. Local times are UTC+08. This summary excludes private paths and is not a full session trace.

- 2026-12-30T18:27:18+08:00 — Read the issue and inspected the available material on the earlier denominator certificate. The previous survival-tail extension does not tighten the arithmetic result.
- 2026-12-30T18:29:00+08:00 — Checked the refreshed submissions. #3656 was the only same-problem solution.
- 2026-12-30T18:34:12+08:00 — Reviewed the backward radial recurrence, contraction and residual-to-root estimates of #3656. The finite radial cutoff had a geometric factor 8 per angular step, whereas the ratio envelope gave only 6.
- 2026-12-30T18:35:03+08:00 — Benchmarked integer products, then added gmpy2 2.3.2 locally for trial discovery and acceleration of the verifier. The verifier can instead use Python's arbitrary-size integers.
- 2026-12-30T18:36:36+08:00 — An initial variable-precision Newton search converged too slowly because the finite radial normalization differed between value and derivative evaluations. Dividing the finite angular residual by the radial entry at index 1 fixed the mismatch. The second search reached the 33,000-bit step and saved a 30,000-bit trial pair.
- 2026-12-30T18:37:32+08:00 — Tested polynomial barriers for the angular ratio, using rational polynomial arithmetic, and identified the correction giving the power k^(-5/2). Designed an integer interval sweep using both radial and angular recurrences.
- 2026-12-30T18:38:19+08:00 — Initial numerical residual tests passed. During code review I found one negative-ratio endpoint had been rounded down rather than up. Corrected that endpoint and removed an unused tentative division in the neighbor search.
- 2026-12-30T18:38:34+08:00 — Reran with the corrected endpoint, obtaining the same denominator range. The output was saved as check_output.txt.
- 2026-12-30T18:40:06+08:00 — Wrote the proof, including the sharp angular tail and the independent numerator/denominator bounds.
- 2026-12-30T18:40:23+08:00 — Tightened the verifier to test opposing parameter extremes in the polynomial inequalities and the two strict denominator bounds explicitly. Executed the main program with local gmpy2 integers via Python runpy. Output matched the saved file. Only the branch and stability inputs are taken from #3656. No claim of irrationality.
- 2026-12-30T18:49:12+08:00 A separate run of the standard-library integer verifier matched the recorded output without the optional gmpy2 acceleration.
