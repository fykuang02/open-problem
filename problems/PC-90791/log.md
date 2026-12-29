# PC-90791 · research log

Local time with UTC offset. Summarized research events, excluding private material.
- 2026-12-30T03:30:32+08:00  Reviewed the official problem statement and all-status GitHub query for PC-90791. Compared the accepted claims and reviewer limitations. Checked literature leads via web search including 0712.3189.
- 2026-12-30T03:34:09+08:00  #6867 already treats the entire momentum circle at leading order including the quartic transition. Examine the finite-h error terms in the transition window and the possibility of a next coefficient.
- 2026-12-30T03:35:55+08:00  The imaginary single-wall term of #6867 has zero real expectation. Its residual on a smooth odd sample is O(s^6) for s=chi^(1/5). This allows the order-s^6 dispersion correction, provided aliasing and force errors are controlled.
- 2026-12-30T03:36:30+08:00  Used a sine basis with the exact linear-potential integrals and a separate discrete sine matrix to test the first crossover correction. Included the vanishing coefficient at g=1/sqrt(7).
- 2026-12-30T03:37:30+08:00  The possible jump of the sixth derivative is handled by pairing opposite aliases of odd Fourier transforms. This recovers O(s^8) in the quotient. Separated the direct sine-model proof from the conditional many-body comparison.
