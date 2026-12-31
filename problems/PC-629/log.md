# Research record for PC-629

2026-12-31 22:47:21 (UTC+8). Redacted summary of this derivation and test, not a raw session transcript.

Compared #6399, #10651 and #14445. Independent slab boosts were unsuitable for spanning all fixed positive velocity lags in one connected chain. Tried a chirp with periodic strain amplitude. The square-root frequency changes sign at the seam, so used antiperiodic sine and periodic cosine profiles instead. The resulting Bessel integral gives all the nonzero initial lags. The source clarification in #4648 is separate from this fixed-density construction.

Ran `python -B -X utf8 check.py`; see [recorded output](check_output.txt). The tests check the cyclic seam, the residual and the first three Fourier coefficients. They are independent of the equilibrium and asymptotic proofs.
