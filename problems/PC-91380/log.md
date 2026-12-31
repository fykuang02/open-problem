# PC-91380 research summary

2026-12-31T22:42:58+08:00 · Summary recorded after the local check.

Read both dyadic and spectral-cost proofs from #14586 and #15467. Kept complete low-degree factors after deleting the higher-degree roots, then counted the cheapest costs rather than testing a single cutoff. Checked the parity of the sparse count and the exceptional pair restoration separately. In regular graphs I removed only the constant column by coordinate-sum orthogonality. Used integer prefix sums with a checked truncation.

Ran `python -B -X utf8 check.py`. See [output](check_output.txt). This is a redacted synopsis of the work, not a complete event trace.
