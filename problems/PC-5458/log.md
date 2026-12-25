# Work log for PC-5458

25 December 2026, UTC+8. Public research record.

- 18:35. Read the live Physics Commons question, compared the accepted list and read the source arXiv:2507.16042. Selected the end-injected hole experiment.
- 18:36. The issue search found no earlier submission for this number. Considered resonant spin exchange first, but did not obtain a stable static barrier there. Switched to a time-dependent estimate from the Ising limit.
- 18:37. Compared the core-spin compression used in PC-5461. To improve the time scale for this one-hole model, target short spatial boxes controlled by random-walk barriers. Controlling each eigenvector separately can fail at resonances. Use a resolvent off the real axis before taking finite-time estimates.
- 18:40. Read Nielsen, arXiv:2310.11193, for the underlying correlated Ising potential. Derived the independent increments for end injection. Chose a pair of length-m stretches with a height separation of order sqrt(m) and a cut after the first successful pair. Averaging the random cut size keeps the mean frozen volume linear in m.
- 18:41. Wrote the half-line estimate, including the two possible energy-dependent interval endpoints in the resolvent integral. Retaining the height factor in the Neumann series reduces the required length to order log(s)/log log(s).
- 18:42. Ran python -B -I -X utf8 check.py with NumPy 2.4.3. All 8,192 initial spin words, 729 possible step words and 124 resolvent examples passed. Checked the right-end padding of the finite box, the exchange multiplicity bound and the transfer from TV to quantiles. The spin experiment and fixed-exchange limit stay open.
