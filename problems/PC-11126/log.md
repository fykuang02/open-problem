# PC-11126 · Research log

26 December 2026, UTC+8. Selected public work record.

- 04:52–04:54. Read the question, contributions and earlier issue search. Identified the uniformity issue when varying the flat initial state. Bounded accumulated magnetization does not specify the length scale below which the state can resemble equilibrium.
- 04:54–04:56. Read the flat-initial-condition discussion for the integrable classical chain, quantum quench checks, and literature on antipodal entangled pairs. Considered two separated regions that share singlets and a restriction on the partial sums of each half-block. Plan to compare the exact transfer observable on both halves and test the sign of its time-reversed correlation independently.
- 04:58–05:02. Tested open-chain transfer identities on two through eight sites per copy. The paired covariance changes sign with the observation times at small sizes. Added an interval-magnetization tail lower bound for the height required by a thermal marginal and compared to fixed Néel and dimer protocols.

## Reproduction record

The paired covariance at times 1.3 and 2.4 was -0.021585997 in the open-copy check. Enlarged the translation-average truncation radius to cover the variance at twice the observation time directly. Run `python -B -I -X utf8 check.py` in this directory. See [numerical and algebraic output](check_output.txt) and [selected tool records](trace/selected.jsonl).
