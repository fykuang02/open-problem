# H9 · How many validation chains can be removed before the ordering changes?

For each of the [two unmixed training runs](../h9vmc/README.md), take the 16 saved chain means at each of six endpoints, three Uniform and three Release. Write S for Stripe, C for Coex and D for dBCS. Allow any subset of at most $k$ chains to be removed at **each** endpoint, with the removed rows free to differ between endpoints. Compare equal-weight means of the remaining rows. No observations were removed from the reported energy estimates.

**Both rankings remain strict for every such deletion through $k=9$.** Keeping any seven or more chains per endpoint gives D < C < S for Uniform and S < C < D for Release in both runs, in order of increasing energy. For S versus D alone even an arbitrary single retained chain at each endpoint suffices. The evidence for this statement consists of the 192 archived binary64 chain means. It does not require a statistical independence assumption.

## Exact deletion limits

Each entry gives the largest allowed $k$ preserving the original strict sign for **all** deletions. The reversal column requires both signs simultaneously. Fifteen is the largest possible deletion count because at least one observation must remain.

| Run | Gap | Uniform | Release | Reversal |
|---:|---|---:|---:|---:|
| 0 | S−D | 15 | 15 | 15 |
| 0 | C−D | 15 | 11 | 11 |
| 0 | C−S | 9 | 15 | 9 |
| 1 | S−D | 15 | 15 | 15 |
| 1 | C−D | 15 | 13 | 13 |
| 1 | C−S | 10 | 15 | 10 |

The complete reversal is guaranteed through nine deletions per endpoint in run 0 and ten in run 1. At ten deletions in run 0, retaining zero-based rows 0, 1, 3, 5, 7, 12 of Uniform C and 2, 3, 6, 11, 12, 13 of Uniform S gives C−S positive, between 0.000211256 and 0.000211257 in ordinary hopping units per site. All other endpoints may retain all their rows. The [transcript](sensitivity.txt) includes witnesses at every first loss of sign.

### Ranges at the largest common deletion limit

The following enclosures use $10^{-3}t$ per site. Each endpoint is rounded outwards. These are extrema over retained subsets of at least seven chains, not statistical confidence intervals.

| Run | Gap | Uniform | Release |
|---:|---|---:|---:|
| 0 | S−D | [14.815677, 18.649530] | [−11.689701, −8.512497] |
| 0 | C−D | [11.737371, 16.848700] | [−5.275219, −0.756618] |
| 0 | C−S | [−4.656989, −0.222147] | [5.323735, 8.846626] |
| 1 | S−D | [15.258048, 19.166062] | [−13.228541, −9.206925] |
| 1 | C−D | [11.751398, 16.689420] | [−6.365899, −1.536689] |
| 1 | C−S | [−5.296167, −0.687125] | [5.741909, 8.790968] |

## Proof and verification

Let $m=16-k$, and sort each endpoint's chain means as $x_1\le\cdots\le x_{16}$. For exactly $r$ retained values, their least possible mean is that of the first $r$ values, and their greatest possible mean is that of the last $r$. The former increases weakly with $r$, the latter decreases weakly. Thus for any $r\ge m$ the sharp bounds are $L_x(m)$ and $U_x(m)$, the bottom and top $m$ means. The gap between endpoints $x$ and $y$ has sharp bounds
$$
[L_x(m)-U_y(m),\ U_x(m)-L_y(m)] .
$$
These extrema are attainable because the two retained subsets can be chosen independently. The largest $k$ preserving both rankings is the minimum of the individual limits. All individual guarantees hold for the same arbitrary choice of sets even if their worst cases use different subsets. Failure of one strict sign suffices to defeat the joint guarantee.

Run the [standalone check](sensitivity.py) from this directory using Python 3.11 or newer. It requires only the standard library and the [archived summaries](../h9vmc/results/checkpoints.npz).

~~~console
python -IBS sensitivity.py
~~~

The checker verifies the archive SHA-256 and reads column zero under the [recorded layout](../h9vmc/REPLAY.md). All 192 entries are in $(-1,-1/2]$, so they are exact integer multiples of $2^{-53}$. For each endpoint it checks the sorted bounds by enumerating all 65,535 nonempty subsets, for a total of 786,420 subsets. The [exact output](sensitivity.txt) gives both integer numerators and the common denominator $m2^{53}$ for every gap, run, arm and $k$ from 0 to 15. Precision applies only to the saved binary64 inputs.

## Scope of the check

Deletion changes weights among the observed values. Replacing even one chain mean by an arbitrary unbounded number could flip a mean difference. A shared initialization or numerical bias can affect every chain at an endpoint and remain invisible to this test. The [complete replay](README.md) found nine disagreements on four chains in the main comparisons. Each affected endpoint has at most two flagged chains. [Omitting precisely these rows as a diagnostic](counts.txt) preserves all twelve signs. The check keeps fitted parameters fixed. It cannot determine the path a corrected sampler would follow.
