# H19 research and reproduction record

All dates in this note are Beijing time. The [selected computation records](trace/session.jsonl) and [manifest](trace/manifest.json) distinguish saved output files, lines with embedded timestamps and commands executed during the new replay. They are a partial tool record. Private conversations and unrelated activity are omitted.

## 30 December 2026

* The low-momentum calculation used the H13 grand lower line alongside the independent six-field lower line. The first strip calculation gave slope 0.265 through $Q=0.038$. Spatial weights reduced this to 0.22 through 0.046. The [first checks](h19/checks.txt) and [weighted checks](h19audit/checks.txt) address different steps.
* Separate [operator](../h19l_review/operators.txt) and [Fock-space](../h19l_review/arrows.txt) tests were run on the high-order branch. The local monomial calculation used the three files in [the input ledger](INPUTS.md). The first main contraction ran around 04:48–04:51. The morning replay regenerated the local maps and rows before the [last scalar comparison](../h19local/replay_finish.log).

## 1 January 2027

The replay used Python 3.14.0, NumPy 2.4.3 and SciPy 1.17.1. We checked the pinned external objects and reran all fourteen verification commands in the linked sections. No upstream source was executed in this replay.

| Working directory | Commands and results |
| --- | --- |
| [contact/h19](h19/README.md#5-reproduction-and-scope) | Five commands matched the stored output, including the 4,753 pairs of positive matrices, the long-wave ceiling and the first strip bound. |
| [contact/h19audit](h19audit/REVIEW.md#reproduction) | Three commands matched the stored output, including the 50 weighted endpoint comparisons, two-site checks and strip geometry tests. |
| [h19l_review](../h19l_review/ARROWS.md) | Both independent small checks reproduced the stored outputs. The operator check counted 462 commutators, including repeated blocks and both spins. |
| [h19local](../h19local/README.md#reproduction) | Starting in a clean copy with no generated maps or rows, all four commands passed. The last compared all 152 costs to [outward.json](../h19local/outward.json). Each of the eight field-interval ceilings matched the December transcript. The largest modulus bound in trillionths was 115531418438. |

The arithmetic checks do not prove the analytic limiting arguments. In particular the H13 upper-bound hypotheses remain in force.
