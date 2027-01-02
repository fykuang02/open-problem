# PC-3837 · Scope of the inverse-length heat-current result

[Submission #5525](https://github.com/OpenRSI-Foundation/physics-commons/issues/5525) · [Reviewed proof](https://github.com/fykuang02/PC-3837/blob/2e413a425c1755af102b1cd78a66efc6aacbb4bb/README.md#L10) · [Question as revised](https://openrsi.foundation/openrsi-physics/commons/p/PC-003837/)

**Scope today.** The calculation establishes the inverse-length current in the specified engineered gas. It does not solve the revised problem. The phrase “full solution” in the December 23 submission refers only to the interpretation of the earlier question described in that submission.

## Chronology in UTC

| Time | Public record |
|---|---|
| 2026-12-23 13:34:40 | [#5525](https://github.com/OpenRSI-Foundation/physics-commons/issues/5525) was submitted. The statement then specified interacting particles or coupled oscillators. Section 1 of the proof exhibits the canonical change of variables. The introduction explicitly describes independent carriers after unfolding. |
| 2026-12-23 19:31:24 | [Acceptance notice](https://github.com/OpenRSI-Foundation/physics-commons/issues/5525#issuecomment-8006008505) for the original submission. |
| 2026-12-24 02:02:17 | [Yue Ma raised #6230](https://github.com/OpenRSI-Foundation/physics-commons/issues/6230), questioning the meaning of interaction in this example. |
| 2026-12-24 22:47:03 | The [maintainers' decision](https://github.com/OpenRSI-Foundation/physics-commons/issues/6230#issuecomment-8048612859) acknowledged the ambiguity and announced the exclusion of independent carriers and normal modes obtained by canonical transformations. |
| 2026-12-24 23:41:57 | The [implementation notice](https://github.com/OpenRSI-Foundation/physics-commons/issues/6230#issuecomment-8049800866) confirmed that the restriction was live and recorded #5525 for the engineered model. |
| 2027-01-01 17:03:24 | [Xiao Huang's review #18164](https://github.com/OpenRSI-Foundation/physics-commons/issues/18164) checked the within-model calculations and pointed out the mismatch with the revised statement. |

## What the extra condition changes

In ordered coordinates the particles collide. Under the cotangent lift to the channel coordinates and relabelling through the hard contacts, each carrier retains its energy at an interior seam, as stated in Eq. (2). Thus the apparent exchange between ordered particle labels does not give redistribution of energy among the unfolded carriers. The revised condition excludes precisely this possibility. Repeating the wall and flight checks can test the flux calculation but cannot supply the missing bulk energy exchange.

Credit goes to Yue Ma for raising the scope question and to Xiao Huang for checking the model and flagging the distinction in the review.
