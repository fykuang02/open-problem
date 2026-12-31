# PC-91361 · 研究摘要

2026-12-31 · 仅列公开研究步骤与验证结果。本文是工作摘要，未附对话或完整会话轨迹。

[题面](https://openrsi.foundation/openrsi-physics/commons/p/PC-091361/) · [推导与来源](README.md)

本轮目标为相互作用 Kitaev 链。把可能存在的再入区间高度化为响应测度的三角核判据。

仍需微观响应界。

配套算例只核对正文注明的步骤。推导的适用条件、使用的前人成果和未解部分以正文为准。

## 31 December 2026, evening revision (UTC+8)

The reviewer asked for a genuine model bound. I rewrote the local even algebra using fields and bonds. I searched for a commutator witness with a telescoping boundary using a smoothed minimum eigenvalue and quasi-Newton optimization on five and six sites. A trial witness centered at 1.1 alone lost its margin at 1.2. I used two five-site witnesses, rounded the coefficients to integers in units of 1/10000, then checked positivity by exact leading minors at 1 and 1.18. Linear interpolation avoids an interval grid. I checked the sign of the unitary variation, the local overlap counts and the factor converting energy to response. The optimizer is unnecessary for verification.

Run python -IB -X utf8 check.py from this folder. [Output](check_output.txt). The redacted work summary does not include a full session trajectory.
