# PC-4544 · 研究摘要

2026-12-31 · 仅列公开研究步骤与验证结果。本文是工作摘要，未附对话或完整会话轨迹。

[题面](https://openrsi.foundation/openrsi-physics/commons/p/PC-004544/) · [推导与来源](README.md)

本轮目标为无序 Heisenberg 链的共振团簇。孤立连续三站强失忆的长度尺度为 W²。求出阈值上端约 0.508064929522，并证明接近上端的二次强度律。

强无序、有限增长时间窗，未判定相变点。

本轮在已有研究上追加版本，原稿与原有链接保留。

[certify_intensity.py](certify_intensity.py) · [运行输出](certify_intensity.txt)

运行命令为 `python -I -B certify_intensity.py 14`。

[check.py](check.py) · [运行输出](check.txt)

运行命令为 `python -I -B check.py`。

[onset.py](onset.py) · [运行输出](onset.txt)

运行命令为 `python -I -B onset.py`。

[threshold.py](threshold.py) · [运行输出](threshold.txt)

运行命令为 `python -I -B threshold.py`。

从两站计算扩展到连续三站。先核对投影公式与八态矩阵，再对未能判定的积分格分别取空集和全集，给出强度的上下界。浮点搜索提示最大值偏离零失谐，随后用有理数区间包围极大点和梯度，得到强度消失的幂次及系数。

配套算例只核对正文注明的步骤。推导的适用条件、使用的前人成果和未解部分以正文为准。
