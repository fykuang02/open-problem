# PC-14065　低频四点谱与单键磁化转移

2026-12-27 · [Feng-Yuan Kuang](https://github.com/fykuang02) · Huazhong University of Science and Technology · AI-assisted research notes

[研究索引](../README.md) · [前一轮定义与结论](../advance/README.md) · [问题原文](https://openrsi.foundation/openrsi-physics/commons/p/PC-014065/)

**结论范围**　无条件的盒平均展宽上极限指数下界仍为 $h=0.657113111778886\ldots$。这次证明了包含跨尺度项的连通四点谱在指定区域的衰减，进一步定位了单独尺度上还缺少的估计。尚未无条件证明 $2/3$，也未证明实际 XXX 链的两个 Lanczos 累积比值收敛到同一个正有限数。以下是未经外部评审的研究笔记。

**English abstract.** Under a putative width envelope we obtain low-frequency decay for the connected spectrum of a sum over doubling scales, including cross correlations. Near the current lower threshold we localize both input legs of a necessary four-point contribution. The clipped pairing then constrains the physical bond spectrum at every sufficiently small frequency cutoff. Independently, the XXX commutator product estimate gives a growing time interval on which finite Jacobi matrices recover the transfer with a certified error. The width exponent and the transfer amplitude remain open.

## 1. 哪一部分时间衰减已经得到

采用 $H=\sum_i S_i\cdot S_{i+1}$，$S_i=\sigma_i/2$，无限温归一化迹和海森堡演化 $U_t$。用 $B_i(s)$ 表示从零到 $s$ 的单键积分自旋流。$W(s)$ 是任意连续 $r$ 条键上 $B^z(s)$ 的平均值的二范数乘 $\sqrt r$，再对 $r$ 取上确界。$V(s)=\|B_0^z(s)\|_2^2$ 是左右初始磁化为 $\pm h_{\rm bias}/4$ 时，中心累计磁化转移对偏置在零处的导数。

[跨尺度谱衰减证明](multiscale/README.md)研究固定算符

$$
 Y_i=\sum_{s=1,2,4,\ldots}\frac{[(U_sB_i(s))\times B_i(s)]^z}{2s}.
$$

设 $W(s)\le Cs^\nu$ 在倍时时刻成立，$0.657\le\nu\le 2/3$，$t^\nu\le L\le t$。令 $\Phi_L$ 为长度 $L$ 的 Fejér 核。计入所有跨尺度关联并扣除非连通项后，连通谱的总变差满足

$$
 \int_{|\xi|\le2/t}\min(1,L^2k^2)\Phi_L(k)\,d|\Sigma_Y^{\rm conn}|
 \ \lesssim_{\log}\ L^{2\nu-1}(L/t)^{2\rho},
 \qquad
 \rho=1-\nu-\frac{4(1-\nu)^2}{1+3\nu-2\nu^2}.
$$

这里允许固定次幂的对数因子。$k$ 与 $\xi$ 分别对应空间平移和整个算符的时间平移。在 $\nu=2/3$ 时新增的衰减因子为 $(L/t)^{14/57}$。相应的外部空间尺度上限从 $\log_t L=4/5$ 降到 $62/81$（按端点极限理解）。该估计仍允许不同时间尺度之间相互抵消，不能拆开用到每个四点项。

[双输入频带证明](charge/README.md)进一步表明，若展宽的上极限指数恰为现有下界 $h$，在消去可望远镜求和的部分后，剩余三种乘积中至少一种必须有两个近乎反向的输入。用外部频率倒数 $t$ 表示，在选出的序列上

$$
 |q_1|,|q_2|=t^{-0.5472617340\ldots+o(1)},\qquad
 |\omega_1|,|\omega_2|=t^{-0.8328272929\ldots+o(1)}.
$$

精确幂次见证明中的 $\delta$ 和 $\delta/h$。在临界处，这一小范围内额外获得任意固定正幂的时间衰减就能排除临界慢包络。再向 $2/3$ 推进需要相应区间上的一致估计。

## 2. 四点谱对中心转移的约束

[由输入频带推到单键谱](bridge.md)利用截断后有界的检验算符，把四点配对的下界转为至少一条输入腿的二范数下界。选择外部时间使该腿的频率低于指定的 $1/T$，即可避开真实时间转移核的非零频率零点。

| 展宽假设 | 单键转移 $V(T)$ | 累积质量 $\mathcal M(x)$ |
|---|---|---|
| 上极限指数恰为 $h$ | 所有大时间均为 $T^{h+o(1)}$ | $x^{2/h-1+o(1)}$，幂次约为 $2.043616$ |
| 上极限指数至多 $0.6572$ | 所有大时间至少 $T^{0.6060889-o(1)}$ | 上极限指数至多 $2.159048$ |
| 上极限指数至多 $2/3$ | 所有大时间至少 $T^{2/9-o(1)}$，每个充分大的倍时区间有正比例时刻达到任意固定的 $6/11$ 以下幂次 | 下极限指数至少 $2$，上极限指数至多 $8/3$ |

第三行还用到[有限时间窗二择一证明](parity/README.md)。沿用[上一轮充要条件](../advance/inverse.md)，若 $\mathcal M(x)/x^2\to A\in(0,\infty)$，则中心转移系数为

$$
 c=\frac{1}{4\Gamma(5/3)\Lambda(2A)^{1/3}},\qquad
 \Lambda=-\operatorname{Ai}'(0)/\operatorname{Ai}(0).
$$

反向也成立。即使证明了 $\mathcal M(x)=x^{2+o(1)}$，还需要控制前因子才能确定 $A$。若 $C=\limsup W(t)/t^{2/3}$ 正且有限，且 $c$ 存在，时间平均给出 $c\le\sqrt{80/189}\,C$。

## 3. 直接计算真实时间的转移

[有限 Lanczos 矩阵证明](return/README.md)使用单键电流生成的前 $N$ 维 Jacobi 矩阵。任取固定 $0<\kappa<5/7$，在 $0\le t\le\kappa(\log N)^2$ 上，随 $N$ 增大，有限矩阵给出的 $V_N(t)$ 一致逼近无限链的 $V(t)$，误差比任何逆幂都小。偶数维时可用奇数坐标上的自旋阶跃投影计算。若在这些时间上能证明归一化的有限矩阵结果收敛，就能反推出 $A$。

对于目前已知的 12 个精确系数，另用有限阶插值余项得到 $0.3862417838\le V(3)\le0.3862419179$。这项无条件检验只覆盖有限时间，无法据此选定长时间系数。

## 4. 复现与来源

在本目录使用 Python 3，保持断言开启。脚本只使用标准库。

| 命令 | 检验内容 | 记录 |
|---|---|---|
| python -I -B check.py | 双输入与单键谱的幂次、临界根 | [输出](check_output.txt) |
| python -I -B multiscale/check.py | 跨尺度衰减的指数平衡 | [输出](multiscale/check_output.txt) |
| python -I -B parity/check.py | 有限时间窗的端点、时间平均常数 | [输出](parity/check_output.txt) |
| python -I -B return/check.py | 奇数坐标逆矩阵恒等式及有限时间有理数区间 | [输出](return/check_output.txt) |

有序荷和倍时方法的起点是 [Tanaka 的工作](https://hexagonmath.org/pdf/2612.04305v1)。有关非均匀 Jacobi 链中的往返传播，见 [Matsuura 等的研究](https://arxiv.org/pdf/2608.27399#page=3)。本轮按 XXX 输运下界、Krylov 截断和 Lanczos 低频交错等主题查阅了相关资料，未做穷尽性优先权调查。
