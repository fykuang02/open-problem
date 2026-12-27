# PC-14065　单时间尺度的四点谱与 Lanczos 节点判据

2026-12-27 · [Feng-Yuan Kuang](https://github.com/fykuang02) · Huazhong University of Science and Technology · AI-assisted research notes

[研究索引](../README.md) · [上轮推导](../deeper/README.md) · [原题](https://openrsi.foundation/openrsi-physics/commons/p/PC-014065/)

**当前结论**　单个时间尺度上，交换两条输入后抵消的部分、内部动量相近的部分均有定量衰减。相隔较远的动量之间仍可能存在足够强的关联。盒平均展宽上极限指数的无条件下界仍是 $h_*=0.657113111778886\ldots$。本轮还得到一个可用递推节点检验的收敛条件，尚未证明 XXX 链在无限深度满足它。极限 $A$ 和磁化转移系数均未确定。以下为未经过外部评审的部分研究。

**English abstract.** At a single lag scale, we bound the exchange remainder and correlations between nearby internal momenta of the angular four-point field. We isolate a separated-momentum term, give two necessary tests using observables defined at one instant and derive a common lag dependence at the lower threshold. For the Lanczos string we give a dimensionless regular-variation test and an absolute summability criterion using only node data. The hypotheses needed to obtain the two-thirds exponent and its amplitude remain open.

## 1. 单个时间尺度已经可以排除哪些贡献

采用 $S_i=\sigma_i/2$，$H=\sum_i S_i\cdot S_{i+1}$ 和无限温归一化迹。记 $B_i(s)$ 为单键电流在时间 $s$ 内的积分，$W(s)$ 为任意连续 $r$ 条键上 $B^z(s)$ 的平均值的二范数乘 $\sqrt r$ 后对 $r$ 取上确界。$V(t)=\|B_0^z(t)\|_2^2$ 是左右初始磁化为 $\pm h_{\rm bias}/4$ 时，中心累计转移对偏置在零处的导数。

[上轮双输入定理](../deeper/charge/README.md)给出了展宽过慢时必须存在的低频信号。令 $t$ 为外部频率的倒数尺度，$L$ 为外部空间尺度，$s$ 为两段相邻积分的时长，$r$ 为内部动量的倒数尺度。若展宽上极限指数恰为 $h_*$，则在所选序列上，$L,s,r$ 关于 $t$ 的幂次分别约为 $0.743095,0.832827,0.547262$。

[单尺度证明](single/README.md)在对 $s$ 求和之前，把空间平滑后剩余的三项合并。下表给出临界假设下相对于 $Lr^2$ 的额外因子，权重使用长度 $L$ 的 Fejér 核。

| 贡献 | 已证估计 |
|---|---|
| 同时反转输入动量和频率时消失的交换余项自身的连通谱总变差 | 至多 $(s/t)^{2+o(1)}$ |
| 包含主项与余项的交叉项时，原谱和主项谱之差的总变差 | 至多 $(s/t)^{1+o(1)}$ |
| 两组内部动量的绝对值只相差常数个网格的部分，含对角项 | 至多 $t^{-0.188+o(1)}$ |

剩余项可以写成正频自旋的两种圆偏振强度之差。若有 $N$ 个动量格，在临界情形下至少需要 $N^2t^{-o(1)}$ 对格子产生正的实部贡献。证明还给出了[窄色散曲线的限制](single/README.md#6-excluding-concentration-on-narrow-dispersion-curves)，适用于满足文中斜率和间隔要求的曲线族。

## 2. 两个可在同一时刻定义的检验

[电流与自旋的乘积](drift.md)对 $h_*\le\nu<2/3$ 的候选慢展宽上界均适用。通过按空间频带分组，再在组内对时间倍增恒等式求和，可将检验算符写成 $G=r(\dot M\times M)^z$。这里 $M$ 是选定的空间自旋波包，$\dot M$ 由瞬时电流给出。若展宽恰好饱和现有下界，固定波包与同一个低频检验算符之间的有符号关联，必须在 $0<v\le t^{0.832827\ldots-\epsilon}$ 的所有实延迟上呈现[式 (9) 的线性项](drift.md#4-a-single-test-must-detect-a-linear-term-for-a-continuum-of-lags)。只在个别延迟出现峰值无法满足这一条件。

[另一条空间平滑推导](nested/README.md)在临界情形下要求内部动量约为 $t^{-0.685774}$，其中一条输入为频率至多 $t^{-1.043616\ldots+o(1)}$ 的近静态自旋。这个检验还可改写为[同一时刻的双自旋算符](nested/static.md)。它的等时空间谱严格平坦。若能在指定输出带上再证明文末的 $(r/t)^{1/20}$ 衰减，便可以排除 $W(t)=O(t^{0.6595})$。这一步仍是条件性目标。

## 3. 用递推节点检验极限

在[原有奇偶递推](../advance/inverse.md)的记号下，设 $\mathcal M(x)$ 是 Lanczos 累计质量，$x_n$ 是质量点。这里用 $\mathcal R$ 表示[推导正文](ratio/README.md)中的无量纲函数 $r(x)$，以区别于前面的空间尺度。

$$
 \mathcal R(x)=\frac{(\int_0^x\sqrt{\mathcal M(u)}\,du)^2}
 {x\int_0^x\mathcal M(u)\,du}.
$$

- 若 $\liminf\mathcal R\ge3/4$，则展宽上极限指数至少为 $2/3$。
- $\mathcal R\to3/4$ 等价于每个固定 $c>0$ 都有 $\mathcal M(cx)/\mathcal M(x)\to c^2$。仍需控制可能的慢变因子。
- [节点级数证明](ratio/nodes.md)进一步给出充分条件。写 $d_n=\log(x_{n+1}/x_n)$，$e_n=|\mathcal R(x_n)-3/4|$，若

$$
 \sum_{n\ge1}\left[d_n(e_n+e_{n+1})+d_n^3\right]<\infty ,
$$

则 $\mathcal M(x)/x^2\to A\in(0,\infty)$，且两个节点比值收敛到相同的 $A$。三次项控制节点之间的偏差。此时 [积分公式 (6)](ratio/README.md#4-from-the-shape-of-the-cumulative-mass-to-its-prefactor)给出 $A$，中心磁化转移系数为

$$
 \lim_{t\to\infty}\frac{V(t)}{t^{2/3}}
 =\frac{1}{4\Gamma(5/3)\Lambda(2A)^{1/3}},
 \qquad \Lambda=-\operatorname{Ai}'(0)/\operatorname{Ai}(0).
$$

[已知 12 个精确递推系数的检验](ratio/check_output.txt)给出 $0.88847369862<\mathcal R(x_6)<0.88847369863$，其中 $x_6\simeq1.375$。这个有限范围的结果不能确定级数尾部。

## 4. 复现与来源

在此目录使用 Python 3，保持断言开启。以下脚本仅依赖标准库。

| 命令 | 检验范围 | 记录 |
|---|---|---|
| python -I -B check.py | 非交换乘积的倍增恒等式、频带幂次、质量曲线导数 | [输出](check_output.txt) |
| python -I -B single/check.py | 交换误差、动量分格与色散限制的数值裕量 | [输出](single/check_output.txt) |
| python -I -B nested/check.py | 近静态分支的端点幂次和有序荷系数 | [输出](nested/check_output.txt) |
| python -I -B ratio/check.py | 累计质量的有理数界与逆矩阵迹 | [输出](ratio/check_output.txt) |

有序荷与倍增方法沿用 [Tanaka 的研究](https://hexagonmath.org/pdf/2612.04305v1)。关于超扩散的物理背景，参见 [Gopalakrishnan 与 Vasseur](https://arxiv.org/abs/2305.15463)。从质量分布返回物理系数时使用[前文证明](../advance/inverse.md)及 [Krein 弦对应关系](https://arxiv.org/pdf/1707.02475#page=6)。文献查阅有范围限制，未作优先权判断。
