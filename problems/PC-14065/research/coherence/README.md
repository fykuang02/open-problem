# PC-14065　远距动量关联与单键 Lanczos 累计量的幂次界

2026-12-27 · [Feng-Yuan Kuang](https://github.com/fykuang02) · Huazhong University of Science and Technology · AI-assisted research notes

[研究索引](../README.md) · [上轮结果](../iteration/README.md) · [原题](https://openrsi.foundation/openrsi-physics/commons/p/PC-014065/)

**结论**　对相距较远的两组内部动量，快速振荡的加权连通关联可以压低一个幂次。缓慢变化的同号贡献仍可能累加，展宽上极限指数的无条件下界仍为 $0.657113111778886\ldots$。另一条独立推导给出展宽和单键转移的无条件次线性幂次上界，并将 Lanczos 累计质量下界提高到 $c x^{1+2\epsilon}$，其中 $\epsilon>0$。这些是待外部复核的部分研究，尚未求得 $A$ 或磁化转移系数。

**English abstract.** A spatial separation dual to internal momentum permits a short-time Wick comparison. We obtain cancellation for differences of weights in the separated four-spin spectrum. At saturation of the lower width threshold, many contiguous runs of momentum cells would have to carry a coherent response. Independently, recursive replacement of the current tensor gives a power upper bound on transport and a power lower bound on the physical Lanczos string mass. The two-thirds law remains open.

## 1. 远距动量项中哪些可以控制

采用 $H=\sum_i S_i\cdot S_{i+1}$、$S_i=\sigma_i/2$ 和无限温归一化迹。记单键积分电流为 $B_i(t)$，并使用

$$
 W(t)=\sup_{L\ge1}\frac{1}{\sqrt L}\left\|\sum_{i=1}^L B_i^z(t)\right\|_2,
 \qquad V(t)=\|B_0^z(t)\|_2^2 .
$$

这里 $V(t)$ 等于左右初始磁化为 $\pm h_{\rm bias}/4$ 时，累计转移在零偏置处的[导数](../cut/README.md)。

[振荡权重估计](oscillation.md)研究[上轮的瞬时检验](../resonance/drift.md)。把输入动量 $|q|\asymp 1/r$ 划成宽度 $1/d$ 的格子，记 $N=d/r$。令 $C_{jl}$ 为两个格子的瞬时角向算符在指定低频、低动量输出带上的连通协方差。检验假设为 $W(v)\le C v^\nu$，其中 $1/2<\nu\le2/3$。在正文第 2 节的尺度条件下，令 $\mathcal S=r^{2\nu-1}/L$，对任意模不超过一的权重，

$$
 \left|\sum_{|j-l|>B} \overline{(a_j-a_{j-1})}\, b_l C_{jl}\right|
 \le \mathcal S\,r^{o(1)}
 \left[N^{-(1-\nu)}+(1+B)N^{-2(1-\nu)}\right].
$$

例如去掉相距不足 $N^{0.01}$ 格的项后，交替正负的权重仍有幂次衰减。证明中把内部动量权重转换成实空间位移。位移充分大时，在短时间内四个算符的支撑只能两两相交，因而可用两点函数控制短时间平均。再利用低频投影保留该估计。这个步骤没有假定长时间高斯分解。

**仍需控制的部分**是权重缓慢变化时的同号累加。上式不能直接用于全部权重取一的情形，也不能给出全部远距协方差绝对值之和的衰减。

## 2. 如果展宽停在现有下界，会出现什么信号

假设二进时间上 $W(t)\le t^{h+o(1)}$，其中 $h=0.657113111778886\ldots$。以下三条都是必要条件。

- [连续动量格](oscillation.md#3-consecutive-cells-under-saturation)　取 $d=r^{1.15}$，在 $O(N)$ 个格子内，必须有至少 $(N/K)r^{-o(1)}$ 个互不重叠的连续区间，每段有 $K=\lfloor N^{1/3}\rfloor$ 格。在延迟 $d$ 处，同一个检验算符在段内每格的响应都为正。去掉距离不超过 $N^{0.01}$ 格的配对后，每段仍须保留式 (7) 的正连通贡献。
- [长时间差与稀疏子集](cells/README.md)　另一组至少 $Nr^{-o(1)}$ 个格子，在从零到 $r^{1/h-o(1)}$ 的整个正延迟范围内保持同号斜率。在接近上端时，这组格子中的任一幂次规模子集都须保留可量化的远距连通关联。该组无需与前述连续区间完全相同。
- [单个电流算符中的空隙](gap/README.md)　选取正文给出的三角时间平均。其泡利展开中，原点附近恰有一个非平凡字母、其余字母集中在距离至少约 $r^{1.1}$ 的窄区间内的项，必须占至少 $r^{-0.04713394-o(1)}$ 的平方范数。若能把这部分压低到更小的幂次，就能排除下界饱和。

## 3. 独立的无条件幂次界

[三自旋递归替换](ratio/README.md)只用 XXX 微观对易关系和无限温迹。先用局部三自旋算符的导数近似电流。当导数落在旁边的自旋上时，由连续性方程又产生一个电流，仍可在较短尺度做同样的替换。对全部位置差分求和的加权范数使估计常数不随自旋个数增加。由此得到某个 $\epsilon>0$ 及常数 $c,C>0$，使充分大尺度上

$$
 \sup_{0\le v\le T}\max\{W(v),V(v)\}\le C T^{1/(1+\epsilon)},\qquad
 \mathcal M(x)\ge \mathcal M(x-)\ge c x^{1+2\epsilon}.
$$

这里 $\mathcal M$ 是由单键电流生成的 [Lanczos 质量函数](../advance/inverse.md)。这比[上轮的次幂修正](../iteration/faster.md)强。证明没有优化 $\epsilon$，它可能很小。第一式约束增长上限。第二式对每个充分晚的质量节点左右两侧都成立。

## 4. 能否由奇偶递推给出系数

[奇偶累积偏差与离散度](parity.md)证明，令 $w_i=\prod_{j=1}^i b_{2j-1}^2/b_{2j}^2$、$p_i=b_{2i+1}w_i$、$z_n=\sum_{i<n}1/b_{2i+1}$，则

$$
 \max_{j<n} \log(p_j/b_1)
 \ge \frac{\epsilon}{1+\epsilon}\log z_n-O(1).
$$

因此累积偏差的历史最大值必须增长。要得到有限正的 $A$，仍要证明 $\mathcal M(x_n-)/x_n^2$ 和 $\mathcal M(x_n)/x_n^2$ 同趋于 $A$。本轮给出新的必要条件 $\liminf x_n\mathcal M(x_n-)/z_n^2\ge9/8$，以及允许局部奇偶乘积持续振荡的充分条件。若文中定义的两个平均值 $P,Q$ 存在并满足网格条件，就有 $A=P/(3Q^2)$，从而按[单键变换公式](../advance/inverse.md)得到磁化转移系数。

[前 12 个精确递推系数](../further/jacobi_output.txt)在第 6 个节点给出左右比值约 $3.71681$ 和 $4.24795$，离散度约 $1.08097$。这些有限值无法判定无穷深度的极限。文中 $A=8/9$ 仅属于构造的振荡例子。

## 5. 复现与来源

在本目录用 Python 3 运行下列脚本，保留断言，并保持仓库相对路径。仅使用标准库。

| 命令 | 检验范围 | 输出 |
|---|---|---|
| `python -I -B check.py` | 连续区间的幂次余量、离散分部求和、六个 Lanczos 节点的有理数界 | [记录](check_output.txt) |
| `python -I -B cells/check.py` | 各延迟尺度、频率尾项和格子计数 | [记录](cells/check_output.txt) |
| `python -I -B gap/check.py` | 三角滤波和空隙投影的幂次 | [记录](gap/check_output.txt) |
| `python -I -B ratio/check.py` | 七组有理数泡利展开，含一至六个位置、不同电流位置和位置差分 | [记录](ratio/check_output.txt) |

本轮查阅了 [Tanaka 的正二阶矩下界](https://hexagonmath.org/pdf/2612.04305v1)、[非阿贝尔自旋输运综述](https://arxiv.org/abs/2305.15463)和[近守恒量与 Drude 权重](https://arxiv.org/abs/1111.3830)。局域化沿用 [Lieb–Robinson 估计](https://arxiv.org/abs/1004.2086)。文献查阅有范围限制，未判断优先权。脚本核对有限代数和尺度，不替代无穷体积或渐近证明。
