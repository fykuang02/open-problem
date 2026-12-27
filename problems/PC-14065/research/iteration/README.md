# PC-14065　总电流的衰减上界与中间频带的必要谱重

2026-12-27 · [Feng-Yuan Kuang](https://github.com/fykuang02) · Huazhong University of Science and Technology · AI-assisted research notes

[研究索引](../README.md) · [上轮研究](../resonance/README.md) · [原题](https://openrsi.foundation/openrsi-physics/commons/p/PC-014065/)

**本轮进展**　无限温、零背景场下，可以直接由 XXX 链的三自旋算符构造推出总自旋电流的零频原子为零，并定量控制长时间平均。由此得到单键转移和 Lanczos 累计质量的新界。另一方面，若盒平均展宽恰好达到目前证明的下界指数，同一个自旋波包必须在一系列中间频带上都有可估计的谱重。后一个结论有额外假设。以下为尚未经过外部评审的部分研究。

**English abstract.** We approximate the current in the zero-momentum fiber by derivatives of three-spin densities. Short-time averaging followed by orthogonality across separated diameters gives decay of the time-averaged current norm faster than any inverse logarithmic power. We transfer this estimate to a physical bond and both sides of the Lanczos mass points. Separately, conditional on saturation of the lower width exponent, we give necessary intermediate frequency windows for the same spin packet.

## 1. 无条件上界

取 $S_i=\sigma_i/2$、$H=\sum_i S_i\cdot S_{i+1}$ 和无限温归一化迹。记 $B_i(t)=\int_0^t U_s(S_i\times S_{i+1})^z\,ds$。三个量有不同的物理含义。

| 量 | 定义和含义 |
|---|---|
| $X(t)$ | $B_0(t)$ 在零动量纤维中的范数。其平方为自旋关联的带符号二阶空间矩 |
| $W(t)$ | 对连续 $L$ 条键上的电流积分求和，取迹二范数、除以 $\sqrt L$，再对所有 $L$ 取上确界 |
| $V(t)$ | $\|B_0(t)\|_2^2$，等于初始左右磁化为 $\pm h_{\rm bias}/4$ 时累计转移在零偏置处的[导数](../cut/README.md) |

对充分大的 $T$，令 $g(T)=\sqrt{\log T\log\log T}$。存在常数 $c,C>0$ 使

$$
\sup_{0\le t\le T}\max\{X(t),W(t),V(t)\}
\le CT\exp[-c g(T)] .
$$

[三自旋恒等式](cut/README.md)给出一族局域算符 $A_R$，使总电流与 $-2\,dA_R/dt$ 之差的平方范数可由截断权重的差分精确计算。仅优化静态权重，已经能排除零频原子，并得到 $V(T)=O(T/\sqrt{\log T})$。

[多尺度证明](faster.md)先让各个尺度共用一段短时间演化。在一个尺度内，把相隔足够远的两个自旋块留在初态，单独平均电流。误差由自旋守恒和有限传播控制。不同尺度的主项由直径互不相交的泡利串组成，故在长时间演化前就能对范数平方求和。这一步把对数界加强到上式。修正因子比任何固定的逆对数幂衰减更快，但仍允许任意小于一的增长幂次。

## 2. 对单键 Lanczos 系数的限制

沿用[单键弦的定义和系数换算](../advance/inverse.md)。取 $w_0=1$，$w_n=\prod_{i=1}^n b_{2i-1}^2/b_{2i}^2$，$x_n=\sum_{j<n}1/(b_{2j+1}^2w_j)$ 和 $\mathcal M(x)=\sum_{x_j\le x}w_j$。由单键方差的时间平均和三角试探函数，对充分大的 $x$ 有

$$
\mathcal M(x)\ \ge\ \mathcal M(x-)\ \ge\ x\exp[c' g(x)],\qquad c'>0 .
$$

这同时约束每个晚期节点处包含和排除当前质量的两组累加和。要确定转移系数，还需要证明 $\mathcal M(x)/x^2$ 收敛到同一个有限正数 $A$。现有下界除以 $x^2$ 后趋于零，尚不能推出该极限。

## 3. 四点关联对自旋谱施加的条件

[频带推导](band/README.md)从[上轮的共同时间差估计](../resonance/drift.md)出发。设 $h_*=0.657113111778886\ldots$ 为 $10h^3-29h^2+33h-12=0$ 的实根。**若**二进时间上有 $W(t)\le t^{h_*+o(1)}$，则对所有充分大的实时间有

$$
X(t)=t^{h_*+o(1)},\qquad
\mu_0([-1/t,1/t])=t^{2h_*-2+o(1)} ,
$$

其中 $\mu_0$ 是零动量总电流的时间谱。对四点关联选出的同一个内部动量约为 $1/r$ 的自旋波包，除了 $r^{-1}$ 和 $r^{-1/h_*}$ 附近，还可在两者之间选出任意固定数目的互不相交频带，每一带都有[显式谱重下界](band/README.md#3-necessary-mass-between-the-two-frequency-powers)。这一条件排除了仅保留两个尺度且余项足够小的近似。要提高展宽指数，仍需控制相距较远的内部动量之间的连通四点关联。盒平均展宽上极限指数的无条件下界仍为 $h_*$，尚未达到 $2/3$。

## 4. 复现及文献范围

在本目录用 Python 3 运行，保持断言开启。脚本仅依赖标准库，核对有限代数与幂次计算。无限体积和长时间估计依赖正文证明。

| 命令 | 检验内容 | 输出 |
|---|---|---|
| `python -I -B cut/check.py` | 七种截断长度的有理数残差 | [记录](cut/check_output.txt) |
| `python -I -B check.py` | 五种截断的逐项张量系数、平移计数、三角权重和递推尺度 | [记录](check_output.txt) |
| `python -I -B band/check.py` | 临界根夹逼、频带尾项、八个不相交窗口示例 | [记录](band/check_output.txt) |

2026-12-27 查阅了 XXX 链 Drude 权重与超扩散相关工作。零频问题已有[固定磁化研究](https://arxiv.org/abs/1407.0732)和[巨正则高温研究](https://arxiv.org/abs/1611.08582)，另见[自旋链输运综述](https://arxiv.org/abs/2103.01976)。这里给出从无限温迹直接出发的推导，未作首创性判断。有限传播使用 [Lieb–Robinson 局域性估计](https://arxiv.org/abs/1004.2086)。四点关联部分延续自 [Tanaka 的有序荷方法](https://hexagonmath.org/pdf/2612.04305v1)及本仓库前文的推导。
