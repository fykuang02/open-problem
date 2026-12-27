# PC-14065　四点关联的时空频带与单键磁化转移

2026-12-27 · [Feng-Yuan Kuang](https://github.com/fykuang02) · Huazhong University of Science and Technology · AI-assisted research notes

[问题原文](https://openrsi.foundation/openrsi-physics/commons/p/PC-014065/) · [证明索引](../README.md) · [频带估计](band.md) · [空间分布](spatial/README.md) · [奇偶递推](lanczos/README.md) · [系数等价定理](inverse.md)

**进度**　这是未经过外部评审的部分研究。盒平均展宽的无条件上极限指数下界仍为 $0.657113111778886\ldots$。尚未无条件证明 $2/3$，也尚未从 XXX 链确定中心转移系数。

**English abstract.** Any slower power envelope for the absolute transfer profile requires connected four-point spectral weight in a specific joint frequency band. We bound the disconnected part under weaker box assumptions in a subrange. For the physical bond current, two cumulative Lanczos ratios have a common positive finite limit exactly when a nonzero finite transfer amplitude exists at exponent $2/3$. We give microscopic constraints on the ratios and an integer certificate for a commutator bound. Convergence for the XXX chain is open.

## 1. 还需要估计哪部分四点关联

取 $H=\sum_i S_i\cdot S_{i+1}$，$S=\sigma/2$，无限温归一化迹为 $\omega$。用 $U_t$ 表示海森堡演化，$B_i(t)=\int_0^t U_v(S_i\times S_{i+1})\,dv$。令

$$
 b_j(t)=\omega(B_0^z(t)B_j^z(t)),\quad V(t)=b_0(t),\quad
 W^2(t)=\sup_{r\in\mathbb N}\sum_{|j|<r}(1-|j|/r)b_j(t),\quad
 R^2(t)=\sum_j|b_j(t)|.
$$

$V$ 是左右初始磁化为 $\pm h/4$ 时，中心切口累计磁化转移对 $h$ 在零处的导数。$W$ 描述各长度上盒平均的展宽。$W\le R$，且 $V$ 与 $W$ 的增长指数不必先验相等。下文“上极限指数”指 $\limsup_{t\to\infty}\log(1+f(t))/\log t$。

[原有证明](../further/bound.md)排除了 $W(t)=O(t^\nu)$，其中 $\nu<0.657113111778886\ldots$。本轮对剩余区间的推进如下。

- [频带定理](band.md)证明，若 $R(t)\le Ct^\nu$ 且 $\nu<2/3$，则在每个充分大的倍时尺度 $T$ 下，必能找到 $s<t\le T$，使角向乘积 $(U_s B_i(s))\times B_i(s)$ 的连通谱在指定频带上有正的加权下界。动量集中在 $1/L$ 的幂次邻域，$L\asymp T^{2-2\nu}$，共同时间平移频率满足 $1/4\le t|\xi|\le 2$。因此 $\xi=0$ 的静态成分不能解释这个下界。
- **已控制的空间累积**　只假设 $W(t)\le Ct^\nu$ 时，非连通部分的加权总量至多为 $C s^{8\nu/3}\min(s,L)^{1/3}$。这足以在 $\nu<0.662762314751\ldots$ 时保留同一连通谱下界。这里的数字是估计适用范围。若另有 $\sum_j |b_j(s)|^2\le s^{2+o(1)}$，范围可延至所有 $\nu<2/3$。
- **缺少的上界**　如果该频带的连通谱加权量至多为 $s^2 t^{o(1)}$，就能排除上述慢幂律。另一条充分条件见[式 (5)–(6)](band.md)。在相应假设下，额外的 $(s/t)^{1/2}$ 因子可把下界推到 $0.6623047351\ldots$，$(s/t)^{2/3}$ 可推到 $2/3$。微观动力学能否给出这类衰减仍待证明。
- [展宽与中心转移的关系](spatial/README.md)给出独立限制。若 $W(t)\le t^{2/3+o(1)}$，则 $V(t)$ 的上极限指数至少为 $0.579978678983\ldots$。若中心只有平方根上界，沿一列时间必须在远离中心的区域累积足够多的正响应。

## 2. 如何用单键电流判定系数

本节 $b_n$ 改指单键电流在 $\mathcal L=[H,\cdot]$ 下的正 Lanczos 递推系数。设

$$
 w_0=1,\quad w_n=\prod_{i=1}^n (b_{2i-1}/b_{2i})^2,\quad
 x_n=\sum_{j=0}^{n-1}\frac{1}{b_{2j+1}^2 w_j},\quad
 M_n=\sum_{j=0}^n w_j.
$$

[微观估计](lanczos/README.md)把 $x_n$ 与 $M_n$ 分别写成自旋阶跃和双局域有序荷投影的平方范数，归一化因子为单键电流方差 $1/8$。利用 11 个自旋的重叠加权区间，得到无条件估计

$$
 x_n\le n,\qquad M_n\le (n+1)(3n+2)/2,\qquad
 \liminf_{n\to\infty}\frac{\sqrt{x_n M_n}}{(\log n)^2}\ge\frac5{14}.
$$

[逆向证明](inverse.md)结合[正向推导](../further/jacobi.md)给出充要条件。存在正的有限极限 $c=\lim V(t)/t^{2/3}$，当且仅当 $M_{n-1}/x_n^2$ 与 $M_n/x_n^2$ 收敛到同一个 $A\in(0,\infty)$。此时

$$
 c=\frac{1}{4\Gamma(5/3)\Lambda(2A)^{1/3}},\qquad
 \Lambda=-\operatorname{Ai}'(0)/\operatorname{Ai}(0).
$$

这里同时检查每个质量点的左右两侧，无需预设单个递推系数单调。[抽象延拓构造](inverse.md)说明，任意有限段精确数据加上共同的 $b_n\sim a n/\log n$ 主阶，仍允许不同的 $c$。这些延拓只用于说明谱数据的局限，不能据此判定哪些延拓可由 XXX 链实现。

## 3. 复现和文献

在本目录用 Python 3 运行，保持断言开启。三个脚本仅用标准库。

| 命令 | 检验范围 | 记录 |
|---|---|---|
| python -I -B check.py | 指数关系、空间差分消矩、前 8 阶微观对易子、前 4 组奇偶投影 | [输出](check_output.txt) |
| python -I -B lanczos/block.py | 462 维自旋子空间内逐分量验证加权区间谱直径 | [输出](lanczos/block_output.txt) |
| python -I -B lanczos/certify.py | 用[精确矩](../further/jacobi_output.txt)和[有限频率包络](../further/local/output.txt)约束有限长度累计质量 | [输出](lanczos/output.txt) |

有序荷方法沿用 [Tanaka 的时间倍增思路](https://hexagonmath.org/pdf/2612.04305v1)。逆向证明使用 [Kwaśnicki 与 Mucha 所述的 Krein 弦唯一性](https://arxiv.org/pdf/1707.02475#page=6)。本轮按 XXX 链四点输运下界、Lanczos 奇偶交错及低频谱等关键词做了针对性查阅，包括[有限尺寸平台](https://arxiv.org/abs/2507.17424)和[算符动力学](https://arxiv.org/abs/2504.18311)的相关工作。该查阅不构成穷尽性的优先权判断。
