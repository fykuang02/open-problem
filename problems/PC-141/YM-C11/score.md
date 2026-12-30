# 从边缘分布的狄利克雷能量控制 Wilson 回路的正负两端

在边长 $L\ge3$ 的四维周期超立方体上，各边取 $SU(3)$ 的定义表示，反向边取逆。选任意一部分无向元方格 $Q$，相对于独立 Haar 概率测度赋予正比于 $\exp S$ 的权重，其中

$$
 S=2\alpha\sum_Q\operatorname{Re}\operatorname{Tr} U_Q,
 \qquad b=2\alpha>0,\qquad \tau(U)=\operatorname{Tr}(U)/3.
$$

设 $m\ge0$ 是每个保留面的 $\mathbb E\operatorname{Re}\tau(U_Q)$ 的共同上界。以下方法同时用于[下界中的删面回路](lower.md)和[上界中的多迹余项](upper.md)。

## 一、把多个迹归结为一个随机矩阵的迹

对给定的有向回路 $C_1,\dots,C_s$，引入独立于格点变量、也彼此独立的 Haar 矩阵 $G_i$，令

$$
 Y=\prod_{i=1}^s G_i U_{C_i}G_i^\dagger,\qquad
 X=\mathbb E\operatorname{Re}\prod_i\tau(U_{C_i}).
$$

给定所有边，不可约性给出每个共轭因子的条件均值 $\tau(U_{C_i})I$。因此 $X=\mathbb E\operatorname{Re}\tau(Y)$，即使回路共用边也成立。同时左乘全部 $G_i$ 可见 $Y$ 的分布共轭不变。必有 $-1/2\le X\le1$，因为若本征相位为 $a,b,-a-b$，令 $z=|\cos((a+b)/2)|$，则实迹至少为 $-2z+2z^2-1\ge-3/2$。

选取若干条在**全部回路合计恰好出现一次**的物理边，至少取一条，计数时不分正反向。对反向遍历的选中边用取逆变换变量。固定其他变量，把任何一条选中边换成 $Y$ 都保持 Haar 测度。在紧群上积分其余变量，得到 $Y$ 相对于 Haar 测度的光滑正密度 $h$。

## 二、沿拼接后的矩阵乘积求导

取无迹厄米生成元，满足 $\operatorname{Tr}(T_aT_b)=\delta_{ab}/2$，因而 $\sum_a T_a^2=4I/3$。令 $\partial_a$ 表示左乘 $\exp(itT_a)$ 的导数，$\Delta=\sum_a\partial_a^2$。为选中边分配正权重 $w_j$，总和为 $W$。令 $P_j$ 表示 $Y$ 中该边之前的全部矩阵乘积，包含辅助矩阵。定义向量场

$$D_a U_j=w_jP_j^\dagger iT_aP_jU_j,$$

其余边与所有 $G_i$ 保持不动。每个系数均不含该边自身，故 $D_a$ 相对于乘积 Haar 测度散度为零。乘积法则给出 $D_aP_j=(\sum_{k<j}w_k)iT_aP_j$，从而 $D_a(P_j^\dagger iT_aP_j)=0$，并有 $D_af(Y)=W(\partial_a f)(Y)$。

对任意光滑测试函数分部积分得 $\partial_a\log h(Y)=\mathbb E[D_aS\mid Y]/W$。由条件 Jensen 不等式及再次分部积分，

$$
 {\cal E}(h)=\langle\sqrt h,-\Delta\sqrt h\rangle
 \le\frac{\mathbb E\sum_a(D_a S)^2}{4W^2}
 =-\frac{\mathbb E\sum_a D_a^2S}{4W^2}.                         \tag{1}
$$

记 $J_Q$ 为面 $Q$ 上选中的边。式 (1) 最右分子中，同一条边两次求导的贡献至多为 $8\alpha m w_j^2$。不同两边的交叉项至多为 $16\alpha w_jw_k$。事实上，两次插入生成元时，迹中其余矩阵都是酉矩阵，故对生成元指标求和的绝对值由 Hilbert–Schmidt 柯西不等式控制在 $\sum_a\operatorname{Tr}T_a^2=4$ 以内。再计两种求导次序以及 $2\alpha$ 即得。反向取逆也保持此估计。

若一张面沿同一条回路有连续的公共弧段，且弧段不跨该回路选定的起点，就可沿弧段定向该面。第 $j$ 至 $k$ 条边的乘积是 $P_j^\dagger P_{k+1}$，这里第二个乘积取到第 $k$ 条边为止。求导等于左插入 $(\sum_{i=j}^k w_i)P_j^\dagger iT_aP_j$，未选中的边取权重零。二次求导后，这段贡献至多是 $8\alpha m(\sum_{i=j}^k w_i)^2$。该恒等式也适用于把一整圈元方格作为一段。只计算某一对的混合系数时，可将其余权重置零，故同面上还有其他选中边也无妨。若两边跨起点，除非按整圈处理，仍保留粗界。

综上，

$$
 {\cal E}(h)\le\frac{2\alpha}{W^2}
 \sum_Q\left[m\sum_{j\in J_Q}w_j^2+
 2\sum_{j<k\in J_Q}c_{Q,jk}w_jw_k\right].                       \tag{2}
$$

连续弧段中符合条件的边对可取 $c=m$，其余取 $c=1$。设 $R_j=m\,\#\{Q:j\in J_Q\}+\sum_{Q\ni j}\sum_{k\in J_Q\setminus\{j\}}c_{Q,jk}$。应用 $2w_jw_k\le w_j^2+w_k^2$ 后，若各 $R_j>0$，取 $w_j=1/R_j$ 得

$$
 {\cal E}(h)\le 2\alpha\bigg/\sum_j R_j^{-1}.                   \tag{3}
$$

## 三、两个符号分别作整数验证

在类函数的标准正交特征标基中，乘以 $\operatorname{Re}\tau$ 对应 $A/6$。邻接矩阵 $A$ 对非负 Dynkin 标号对分别加
$(1,0),(-1,1),(0,-1),(0,1),(1,-1),(-1,0)$，略去不合法标号。$-\Delta$ 为对角矩阵 $C_{ij}=(i^2+ij+j^2+3i+3j)/3$。这是上述归一化下的基本及共轭基本表示张量积分解与二次 Casimir 公式，也见 Alramadan 的[附录 A](https://github.com/mamdouh-xtam/ym-c11-su3-plaquette/blob/17ac7558854fb8fbd61c36cf435790361843bd3f/submission/A-cut.md) 和[附录 C](https://github.com/mamdouh-xtam/ym-c11-su3-plaquette/blob/17ac7558854fb8fbd61c36cf435790361843bd3f/submission/C-frame.md)。

对两个符号 $\epsilon=\pm1$ 和 [spectrum.py](spectrum.py) 的每行 $(t,a_+,a_-)$，取 $T=t/1000$、$a=a_\epsilon/10^6$，验证二次型不等式

$$\epsilon A/6\le aI+TC.                                         \tag{4}$$

保留次数 $i+j\le9$ 的全部 55 个标号。在每条越过截断边界的边和每条外部边上用 $2|xy|\le |x|^2+|y|^2$，两个端点各计 $1/6$。外部每点总计至多为 1，同时 $C_{ij}\ge(i+j)^2/4+i+j\ge35$ 且 $a+35T\ge1$。内部从 $aI+TC-\epsilon A/6$ 的对角线扣除越界边费用，再乘 $6\cdot10^6$ 得整数矩阵。无分数对称消元逐个核实顺序主子式严格为正且每次整除无余数。主元递推由连续作 Schur 补得到。于是式 (4) 先在有限和上成立，再由截断推广到二次型定义域。

由于 $\sqrt h$ 是单位范数的类函数，得到

$$\epsilon X\le a+T{\cal E}(h).                                  \tag{5}$$

负号情形独立核验，内部矩阵保留实际符号。浮点特征值仅用于寻找候选截距。
