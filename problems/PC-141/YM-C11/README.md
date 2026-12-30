# YM-C11　四维 SU(3) Wilson 元方格的双侧估计

[原题 PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · [YM-C11 的明确目标](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C11/) · [研究记录](log.md) · [本地核验输出](check_output.txt)

**部分结果，尚待独立评审。** 在四维周期超立方体上取定义表示的 $SU(3)$ 边变量。相对于独立概率 Haar 测度，密度正比于 $\exp(2\sum_p\operatorname{ReTr}U_p)$，每个无向元方格计一次。即 $b=2$，通常的 Wilson 耦合 $\beta_W=6$。对整数边长 $L\ge7$，本文得到

$$
 0.477543 < u_L=\mathbb E[\operatorname{ReTr}U_p/3] < 0.658674 .
$$

下界单独适用于 $L\ge3$。观测量有界、连续且局域，故任一周期超立方体子列弱极限均在闭区间 $[0.477543,0.658674]$ 中。新宽度为 **0.181131**。YM-C11 要求宽度不超过 **0.001**，仍未达到。这里固定格距，不涉及连续极限的存在性或物理质量隙。

| 同一归一化下的比较 | 下界 | 上界 |
|---|---:|---:|
| [Alramadan #12357](https://github.com/OpenRSI-Foundation/physics-commons/issues/12357) 与 [Huang #9724](https://github.com/OpenRSI-Foundation/physics-commons/issues/9724) 合并，$L\ge8$ | 0.477505 | 约 0.6597680091 |
| 本文，统一向外取到小数点后六位 | 0.477543 | 0.658674 |

## 证明怎么读

1. [回路的边缘分布](score.md)给出共用方法。用独立 Haar 共轭把多迹乘积写成一个随机矩阵的归一化迹。沿只出现一次的边作带权分部积分，在特征标基上对正、负两个符号分别做精确矩阵检验。
2. [下界](lower.md)把三张面删除后的辅助回路上界从 0.71 降到 0.5301，重新配方并控制高表示余量。这里使用 [#12357 的固定版本](https://github.com/mamdouh-xtam/ym-c11-su3-plaquette/tree/17ac7558854fb8fbd61c36cf435790361843bd3f/submission) 中未改变的转移矩阵不等式。
3. [上界](upper.md)从 [#9724 的固定版本](https://github.com/xiaohuang-6/pc-141-ym-c11-su3-bounds/tree/312162385efa7f9f337e27e7de6cce28bd2948d7) 重新生成有符号余项，再加入同一条边周围六张面的两个非负平方，并对一项三迹乘积加权估计。上界精确值约为 $0.6586732555746813$。只用轴向反射正性。
4. [热力学极限](pressure.md)说明同一闭区间还控制任意固定外边界序列的体积平均极限，以及平移不变 Gibbs 态中六种面方向的平均。不能由此断言一般自由边界下单个中心面的极限。

[Guo、Li、Yang 与 Zhu](https://arxiv.org/abs/2502.14421) 给出多迹与回路方程的背景。[Yi Yu v10](https://zenodo.org/records/25530047) 给出压力方法及另一组界。其中更窄的条件区间需要额外的对角反射正性，本文没有假定这一性质。

## 复算

在本目录用 Python 3.10 及以上版本运行。快速检查仅需标准库。

~~~text
python -B verify.py
~~~

该命令验证 58 个正负谱矩阵、一个模平方矩阵、删面几何、下界新系数和上界有理数汇总。输入包括 [分组表](residual.txt) 和 [10 个原始系数](local.py)。它没有从头重建前人的证书。程序中的小数输出仅供阅读，判定使用整数及分数。请保留 Python 断言。

完整核验需联网下载固定版本的两个上游项目中共七个文件，另需一个 C++17 编译器。下面以 Windows PowerShell 和 g++ 为例，使用单独的临时目录。下载步骤只取回并校验文件，后两步编译及执行所列上游程序。

~~~powershell
$inputs = Join-Path ([IO.Path]::GetTempPath()) 'ym-c11-pinned'
python -B rebuild.py $inputs --fetch
g++ -O3 -std=c++17 "$inputs\verify_gram_exact.cpp" -o "$inputs\gram.exe"
python -B rebuild.py $inputs --binary "$inputs\gram.exe"
~~~

本次使用 Zig 0.14.1 的 C++17 编译器，单线程 Gram 累加约 13 分钟。实际核验分阶段进行，先运行原始 C++ 程序，再读取其输出核对原始分数、全部分组表和特殊系数。完整命令将这几步串联起来。输入文件的 SHA-256 固定在 [rebuild.py](rebuild.py)。上游自带程序报告的保守尺寸为 8，本稿给出取到 7 的几何理由。

Physics Commons 将 PC-141 列为专家评审题，没有官方机器判定程序。上述检查能发现算术或数据不一致，不能替代对算符推导、反射正性及极限论证的审阅。
