# 一维链的 Lean 局部证明

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

[一维链研究目录](../README.md) · [源文件](LocalChecks.lean) · [逐条公理检查](compile.txt) · [对照各题任务要求](SCOPE.md)

11 道题共有 56 条局部定理通过本地编译。3 条不依赖公理，其余定理只用到 Lean 的标准公理 propext、Classical.choice 和 Quot.sound 的子集。每个定理的类型都列出了它所需的假设。两种记忆核共用一个测度论估计，定理总数按名称去重。

**11 道原题均未完成官方形式化验证。** 表中“仍需证明”列出了从本次证明到原题之间的主要缺口。方程中的物理量用实数表示时，形式化证明只从列明的不等式开始。

| 题目 | 已在 Lean 证明 | 仍需证明 |
|---|---|---|
| [PC-2707](../../../problems/PC-2707/README.md) | [导数控制、驻点唯一性和切线界](LocalChecks.lean#L683)，[十组峰值区间、定点误差预算与峰高差](LocalChecks.lean#L819) | 峰值表作为整数输入。需从 PXP 演化导出区间，并控制先取体积极限再取晚时极限。 |
| [PC-6272](../../../problems/PC-6272/README.md) | [64 次本原单位根给出的 16 个频率组合有理无关](LocalChecks.lean#L901)，由范数与共轭界推出小分母界 | 还要建立域范数条件和长时正规形，求无限时间均分的相位比例。 |
| [PC-6532](../../../problems/PC-6532/README.md) | [给定概率谱测度的连续时间 sinc² 核估计](LocalChecks.lean#L514) | 从零磁化扇区得到无限体积谱测度，证明零频原子有正质量。 |
| [PC-6535](../../../problems/PC-6535/README.md) | [离散 Fejér 核近频与远频界、记忆估计](LocalChecks.lean#L572) | 固定有限无序下，证明无限时间平均有正下界。 |
| [PC-1199](../../../problems/PC-1199/README.md) | [算术行列式与泄漏估计](LocalChecks.lean#L31)，[合并重根](LocalChecks.lean#L1004) | 证明微观谱和压缩的输入条件，并判断对全部时刻是否有一致谱隙。 |
| [PC-2714](../../../problems/PC-2714/README.md) | [指数路径尾项和截断误差](LocalChecks.lean#L84)，[反平方和](LocalChecks.lean#L1026) | 由一般长程相互作用导出路径展开及截断界。 |
| [PC-3653](../../../problems/PC-3653/README.md) | [对角质量与熵的估计](LocalChecks.lean#L125)，[输出计数与双份历史界](LocalChecks.lean#L1046) | 证明相关算子范数估计，并把缩小的参数邻域扩展到固定开集。 |
| [PC-3774](../../../problems/PC-3774/README.md) | [行和与 Rayleigh 商](LocalChecks.lean#L153)，[两次分部求和与 Toeplitz 差分](LocalChecks.lean#L1071) | 反射矩阵的符号分析还不能确定扇区能量劈裂。 |
| [PC-630](../../../problems/PC-630/README.md) | [有限壳层的尾估计及给定得分函数界的热流界](LocalChecks.lean#L207) | 微观输入与大系统极限，特别是 N 乘热流的有限正极限。 |
| [PC-631](../../../problems/PC-631/README.md) | [从自洽不等式到矩阵元及协方差余项界](LocalChecks.lean#L259) | 证明浴矩阵的连续极限并求主项系数。 |
| [PC-5592](../../../problems/PC-5592/README.md) | [三次增长项、加权求和、矩及能量吸收不等式](LocalChecks.lean#L371) | 从微观加热问题证明输入假设，并建立所需的拉伸指数时间窗。 |

## 如何复核

本地编译使用 Lean 4.36.0 及已编译的 Mathlib，版本见 [lakefile.toml](lakefile.toml)。从干净环境复核可在本目录执行以下命令，首次执行需要获取依赖。最后一行应产生与 [compile.txt](compile.txt) 一致的 56 条公理报告。

```sh
lake update
lake exe cache get
lake env lean -DwarningAsError=true LocalChecks.lean
```

源文件不依赖项目的受限题包。官方 [V1 数据集](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks) 给出的工具链为 Lean 4.35.0，另有 Physlib 和比较器。本轮未获得题包内的正式声明，未运行官方比较器。
