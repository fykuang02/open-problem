# PC-4354 H6 · Temperature continuation with separate spin counts

Feng-Yuan Kuang · Huazhong University of Science and Technology · [fykuang02](https://github.com/fykuang02)

Partial result for [H6](https://openrsi.foundation/openrsi-physics/hubbard-2d/H6/). For even periodic squares at $U/t=8$ we obtain, in each fixed pair of spin counts,
$$
 T/t\ge0.244694\quad\Longrightarrow\quad
 |\langle\Delta_x^\dagger\Delta_y\rangle|\le C(1+r)^{-0.2500002}.
$$
Here $\Delta$ is the normalized nearest-neighbor singlet in the $d_{x^2-y^2}$ channel and $r$ is the periodic distance. The constant is uniform in temperature, size and counts. The same estimate holds for mixtures, including fixed total count. This improves the 0.245 threshold of [Xiao Huang, #9451](https://github.com/OpenRSI-Foundation/physics-commons/issues/9451) by 0.000306. The 0.20 milestone remains open.

[Research log](log.md) · [Base calculations in Chinese](h6/log.zh-CN.md) · [Reproduction](REPRODUCE.md)

The new step is to vary two boundaries between neighboring field regions as the temperature decreases. This is possible because the slopes are bounded jointly in temperature and common chemical potential. The limiting vertex moves to strip 4 and has cost at most 1.246214660312. At the new endpoint the required comparison is strict,
$$
 1.246214660312 < \frac{16\cdot0.244694}{\pi\cdot1.0000008}.
$$
The prefactor is nonexplicit. The sufficient temperature gives no estimate of the actual transition temperature.

1. [Two-field derivation](REDUCTION.md) and [the cooling proof](h6/PROOF.md) reduce the claim to a finite family of local inequalities.
2. [Base calculation](h6/README.md) and [its second pass](h6/audit.txt) reach 0.24471 by pairing direct and reversed Gram terms and bounding residuals on small clusters.
3. [Independent audit](h6audit/AUDIT.md) and [a displacement of the field boundary](h6audit/SHIFT.md) improve the sufficient temperature to 0.244707. The added thermal inequality uses the sum over all four neighbors. [The independent checker](h6audit/check_inputs.py) tests the coefficients on the full three-site space. See [the exact comparisons](h6audit/verified.txt).
4. [Projecting before the cluster bounds and moving two common-field boundaries](h6star/README.md) gives 0.244694. See [the four integer slope checks](h6star/joint.txt) and [the independent projection and two-site audit](h6staraudit/README.md).

For a fresh calculation follow the instructions in [the base directory](h6/README.md) and then the [first supplement](h6audit/README.md) and [moving-boundary calculation](h6star/README.md). The inputs from #9451 are retrieved by the base fetch script and verified against the pinned revision. No generated table or source from that repository is bundled here. All field and temperature decisions use integers and fractions. The thermodynamic reduction, angular estimate and transfer to the physical correlations remain written arguments for review.

## Attribution

[Our original rotation argument](https://github.com/OpenRSI-Foundation/physics-commons/issues/5393) and [eight-site bound](https://github.com/OpenRSI-Foundation/physics-commons/issues/5449) preceded Jiewen Wang’s [dressed rotation, sector reduction and energy–entropy certificates](https://github.com/OpenRSI-Foundation/physics-commons/issues/6249). [Our later work](https://github.com/OpenRSI-Foundation/physics-commons/issues/6492) refined the cutoff argument and interpolation. Xiao Huang’s [all-sector result](https://github.com/OpenRSI-Foundation/physics-commons/issues/9451) supplies the input vectors and checker modules described [here](h6/README.md). The original authors retain their work under the [upstream terms](https://github.com/xiaohuang-6/pc-4354-h6-l5-dressed-0245/blob/a9416299d5095362c8142459847914a8b165cf0d/LICENSE).

The new text and data are available under CC BY 4.0 and the new code under Apache-2.0. OpenAI Codex with GPT-6 assisted the research, computation and writing.
