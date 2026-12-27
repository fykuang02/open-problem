# PC-4354 H11 · A boundary correction for the open 8 by 8 square

[Physics Commons PC-4354](https://openrsi.foundation/openrsi-physics/commons/p/PC-004354/) · [H11](https://openrsi.foundation/openrsi-physics/hubbard-2d/H11/) · Partial result by Feng-Yuan Kuang, Huazhong University of Science and Technology.

## Main result

On the open $8\times8$ square take each of the 112 nearest-neighbor bonds once, zero flux, no diagonal hopping, and
$$
 H=-\sum_{\langle xy\rangle,\sigma}(c^\dagger_{x\sigma}c_{y\sigma}+c^\dagger_{y\sigma}c_{x\sigma})+8\sum_x n_{x\uparrow}n_{x\downarrow}.
$$
For the lowest eigenvalue at the specified counts we obtain
$$
 \boxed{E_0(N_\uparrow=28,N_\downarrow=28)/64>-0.808900 .}
$$
The gain over the direct tiling bound of $-0.813065$ is $0.004165$ per site. The proof gives the same bound for every spin sector at 56 electrons, through a lower bound on the full shifted Hamiltonian. The [source and seam audit](AUDIT.md) explains which intermediate H13 inequality is used and why the proof works for finite open rectangles. The H13 source was checked at a fixed revision. We have not rebuilt Lean.

| Step | Strict lower bound per site | Reference |
|---|---:|---|
| Historical fixed-density argument with two H3 trial energies | $-0.812800$ | [Initial estimate](BASELINE.md) |
| H13 on arbitrary rectangles, linear seam filter | $-0.811800$ | [Earlier proof](AFFINE.md) |
| Joint edge matrix, unweighted degree two | $-0.810117$ | [Two simultaneous transfers](SECOND.md) |
| Joint edge matrix, unweighted matching family | $-0.809500$ | [Matrix and matching proof](JOINT.md) |
| Weighted transfers through degree two, 5 by 5 boxes | $-0.809900$ | [Section 6](WEIGHTED.md) |
| Weighted matching family with both cuts | **$-0.808900$** | [Main proof](WEIGHTED.md) |

For the strongest result read [the H13 input](AFFINE.md), (J0)–(J3) and Sections 3–4 of [JOINT.md](JOINT.md), then [WEIGHTED.md](WEIGHTED.md). The unweighted numerical comparisons and H3 are unnecessary for this route. The [limitation example](LIMIT.md) explains why optimizing diagonal seam weights under just the retained inequalities cannot certify $-0.80$. Further local positivity tests exclude that example as a physical ground state.

### Reproduce the finite calculations

Run the following command here with Python 3.10 or later. No third-party package is needed.

```text
python -I -B -S -O verify_all.py
```

The [runner](verify_all.py) executes ten checks, including independent finite diagnostics of the CAR identities and matching rules. The main integer data are [perimeter.json](perimeter.json) and [weighted.json](weighted.json). Matrix entries use fixed integer scales, all pivots and scalar comparisons use exact fractions, and the printed rounded margins are diagnostic only. Compare against [check_output.txt](check_output.txt). Optionally append the path to the pinned H13 Solution.lean to check its bytes as well. The added first output line checks the source identity only. The [replay report](verification.txt) records input hashes and negative controls.

### Method and relation to previous work

Suppose the box energy is too low. Cutting away two columns or the full perimeter bounds the interaction and hopping that must be present on a side. A common positive matrix for the edge fields and their conditional versions constrains these quantities. We then tile a larger open square and restore the bonds between boxes in a trial state. Corner bonds receive extra weight in the trial operator only. Restricting simultaneous transfers to matchings with a unique pairing of their covered boxes makes the normalization and energy exact. The resulting gain would contradict the rectangular form of the H13 lower estimate.

* [H13](https://openrsi.foundation/openrsi-physics/hubbard-2d/H13/) provides the official [Lean proof](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H13-energy-lower/Solution.lean). The source audit isolates the inequality for a fixed chemical potential. The H11 bound does not improve the infinite-lattice H13 number.
* [Jiewen Wang, #5660](https://github.com/OpenRSI-Foundation/physics-commons/issues/5660) uses tiling by open clusters. The [review of #9295](https://github.com/OpenRSI-Foundation/physics-commons/issues/9295#issuecomment-8112299195) explains the relevance of that comparison to H11 and the interest of a stronger certified cluster bound. [H11 submission #10052](https://github.com/OpenRSI-Foundation/physics-commons/issues/10052) reports a variational estimate with an error bar. We use no sampled energy in the proof.
* The two trial bounds in the [historical argument](BASELINE.md) are from [#6760](https://github.com/OpenRSI-Foundation/physics-commons/issues/6760). The derivation of the new bound is independent of those inputs.

This result is a rigorous lower bound only. It does not reproduce an energy estimate with a statistical error bar. The finite checks are our own and do not replace expert review of the analytic arguments.

### Research record

See the [work log](log.md), [redacted session excerpts](trace/session.jsonl) and [manifest](trace/manifest.json). The excerpts are partial and include unsuccessful searches and preliminary numbers. The final proof and the runnable checks above supersede those numbers.

For this contribution the default Physics Commons terms apply to the original text and data (CC BY 4.0) and code (Apache-2.0). External materials retain their own terms.
