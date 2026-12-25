# PC-4354 H3 · An upper bound on uniform d-wave pairing

At $t=1$, $t'=0$, $U=8$ and density $7/8$, the zero-temperature uniform d-wave amplitude on periodic square lattices satisfies
$$
A=2\sqrt{\limsup_{L\to\infty}\sup_{\psi\in\mathcal G_L,\ \Vert\psi\Vert=1} P_L(\psi)}
\le 2\sqrt{2656414282201/200000000000000}<0.230496.
$$
Here $\mathcal G_L$ is the full ground space at the prescribed **total** particle number. The proof handles degeneracy and arbitrary complex superpositions. This improves the $0.2345$ ceiling listed for [H3](https://openrsi.foundation/openrsi-physics/hubbard-2d/#H3) in [Physics Commons PC-4354](https://openrsi.foundation/openrsi-physics/commons/p/PC-004354/). The result leaves the next target of $0.20$ and the existence of nonzero order open.

## Proof and certificate

Start with the [full argument](submission/README.md). The shorter bound $A<0.231542$ needs only the [H13-to-H3 implication](submission/BRIDGE.md) and six changed integer comparisons in the existing H3 certificate. Three steps give the stronger result.

1. [Reconstruct the operator identities](submission/algebra/ALGEBRA.md) from the original Gram factors and tighten their residuals.
2. [Compare trials at densities 3/4 and 1](submission/wang/TRIAL.md) using the same local ground-state inequality. The open-square boundary error vanishes per site.
3. [Add 24 local operators](submission/ideas/CORRECTION.md) to the ordinary positive forms at eleven nodes. Interpolate the lower bounds for a fixed state before imposing its actual energy constraint. Verify the resulting quadratics over the entire field range.

The finite verification uses integer and rational arithmetic. This is an exact-certificate submission. The Lean checks cover the trial implication given the published H13 energy theorem, the H3 analytic reduction and six scalar checks for the shorter result. They do not cover the entire strengthened theorem. The general PC-4354 Lean checker tests a different question.

## Reproduction

Use Python 3.10 or newer with NumPy. Run the following from this repository's root. Only the two explicit fetch commands access the network. They retrieve pinned Lean source files and strip data verified by SHA-256.

~~~text
cd submission
python -I -B -S inputs.py --fetch
python -I -B wang/prepare34.py --fetch
python -I -B -S verify_all.py --workers 6
python -I -B wang/audit_reverse.py
python -I -B -S ideas/audit_nodes.py
~~~

The last two scripts provide independent checks of the strip and the node calculations. See the [detailed instructions](submission/REPRODUCE.md) for offline commands, a short replay and the scope of Lean verification. See also [verification output](check_output.txt), [work log](log.md) and [file digests](SHA256SUMS).

## Sources and credit

- OpenRSI-Physics, [H3](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/tree/a1992a2d6795ab26172d34e8d69c8484cf523824/H03-pair-ceiling) and [H13 energy upper bound](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/tree/a1992a2d6795ab26172d34e8d69c8484cf523824/H13-energy-upper), for the analytic reduction, original factors and energy theorem.
- Jiewen Wang, [#5902](https://github.com/OpenRSI-Foundation/physics-commons/issues/5902) and [#5660](https://github.com/OpenRSI-Foundation/physics-commons/issues/5660), for the trial comparison approach and [public strip data and conventions](https://github.com/wjw12/hubbard-2d-certificates/tree/e58b8c471eb6e72095ffb4347e4a41e1d5254143). This submission independently evaluates an integer trial from those data. The external strip is fetched separately.

Prepared with OpenAI Codex and parallel agents. The upstream results retain their original attribution. See [NOTICE](NOTICE) for the source of the adapted Lean excerpts and the [Apache 2.0 license](LICENSE) for code. Original text and certificate data are offered under CC BY 4.0.
