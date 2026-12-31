# Vacancy concentration on arbitrary finite sets in pure components at the Model II crossover

Feng-Yuan Kuang (Huazhong University of Science and Technology)

AI assistance by OpenAI GPT-6 via Codex

Partial result for [PC-90198](https://openrsi.foundation/openrsi-physics/commons/p/PC-090198/). Xinglang Zhang and Zhiqing Cui developed the crossover pressure bounds. Yue Ma proved the component transfer used here in #13246. Related discussions include [#2028](https://github.com/OpenRSI-Foundation/physics-commons/issues/2028), [#2671](https://github.com/OpenRSI-Foundation/physics-commons/issues/2671), [#13246](https://github.com/OpenRSI-Foundation/physics-commons/issues/13246).

Use the square lattice matching model of [#2028](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/2cefcd10aeba75dd28f5c1e6ff56cd4655090639/nematic/statement.md) at $b>0,\ \mu=2b$. A dimer earns $\mu$ and a horizontal (vertical) bond with both ends covered by vertical (horizontal) dimers earns $b$. Set $v=e^{-3\beta b}$ and write $U_x$ for vacancy at $x$ as an indicator. For $A$ finite let $X_A=\sum_{x\in A}U_x$.

We use two specific inputs from the earlier analyses, without assuming translation invariance of individual extreme states.

* From [Zhang and Cui, #2671](https://github.com/DelicateNorman/pc-90198/blob/2a497b76af5f98fa0b645ab33a58ca474349256b/submission/proof.md), §5 (7), the thermodynamic pressure difference for adding $t\sum_x U_x$ satisfies, at large $\beta$ and $|t|\le t_0$ for some fixed $t_0>0$,
$$
 p_\beta(t)-p_\beta(0)\le v\{\alpha t+C(\beta^{-1}+t^2)\}.
$$
Here $\alpha=m_1/2$ with $m_1=\omega(X_0^{\rm Pauli})$ in their rotated auxiliary ground state. The estimate uses their vacancy activity $a=e^t$ and no other tilt, expanding $e^t$ to first order.
* From [#13246](https://github.com/yuema137/physics-commons-tasks/blob/cb7e9a396bb4113cb9e439cacd28fc40d526f9d1/results/pc-090198-endpoint-tail-selection/endpoint-tail-selection.md), §§1–2, we use the sparse-test lemma (2) and the reflection bound on positive tile tests, including tests depending on the partners of tile sites.

## Exponential transfer

For each periodic Gibbs law, almost every extreme Gibbs component $D$ satisfies simultaneously for all finite $A$ and all $|t|\le t_0$
$$
 \log D(e^{tX_A})\le |A|\,[p_\beta(t)-p_\beta(0)]. \tag{1}
$$
Here is why the exponential survives the passage to components. Write $T_N$ for the untilted torus state with dyadic side $N$. Single-site reflection dissemination of $e^{tU_x}$ gives for **any** site set $S$
$$
 \log T_N(e^{tX_S})\le |S|\,[p_{\beta,N}(t)-p_{\beta,N}(0)].
$$
Vacancy is unchanged by the reflected orientations, so all replicated tests have the same meaning. The finite pressures are per site. For any $t$ the test is positive, including for $t<0$.

Fix $A,t$ and a square $B$ containing $A$ with a margin. Define the bounded local function
$$
 F_B=\log\gamma_B(e^{tX_A}),
$$
where $\gamma_B$ resamples edges internal to $B$ with the exterior fixed. Its dependence on exterior edges has finite range. Take a grid sufficiently coarse that translates of $B$ and all their boundary interactions are disjoint. For any subset $I$ of these interior translates on a large torus, condition on all edges except the separate internal sets. Their conditional distributions factor by locality. Therefore
$$
 T_N\exp\Big(\sum_{z\in I}(F_B)_z\Big)
 =T_N\exp\Big(t X_{\cup_{z\in I}(A+z)}\Big).
$$
The sparse-test lemma now yields $D F_B\le |A|\,[p_\beta(t)-p_\beta(0)]$. The grid may depend on $B$, since the volume limit has already been taken before enlarging it.

Exhaust the lattice by increasing such boxes. Under $D$, the DLR conditional expectations converge to $D(e^{tX_A})$ by the reverse martingale theorem and tail triviality. Their logarithms are bounded in absolute value by $|t||A|$, so bounded convergence proves (1). Intersect countably many full-measure sets for finite $A$, boxes and rational $t$, then use continuity (the pressure is 1-Lipschitz in $t$). This argument avoids taking an exponential of a one-point bound on $D X_A$.

## Consequences

Jensen at $t=\pm\beta^{-1/2}$ and the pressure estimate imply
$$
 \sup_x |D U_x/v-\alpha|\le C'\beta^{-1/2}.
$$
For fixed small $\epsilon>0$, using $t=\pm c\epsilon$ in (1) with $c>0$ small gives
$$
 D\Big(\big|X_A-\alpha v\,\#A\big|\ge\epsilon v\,\#A\Big)
 \le 2\exp[-c'\epsilon^2 v|A|],\qquad \beta\ge C''/\epsilon^2.
$$
Indeed the exponent after Markov is bounded by $v|A|(-c\epsilon^2+C/\beta+Cc^2\epsilon^2)$. The bounds also hold for the periodic mixture after integration. Thus even very sparse deterministic samples with $v|A|\to\infty$ have $X_A/(v|A|)\to\alpha$ in probability. The scale $v|A|=O(1)$ requires more information for a limiting distribution.

## Signed weights and two fluctuation scales

In fact for every finitely supported real source $t_x$,
$$
 \log D\exp\big(\sum_x t_x U_x\big)
 \le\sum_x [p_\beta(t_x)-p_\beta(0)]. \tag{2}
$$
No uniform smallness condition is required for this pressure comparison. For completeness, on the torus allow every site test chosen from the finite list $e^{t_x U}$ and the constant one. Maximize the ratio of the product expectation to the product of the individual fully disseminated expectations each raised to $1/N^2$. Applying reflection Cauchy–Schwarz as in #13246 gives two reflected doubles whose denominators have geometric mean equal to the original denominator. Both doubles therefore still maximize. Starting with one tile, doubling a constant interval along its row until it fills a row, then doubling rows, yields a constant maximizer of ratio one. This is the required multiple-test inequality. Apply the preceding buffer argument with the weighted observable and then use rational sources and continuity again to get (2).

For a nonzero finite vector of weights $w$ and $z>0$, writing $Y=\sum_x w_x(U_x-\alpha v)$ gives
$$
 D\left(|Y|\ge C v\beta^{-1/2}\|w\|_1+z\right)
 \le 2\exp\left(-c\min\left\{\frac{z^2}{v\|w\|_2^2},\frac{z}{\|w\|_\infty}\right\}\right).
$$
Indeed by convex interpolation from zero to $\pm\beta^{-1/2}$ the single-source pressure bound sharpens for $|t|\le t_0$ to
$$
 p_\beta(t)-p_\beta(0)-\alpha vt\le C v(t^2+\beta^{-1/2}|t|).
$$
For the larger arguments within this interval just absorb $\beta^{-1}$ into $t^2$. Use $t_x=\pm s w_x$ in (2), then Markov with $s=\min\{z/(2Cv\|w\|_2^2),t_0/\|w\|_\infty\}$. The extra term involving the first norm is retained even for signed weights. The bound gives no centered Gaussian fluctuation theorem below this bias scale.

## Reproduction

Run `python -B -X utf8 check.py` here with the standard library. See the [script](check.py), [output](check_output.txt) and [redacted research summary](log.md). The finite checks do not certify the asymptotic claims.
