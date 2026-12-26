# PC-2973 · Errors at arbitrarily early positive scores and a wall-response identity

**Partial result.** In the Gaussian model of the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002973/), fix any fraction $0<f<1$ and any finite score cutoff $h>0$. With probability tending to one a positive density of locks made within the first $fL^d$ steps, **all before the maximum score first falls below $h$**, are wrong in both boundary sectors. Even exact optimization after that prefix cannot recover the individual energies to $o(L^d)$. Yet a specified positive-density subset of these incorrect locks, imposed alone with exact completion, leaves the *entire wall and its energy exactly unchanged*. A second result gives an exact Gaussian variance diagnostic for comparing early and late hybrids. Neither result identifies the limiting exponents.

I use [Monthus, Eqs. (12)–(17)](https://arxiv.org/abs/1411.5791) for the decimation rule and distinguish the absolute-sum guarantee from the root-sum-square heuristic. See also [Wang et al.](https://arxiv.org/abs/1712.04971) for finite-size discrepancies and [Angelini](https://arxiv.org/abs/2302.05292) for context on real-space renormalization.

## 1. Shielded errors

Take a cube of side three with center $o$ and shell consisting of every other vertex. Use disjoint such cubes spaced on a grid of period four away from the antiperiodic seam. At scale $a>0$ require the following open bond conditions in units of $a$.

* One specified center bond lies between $-1.03$ and $-1.02$. Each of the other $k=2d-1$ lies between $1.35/k$ and $1.38/k$.
* All internal shell bonds lie between $4$ and $4.01$. The sum of absolute values on all exiting bonds is less than $0.01$.

For $d=2,3$ this has probability $p_d(a)>0$ independent of size. The shell is connected and each vertex has at least two shell neighbors. The center score is at least $(1.02-1.38/\sqrt k)a>0.22a$. Until a cube spin participates, the total outgoing absolute weight cannot increase under outside decimations, by the triangle inequality applied to the added couplings. Every shell score stays at most $0.01a$ since its two strongest bonds remain in the shell. An outside spin locking **to** a cube vertex could score at most $0.01a$ too. Consequently the first step involving this cube is necessarily the center locking opposite its specified neighbor, in each run.

For any assignment outside, even if the specified lock is imposed, the optimal shell is uniform. A nonuniform shell loses at least $8a$ from a broken shell bond, whereas the entire variation of the center and exiting terms is bounded by $2(1.03+1.38+0.01)a$. At uniform shell the unconstrained center aligns with it, since the sum of center bonds is greater than $0.32a$. Imposing the incorrect lock raises the optimum at **each** exterior assignment by twice that sum. The shift exceeds $0.64a$ and is independent of the shell sign, exterior and seam sector. All successful cubes can be treated simultaneously by disjointness. The conditional penalty persists if additional locks are imposed, by monotonicity of the minimum under more constraints.

The total absolute coupling weight decreases at each decimation by at least the magnitude of the locked bond, as follows by deleting that bond and using the triangle inequality on all updates. Initially the weight is at most $2dL^d$ with high probability by the law of large numbers, in either run. Choose $0.22a>\max(h,2d/f)$. Before the last of our center steps there is always a center with score at least $0.22a$, including at that last step. There are thus fewer than $fL^d$ steps through it. By independence, at least $p_d(a)L^d/(2\cdot4^d)$ successes occur with probability tending to one. This gives explicit, possibly very small, positive-density and energy lower bounds.

For the hybrid retaining **just these** locks, the two optimized configurations are obtained from their exact counterparts by the same list of center flips, up to a global sign. The original ground patterns are almost surely unique modulo that sign. Boundary-adjusted bond products in the two sectors change sign on the same center stars. Hence the wall set, defined by disagreement of these products, is unchanged. So is the energy difference, since the additive penalties cancel. This cancellation claim does not apply to all early locks collectively.

## 2. How to distinguish the two sources of an energy exponent

Take any deterministic, seam-equivariant hybrid using a fixed initial fraction of locks, optionally stopping at the first nonpositive score, then optimizing exactly. Include the limits of zero or all locks. Write $Y(J)$ for the difference of optimized **scores** (negative energies) between the periodic and twisted runs. Then $Y$ is centered by seam reversal. Let $D_e$ be the difference of the two bond products, including the seam sign on the twisted side. Almost everywhere $D$ is the ordinary piecewise derivative of $Y$. Indeed, at fixed finite size the algorithm makes finitely many semialgebraic comparisons and its output is piecewise linear. Use fixed tie breaking and identical algorithms after seam reversal. If $W$ is the wall size, $\|D\|^2=4W$.

Define a marked wall persistence by
$$
 P=\frac{\int_0^1 \mathbb E[D(J)\cdot D(rJ+\sqrt{1-r^2}J')]\,dr}{4\mathbb E W}
$$
for an independent copy $J'$, and assume $\mathbb E W>0$. In probabilists' orthonormal Hermite coefficients define
$$
 B^2=\sum_{e,\gamma}
 \frac{|\sqrt{\gamma_e+1}\,\widehat Y(\gamma+\delta_e)-\widehat D_e(\gamma)|^2}{1+|\gamma|}.
$$
Then $0\le P\le1$ and
$$
 \left|\operatorname{sd}(Y)-2\sqrt{\mathbb E W\,P}\right|\le B,\qquad
 B^2=\operatorname{Var}Y+4\mathbb E W\,P
       -2\int_0^1\sum_e\langle\partial_e T_r Y,D_e\rangle\,\frac{dr}{r},        \tag{1}
$$
where $T_r$ is Gaussian averaging at correlation $r$. For the **exact** ground states $B=0$.

Indeed the integrated wall correlation is $\sum_{e,\gamma}\widehat D_e(\gamma)^2/(1+|\gamma|)$ by Gaussian diagonalization. Replacing $\widehat D_e$ by $\sqrt{\gamma_e+1}\widehat Y(\gamma+\delta_e)$ gives $\operatorname{Var}Y$, since every nonconstant multi-index contributes a fraction $\alpha_e/|\alpha|$ per edge. The reverse triangle inequality gives (1). The cross term has the integral form shown by the Hermite multiplier $r^{1+|\gamma|}$ before differentiation. Absolute integrability of the integrated series follows by weighted Cauchy–Schwarz. Equivalently, for $0<r<1$ one can evaluate $\partial_e T_rY$ by Gaussian integration by parts with the factor $rJ'_e/\sqrt{1-r^2}$ applied to the noisy score. This avoids differentiating any decision rule. In the exact case the score is a difference of Lipschitz maxima, so its weak derivative agrees with $D$ and $B=0$. In a hybrid, jumps when the chosen constraints change can violate that equality. The expression for $B$ measures the discrepancy.

In particular for exact optimization, if the mean wall and energy width exponents exist, then $P=L^{2\theta-d_s+o(1)}$. For any hybrid with $B=o(\operatorname{sd}Y)$ the same relation holds with that hybrid's exponents. A comparison of wall sizes alone cannot test this. One can now measure both $P$ and $B$ at matching cutoff fractions without using an exact answer as reference. Whether their large-size change comes predominantly from the positive-score stage is still open.

## Verification

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The [test](check.py) checks the shield inequalities in both dimensions, exhaustively optimizes all side-three square patterns, implements positive-prefix exact completion on a small torus, and checks the variance formula on a discontinuous two-coordinate score with a known jump. No exponent is fitted. [Output](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
