# An interface-weighted criterion for volume-exponential false-vacuum lifetimes

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-3080](https://openrsi.foundation/openrsi-physics/commons/p/PC-003080/). Related threads include [#1914](https://github.com/OpenRSI-Foundation/physics-commons/issues/1914) · [#1926](https://github.com/OpenRSI-Foundation/physics-commons/issues/1926) · [#6678](https://github.com/OpenRSI-Foundation/physics-commons/issues/6678).

I extend [Denis Titov’s cluster estimate in #1914](https://github.com/DTitovAI/physics-commons-research/blob/23cb0b55e00c5cccdcb4ab18442459b05ec77274/pc-3080-volume-lifetime/clusters.md) to a weaker, still basis-dependent hypothesis. The distinction matters even for spin-flip symmetric translation-invariant magnets. The [unitary dressing and dynamics step](https://github.com/DTitovAI/physics-commons-research/blob/23cb0b55e00c5cccdcb4ab18442459b05ec77274/pc-3080-volume-lifetime/dynamics.md) is used as proved there. The review by Xinglang Zhang and Zhiqing Cui [#1926](https://github.com/OpenRSI-Foundation/physics-commons/issues/1926) sharpens the polynomial in time, which is unnecessary for the volume exponent. For background see [Yin, Surace and Lucas](https://arxiv.org/abs/2408.05261) and, on spectral flow as discussed in #6678, [Bachmann et al.](https://arxiv.org/abs/1102.0842).

## Criterion

Use spin halves on large cubic $d$-tori, $d\ge2$, and write $S$ for the sites carrying a one, $b(S)$ for the number of disagreeing nearest-neighbor bonds, $\ell(S)$ for the smallest connected hull size. The Hermitian finite-range reference $H_0$ has bounded local interaction strength and kills both aligned states. Put $D(S)=(H_0)_{SS}$, $W=H_0-D$. Assume for fixed $J>0$, $R\ge1$, $\theta<1$ that
$$
 D(S)\ge J b(S),\qquad
 \sum_T |W_{TS}|\, R^{b(T)-b(S)}\le\theta D(S). \tag{1}
$$
Thus transitions that heal a rough interface may have a large total absolute rate in energy units. In quadratic forms $(1-\theta)D\le H_0\le(1+\theta)D$. Indeed bound $2|v_Sv_T|$ by $R^{b(T)-b(S)}|v_S|^2+R^{b(S)-b(T)}|v_T|^2$ and use Hermiticity. This gives a uniform gap and lower interface cost.

For any Hermitian time-independent perturbation of fixed range with $\sup_i\sum_{X\ni i}\|V_X\|\le\epsilon$, write $\eta=\epsilon/J$. At small $\eta$ and torus volume at least $C\eta^{-d}$ either aligned state admits a quasi-local unitary dressing of strength $O(\eta)$ so the dressed state's drift for any fixed local probe under $H_0+V$ is bounded by
$$
 C_O\eta e^{-c\eta^{-d}}(1+J|t|)^{d+1}.
$$
Thus a fixed drift requires $\log(\Delta t_{\rm life})\ge c'(\Delta/\epsilon)^d$ at fixed reference scales, also with a perturbatively dressed probe. A one-spin variational state gives an upper bound on the gap independent of volume.

## Why the nonlinear estimate survives

Work in units $J=1$. In Titov’s notation put $w(S)=R^{b(S)}$, and for nonempty coefficients use
$$
 |f|_*=\sup_i\sum_{S\ni i}e^{\lambda\ell(S)}w(S)|f_S|,\qquad
 \|a\|_*=|Da|_*.
$$
Write $P$ for the cutoff $0<\ell(S)\le K$ with $K$ at most half the volume. Then $|S|/D(S)\le C K^{1/d}$ by edge isoperimetry as in #1914, eq. (3).

First, the absolute columns of $PWP D^{-1}$ contract in weighted sum by (1). Each flip can be grouped over all interactions with the same changed set. Its coefficient depends on a bounded neighborhood and must vanish on either constant local pattern by the vacuum equations. Hence the new hull grows by at most a fixed $b_0$ and any final occupied site has an initial ancestor within $b_0 m$ after $m$ steps. The ratios of $w$ telescope along each path. Summing paths from each possible source before summing over the ball of ancestors gives
$$
 |(PWP D^{-1})^m P f|_*\le C(1+m)^d
   (\theta e^{\lambda b_0})^m |f|_* .
$$
Consequently $\|(PH_0P)^{-1}Pf\|_*\le C_*|f|_*$ for small fixed $\lambda>0$. The one-step estimate also controls the full linear map including discarded outputs.

For the nonlinear part use $A=\sum_{S\in P}a_S c_S$ with $c_S$ the product of raising operators and $\Omega$ the all-zero vacuum. Consider a term on $Y$ in the nested commutators for $e^{-A}(H_0+V)e^A\Omega$. Each input $S_\nu$ meets $Y$ and the degree is at most $2|Y|$, since on each side of that term the raising sets must be disjoint. In each surviving monomial the output $T$ equals $\bigcup_\nu S_\nu$ **outside** $Y$. Consequently
$$
 b(T)\le 2d|Y|+\sum_\nu b(S_\nu),\qquad
 w(T)\le R^{2d|Y|}\prod_\nu w(S_\nu). \tag{2}
$$
Indeed any disagreeing edge outside $Y$ witnesses disagreement in at least one input. There is no need to distribute a factor growing with the total volume of the inputs. The same upper product estimate holds for the hull exponential, with a constant for a connected envelope of $Y$.

For detail, let $F(a)$ denote the nonempty coefficients with $H_0a$ subtracted, **before** projection. For $H_0$ at degree at least two, each input also misses some point of $Y$. For grouped flips this follows from zero rows and columns on aligned patterns, and for diagonal terms a commutator with a raising set containing $Y$ is proportional to that raising operator, which commutes with every other. The derivations commute. Thus for a specified input $S$ the sum over possible reference terms costs at most $C b(S)$ by charging a boundary edge nearby. For perturbations it costs $\eta |S|$. In a rooted sum, if the root lies in $Y$, sum first over $Y$ at that root. Otherwise pick an input with the root, charge the preceding costs to that input, and sum all other inputs through their intersections with $Y$. Each contributes at most $|Y|\|a\|_*$ by (2) and $D\ge1$. Local coefficient sums involve fixed dimensions only. For $x=\|a\|_*, x'=\|a'\|_*\le1$ this yields
$$
 |F(a)|_*\le C(\eta+\eta K^{1/d}x+x^2),\qquad
 |F(a)-F(a')|_*\le C(\eta K^{1/d}+x+x')\|a-a'\|_*,
$$
by telescoping the input products in the second estimate.

Choose $K=\lfloor(\delta/\eta)^d\rfloor$ with small fixed $\delta$ and take $\eta$ sufficiently small. The inverse applied to $-PF$ contracts a ball of radius $M\eta$ into itself (choose $M>4 C_* C$ before $\delta$). At its fixed point the nonempty output coefficients $r_T$ vanish on $P$ and have $|r|_*\le C\eta$. Since $w\ge1$ this gives exactly the unweighted exponential amplitude control and residual bound (8) of #1914, including the factor $e^{-\lambda K/2}$ after halving the exponent. Specifically the normalized ket proportional to $e^A\Omega$ satisfies $(H-E)\psi=(\sum r_Tc_T)\psi$ by commutativity. The cited dynamics argument uses these estimates, the physical Hermiticity and finite range, without any further column condition. It constructs the quasi-local dressing and a Hermitian interaction of rooted strength $O(\eta e^{-\lambda K/2})$ whose subtraction makes the ket stationary, yielding the asserted drift. Complementing all spins preserves (1). At no point is the norm of a global nonunitary similarity transform needed.

## A family outside the original column test

Take $R=2$, $u=3/4$, $a=4d$, and $0<q\le 2^{-4d-1}$. In units $J=1$ set
$$
 H_0=\sum_{\langle i,k\rangle}(p_{ik}-q\,t_{ik})
       +a\sum_i E_i\big(2^{2d-2N_i}-uX_i\big).
$$
Here $p$ indicates disagreement, $t$ swaps unlike spins (zero on like pairs), $N_i=\sum_{k\sim i}p_{ik}$ and $E_i$ is the projector onto $N_i\in\{1,2d-1\}$. It commutes with the spin flip $X_i$ at site $i$. Both aligned states are killed, and translation and global spin flip are exact symmetries. An enabled flip changes $b$ by $2d-2N_i$. Its weighted contribution is exactly $u$ times the added diagonal cost there. A swap changes at most $4d$ incident bonds, so the exchange part costs at most $b(S)/2$ after weighting. Thus (1) holds with $\theta=3/4$. Also $D\le C b$ since every enabled site touches a disagreement. The quadratic form comparison and product droplet trial states give lower and upper surface order. An ordinary small longitudinal bias plus a weak transverse field favors one phase by order $\epsilon$ when the longitudinal component is comparable to $\epsilon$. Its leading bias persists since the excitation probability in the dressing is $O(\eta^2)$ per site by the annihilators $Q_i$ in #1914, so the reference energy density is also $O(\eta^2)$.

On tori of side divisible by four, use the periodic spin pattern
$$
 (-1)^{\lfloor x_1/2\rfloor+x_2+\cdots+x_d}.
$$
Every vertex has one like neighbor. Per site $D=(2d-1)/2+a 2^{2-2d}$, while the unweighted off-diagonal sum per site is at least $au$, strictly larger already for $d=2$ and throughout $d\ge2$. This gives strict failure in the indicated basis. Finally, as in the [propagation test of #1914](https://github.com/DTitovAI/physics-commons-research/blob/23cb0b55e00c5cccdcb4ab18442459b05ec77274/pc-3080-volume-lifetime/models.md), exchange connects one-flip strings at arbitrary distance and all off-diagonal steps have the same negative sign. At the shortest path order there can be no diagonal step and hence no cancellation. A time-evolved single-site flip on the vacuum has nonzero amplitude at arbitrarily distant sites for some times, precluding a representation by uniformly bounded-range commuting interactions even after a bounded-depth local circuit.

## Reproduction

Run **python -B -X utf8 check.py** in this directory with Python 3 and the standard library. See the [check](check.py), [recorded output](check_output.txt) and [redacted research summary](log.md). The check tests selected steps only.
