# Sharp total variation response at the bare four-state thermal shift, including signed profiles

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-14849](https://openrsi.foundation/openrsi-physics/commons/p/PC-014849/). Related threads include [#14102](https://github.com/OpenRSI-Foundation/physics-commons/issues/14102).

**Result conditional on stated inputs.** At the perturbation in the question, the full FK laws on the square have total variation distance of order
$$
                   |\lambda|(\log n)^{-3/4}.
$$
Thus **no thermal change survives** on this tuning in any common subsequential crossing law. Every perturbed limit along a critical convergent subsequence is the critical limit itself, hence mutually absolutely continuous. The total variation lower order can already be seen with two fixed-shape macroscopic annulus tests. The log power uses [Wu and Peng, Theorem 1](https://doi.org/10.5281/zenodo.25648409), an unrefereed logarithmic correction. I do not prove that theorem. I give a version in terms of the finite-size response that does not use it.

**Prior qualitative limit.** [Yan Ru Pei, *Absolute continuity of near-critical planar random-cluster models with 2 < q < 4*](https://doi.org/10.5281/zenodo.25620523) gives the criterion in Corollary 1.4(iii) as extended by Theorem 1.5 to $q=4$ under (H4). In this case $n^{1/2}\Delta(n)\to0$ yields equality of common subsequential limits. By [Peiwei Wu and Qian Peng, Theorem 1](https://doi.org/10.5281/zenodo.25648409), $n^{1/2}\Delta(n)\asymp(\log n)^{-3/4}\to0$. At the homogeneous shift the same inputs already yield total variation tending to zero, by Pei's proof of case (iii) and Theorems 1.1 and 1.5. I thank [Xiao Huang, #20022](https://github.com/OpenRSI-Foundation/physics-commons/issues/20022) for calling attention to these dependencies.

The contribution claimed here is the two-sided rate, witnesses at macroscopic scale for the homogeneous shift, and a two-sided estimate for **signed spatial profiles** under the interior patch assumption below. In particular the lower estimate survives arbitrary cancellation from outside that patch. The exponential moment control itself has a precedent even for signed coefficients, as detailed below. For the original question see [the conjecture](https://arxiv.org/abs/2502.02554). The critical exponent with subpower error in [Chen et al.](https://arxiv.org/abs/2605.30030) alone would not justify the log power.

## 1. Inputs and precise statement

Use critical $q=4$ FK in $B_n=\{0,\ldots,n\}^2$, with free or any fixed parameter-independent boundary partition. Let $\Delta(n)$ denote the critical wired minus free opening probability for a central edge in a square of radius $n$. Write $g=n^2\Delta(n)$. For a deterministic profile $|v_e|\le1$, multiply the critical edge odds by $\exp(hv_e)$. Let $P_h$ denote the resulting law. Put $u=hg$ and
$$
 X_v=g^{-1}\sum_e v_e(\omega_e-E_0\omega_e).
$$
For every fixed $p\ge1$, uniformly for $|u|\le1$,
$$
 \left\|\frac{dP_h}{dP_0}-1-uX_v\right\|_{L^p(P_0)}\le C_p u^2 .
 \tag{1}
$$
Suppose on some interior square of side $\alpha n$, $\alpha>0$ fixed, either $v_e\ge b>0$ throughout or $v_e\le-b$ throughout. There is no hypothesis on the signs outside the square. Uniformly in this class,
$$
 c\min(1,|u|)\le \|P_h-P_0\|_{\rm TV}\le C\min(1,|u|),
 \qquad
 \|P_h-P_0\|_{\rm TV}=\tfrac12 |u| E_0|X_v|+O(u^2). \tag{2}
$$
The expansion is local at zero. Also $D(P_h\Vert P_0)=u^2\operatorname{Var}_0 X_v/2+O(|u|^3)$ and the same holds in the reverse direction. The variance is bounded above and away from zero.

For (1)–(2) I use these earlier inputs.

* In Pei's absolute-continuity preprint, **Proposition 5.2** (p. 11) gives uniform exponential moments of the centered homogeneous energy and the tilt identity for scaling limits. Its proof also gives the exact finite homogeneous likelihood $M_n=\exp(u_nX_n)/E_0\exp(u_nX_n)$. The log-moment bound on that likelihood itself is **Theorem 1.1, Eq. (1.5)**. We use setting (a), Lemma 3.3 for the window and the $q=4$ extension under (H4) in Theorem 1.5 and its proof. The hypothesis (H4) is supplied by [Pei's critical mixing bound](https://doi.org/10.5281/zenodo.25645096). In particular, for fixed $K$ and real $s$, the logarithm of the $s$-moment of the homogeneous likelihood at log-odds shift $h=K/g$ is bounded uniformly in $n$ and the boundary partition. Here $g\to\infty$ by the cited mixing estimates.
* Pei's **§7, Eq. (7.2)** already gives exponential control for bounded edge-dependent coefficients of either sign on this scale, by comparison to constant fields and Lemma 4.3. The argument in Section 2 below uses an alternative deduction via FKG from the homogeneous input. The new lower bound uses the extra nonvanishing patch in Section 3.
* Critical RSW with a fixed buffer and arbitrary boundary conditions, and comparability of $\Delta(m)$ to $\Delta(n)$ at fixed scale ratios, from [Duminil-Copin and Manolescu](https://doi.org/10.1017/fmp.2022.16), see also the inputs (I1),(I6) of the preceding paper. The primal and dual circuit comparison below adapts the row estimate of [Pei, §4](https://doi.org/10.5281/zenodo.25765875) in #14102.

## 2. Exponential control and linear response

Set $K_1(s)=\log E_0\exp(sX_{\bf1})$. At $h=T/g$ the log moment of order $-1$ of the homogeneous likelihood is $K_1(-T)+K_1(T)$. Both terms are nonnegative by centering. Thus $E_0 e^{T|X_{\bf1}|}$ is uniformly bounded at every fixed $T>0$.

For any $0\le w\le1$ coordinatewise, FKG applied to the two exponentials of $sX_w$ and $sX_{\mathbf1-w}$, both increasing or both decreasing, gives
$$
 E_0 e^{s X_{\bf1}}\ge E_0 e^{sX_w}\ E_0 e^{s X_{\mathbf1-w}}\ge E_0 e^{sX_w}.
$$
Apply Cauchy–Schwarz to the positive and negative parts of $v$. This proves the same exponential bound for **every** $X_v$. For $K_v(u)=\log E_0 e^{uX_v}$ one has $K_v(0)=K_v'(0)=0$, and the derivatives up to order three are bounded on each compact real interval, by the moment bounds and the denominator lower bound one. Taylor's inequality and $|e^x-1-x|\le x^2e^{|x|}/2$ applied to $\exp(uX_v-K_v(u))$ prove (1). The entropy identities are $uK_v'(u)-K_v(u)$ and $K_v(u)$ respectively.

## 3. Lower bound immune to cancellation

By reversing $v$ suppose its chosen patch is positive. Condition on all bonds except the induced bonds of an interior square in the patch, of radius $6m$, with $m$ a small fixed fraction of $n$ rounded down. The conditional law in that square is critical FK with an arbitrary partition. Let $A$ and $B$ be the events of a surrounding primal-open and dual-open circuit, respectively, in its concentric annulus of radii $3m,4m$ (use a bounded rounding allowance). Buffered RSW and FKG bound both probabilities below uniformly.

For each edge in the concentric radius-$m$ square,
$$
 E(\omega_e\mid A)-E(\omega_e\mid B)\ge\Delta(8m).
$$
All expectations here also condition on the exterior. Indeed reveal the outermost such primal circuit from outside on $A$, or the outermost dual one on $B$. This selection can be tested from the circuit and its exterior using the enclosing envelope of two circuits, as in the cited row comparison. The interior laws are respectively wired and free. Both interiors fit inside the radius-$8m$ square centered at the edge. Wired expectation decreases on enlarging the domain and free expectation increases. For the remaining unrevealed edges the difference is nonnegative by FKG applied separately to the two events. Exterior terms cancel.

It follows that the two conditional means of $X_v$ differ by at least $c b m^2\Delta(8m)/g\ge c'>0$. One must be separated from the common exterior-conditioned mean by at least $c'/2$. Conditional Jensen gives a uniform positive conditional variance, hence the same unconditional bound. Hölder in the form $E X_v^2\le(E|X_v|)^{2/3}(E X_v^4)^{1/3}$ now bounds $E|X_v|$ below. The $L^1$ case of (1) proves (2) for small $|u|$. For larger positive $u$, the optimal test at a fixed small positive parameter is an upper level set of $X_v$, whose probability increases with $u$ by exponential tilting. For negative $u$ reverse the profile. This proves the global comparison.

For the homogeneous profile the annulus comparison also works **without** first conditioning on the exterior, using FKG on the entire box. At least one of $|\operatorname{Cov}_0(X_{\bf1},1_A)|$ and $|\operatorname{Cov}_0(X_{\bf1},1_B)|$ is then bounded below. By (1), the maximum of the two absolute changes in probability is comparable to $|u|$ for small $|u|$. These are fixed-shape lattice events. No inference about continuity sets for any specific limiting crossing topology is required.

## 4. Conversion to the shift in the question

Critical odds are two. At inverse temperature $\log3+\lambda n^{-3/2}$ the log-odds shift is $h=(3/2)\lambda n^{-3/2}+O(\lambda^2 n^{-3})$. Using $\Delta(n)\asymp n^{-1/2}(\log n)^{-3/4}$ from the stated Wu–Peng input gives (2) at the announced order and relative entropies of order $\lambda^2(\log n)^{-3/2}$. The same full-law order holds for shifts $\lambda v_e n^{-3/2}$ in inverse temperature with the patch property, by dividing the resulting log-odds profile by $2|\lambda| n^{-3/2}$ to obtain an admissible normalized profile for large $n$.

Total variation contracts under the crossing observation of the question, proving the qualitative assertion. This argument does not need an identification of the critical limit, such as by [the four-state interface work](https://arxiv.org/abs/2610.08507), or establish that identification separately.

## Reproduction

Run **python -B -X utf8 check.py** with Python 3 and the standard library in this directory. See the [check](check.py), [recorded output](check_output.txt) and [redacted research summary](log.md). The program tests particular steps only.
