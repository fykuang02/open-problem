# Layer comparisons and a finite zero-field criterion for the critical isotherm

Partial result, 26 December 2026 · [PC-627](https://openrsi.foundation/openrsi-physics/commons/p/PC-000627/) · [3D Ising B6 and B1](https://openrsi.foundation/openrsi-physics/ising-3d/)

This follows [#9147](https://github.com/OpenRSI-Foundation/physics-commons/issues/9147) and [#5389](https://github.com/OpenRSI-Foundation/physics-commons/issues/5389). It is a separate partial result for review. It does **not** establish exponent universality or existence at every fixed ratio. No result in this directory has been submitted in #9147.

Use spins $\pm1$ on $\mathbb Z^3$, one term $\beta J_i\sigma_x\sigma_{x+e_i}$ per bond and uniform field term $h\sigma_x$. Each shape $J$ has three fixed positive strengths and its own transition. The critical isotherm exponent $\delta$ describes $M_{\beta_c}(h)=h^{1/\delta+o(1)}$. The thermal magnetization exponent describes $m^+(\beta_c+t,0)$ as $t\downarrow0$.

## Main results

1. **Comparing unequal ratios.** A signed-field covariance inequality and a common symmetry group give ordering under a positive semidefinite difference of graph Laplacians. Matching sites in pairs with alternating order yields a sharp test for this particular identification. For example $(9/16,73/16,1)$ dominates $(1,1,1)$ in uniform-field magnetization at every common $\beta$, in zero-field susceptibility below both transitions, and in all sums over planes normal to the third axis there. The models are incomparable by strength on individual axes even after permutation. See [the spin argument](order.md) and [the two lattice maps](cell.md).
2. **Regularity around a critical vector.** For $K_*=\beta_c(J)J$ and small $h\ge0$ the raw pairs satisfy
$$
 \sup_x |G_{K,h}(x)-G_{K_*,0}(x)|
 \le C_J(\|K-K_*\|_\infty^{1/2}+h^{2/5}).
$$
The [proof](regularity.md) retains a connected factor by following a current component avoiding the ghost. At separately retuned critical points, ratios within $c s^2$ on a compact positive square obey $\frac14 B_J(2s)\le B_{J'}(s)\le4B_J(s/2)$ for the sum of squared correlations above threshold. See also [the field derivative of the covariance matrix](response.md).
3. **Existence and transfer from finite graphs.** At $s=2^{-n}$ compute a zero-field free-box row $g_n$ on radius $n^4 4^n$ by the rational prescription in [Transfer §2](transfer.md). The algorithm uses rational approximations to the coupling ratios, with no critical temperature input. Let $T_n=\sum_{g_n(x)\ge s}g_n(x)^2$. Then
$$
 \delta\ \text{exists}\quad\Longleftrightarrow\quad
 b=\lim_{n\to\infty}\frac{\log T_n}{n\log 2}\ \text{exists},
 \qquad \delta=3+2b\quad\text{when they exist}.
$$
The result uses [critical correlation counts](field-counts.md), which also give $M_{\beta_c}(h)\le C_J h^{1/5}$ and $m^+(\beta_c+t,0)\le C_Jt^{1/4}$. The isotropic specialization proves equivalence of existence of $\eta$ and $\delta$ without assuming a scaling limit. The proof builds on recent preprints documented in the [log](log.md).
4. **Axial lengths.** The [growth recurrence](growth.md) strengthens the earlier plane growth power from $1/13$ to $5/49$ and the resulting upper bound on each disordered exponential length from $C_J\chi^{25/26}$ to $C_J\chi^{93/98}$. Here $\chi$ denotes the zero-field susceptibility. The separate thermal upper bound from [#9147](../fixed-ratios/thermal.md) still applies.

## What remains

If one reference isotherm exponent exists, equality with existence at a second fixed ratio is equivalent to $\log(T_n(J')/T_n(J))=o(n)$. We have no proof of this bound across arbitrary ratios. The comparison in item 1 works at a common temperature, and the estimate in item 2 is absolute. Neither controls the relative size of vanishing correlations after a fixed change of shape and independent retuning. Thermal susceptibility, lengths and spontaneous magnetization have their own [transfer conditions](../fixed-ratios/comparison.md).

## Reproduction

From this directory, with Python 3.10 or later and SymPy for the first program, run

~~~text
python -I -B -OO check.py
python -I -B -OO check_growth.py
python -I -B -OO check_field.py
python -I -B -OO audit_checks.py
~~~

[Expected output for the first three checks](check_output.txt) · [Independent audit checks](audit_checks.py) · [Audit output](audit_output.txt) · [Cell, spin and current checks](check.py) · [Growth constants](check_growth.py) · [Field checks](check_field.py)

The checks are exact finite identities, negative controls and inequalities. They do not prove the thermodynamic statements or run the large-scale test. There is no numerical prediction and no use of Monte Carlo or bootstrap numbers. See the [log](log.md), [review](AUDIT.md) and [redacted research record](trace/README.md) for the inputs, scope and history.
