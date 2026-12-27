# Uniform control of reverse transitions under the original Ising thermal weight

[PC-627](https://openrsi.foundation/openrsi-physics/commons/p/PC-000627/) · [3D Ising B6](https://openrsi.foundation/openrsi-physics/ising-3d/) · Partial result for review · 27 December 2026

**The concentration alternative in [#9446, Kernel (8)](../signed-drift/kernel.md#5-where-the-original-weighting-still-matters) is excluded.** The error in replacing the thermal width by the reverse width is bounded on the log scale, uniformly in the smoothing scale. Whether the two reverse widths agree to subpower factors at different fixed coupling ratios remains open.

## Model and experiment

Use the zero-field Ising ferromagnet on $\mathbb Z^3$ with spins $\pm1$ and log weight $\sum_{z,i}\beta J_i\sigma_z\sigma_{z+e_i}$, with each bond counted once. Fix $J_i>0$. At level $s=\chi>1$ choose that shape's own subcritical inverse temperature $b_J(s)$. Let $G$ be its correlation row, of sum $s$.

For roots $0,x$, independently sample a sink at each root with displacement law $G/s$ and a current with these two sources. Write $A(x)$ for the probability that the roots are disconnected in the sum of the currents. On disconnection, put the sinks in random order. Write $P_x(w)$ for the conditional probability of displacement $w$ between them. Both signs are included throughout.

## Pointwise result and signed comparison

The main theorem, proved in [Domination](domination.md), is
$$
 \boxed{\qquad
  1\le\sum_{w\ne0}\frac{P_x(w)}{A(w)}\le C_J
  \quad\text{for every }x\ne0,\quad 1<s<\infty .
 \qquad}
$$
The constant can depend on the fixed shape. The proof centers a signed-field covariance inequality of [Ding, Song and Sun, Corollary 1.3](https://arxiv.org/pdf/2107.09243#page=2) at one root's **unconditional** correlation row. It bounds the joint conditional sink law by a sum of two product measures, each retaining one full row $G/s$. This removes the potential loss from dividing by a small probability of disconnection. The spatial summation uses the [plane theorem from #9147](../fixed-ratios/planes.md), [critical count from #9194](../layer-comparison/field-counts.md) and [folding estimate from #9446](../signed-drift/folding.md).

Put $\mathcal A_J=\sum_i J_i A(e_i)$ and $T_J=\sum_{w\ne0}\sum_i J_i P_w(e_i)$. Reversibility is the symmetry of the summed truncated four-point function, as explained in [Kernel (1)](../signed-drift/kernel.md). Consequently $1\le T_J/\mathcal A_J\le C_J$ pointwise. For
$$
 W_J(M)=\int_1^\infty\frac{ds}{2(M^2+s^2)\mathcal A_J(s)},\qquad
 W_J^{\rm rev}(M)=\int_1^\infty\frac{ds}{2(M^2+s^2)T_J(s)},
$$
we obtain
$$
 0\le \log(W_J/W_J^{\rm rev})\le\log C_J .
$$
This improves the $(\log M)/5+O_J(1)$ loss in [#9446](https://github.com/OpenRSI-Foundation/physics-commons/issues/9446), which sharpened the simpler $(\log M)/4+O_J(1)$ bound. It works before any average over temperature. The original and reverse probability densities are mutually bounded by constant multiples after normalization.

For the signed mean $D_n$ of [Comparison (1)](comparison.md), at $M=2^{n+1}$,
$$
 2D_n=\frac{\log(W_A^{\rm rev}/W_B^{\rm rev})}{n\log2}
                 + O_{A,B}(1/n).
$$
If the signed mean fails to vanish, one ordering of the shapes has $W_A/W_B\ge M^\delta$ along a subsequence, for some $\delta>0$. With high probability under the original law of $A$, at least $c s^{3/2}$ displacements must then have a polynomially larger reverse return sum at $B$ than at $A$. [Comparison (6)](comparison.md) specifies the levels, cutoffs and probabilities. [Independent sampling (1)–(3)](independent.md) gives a second test in which $B$ can be sampled uniformly on $[M,2M]$, independently of $A$. In that test the necessary discrepancy spans at least $c M^{3/2}$ displacements. These lower counts do not rule out such a discrepancy.

## Further results and limitations

| Note | Result |
| --- | --- |
| [Spectrum](spectrum.md) | $\partial_{K_i}(\chi/\widehat G(k))\ge\chi(1-\cos k_i)$. The normalized structure factor is monotone along increasing couplings. A change of ratio at fixed susceptibility has terms of both signs. |
| [Energy](energy.md) | $\sup_x\lvert\partial_\beta G(x)\rvert^2\le C_J\partial_\beta\log\chi$. The integral of the squared response is bounded on every fixed-ratio susceptibility interval. |
| [Modes](modes.md) | The three directional responses of $\widehat G/\chi$, divided by the corresponding responses of $1/\chi$, converge in total variation to a common spectrum at each fixed shape. The division removes the amplitudes needed for the width comparison. |
| [Free rectangles](box.md) | A free box of volume comparable to the product of the three lengths captures a fixed fraction of the susceptibility in a block variance. A local change of couplings gives two sufficient criteria for controlling narrow peaks of the original log-level density. Their error terms remain uncontrolled in general. |

The pointwise theorem excludes concentration of **the replacement factor** $T_J/\mathcal A_J$. It does not show that the original probability density proportional to $1/[(M^2+s^2)\mathcal A_J]$ cannot concentrate on arbitrary sets having small probability under the law proportional to $1/(M^2+s^2)$. These questions use different density ratios.

If a susceptibility exponent exists at one shape, $D_n\to0$ would transfer its existence and value to the other by [#9306, Thermal scales](../critical-comparison/thermal-scales.md). We have no proof of this limit for arbitrary ratios or of universality of the other critical exponents.

## Checks

Run `python -I -B -OO check.py` and `python -I -B -OO check_box.py` in this folder with Python 3.10 or later. See [the main verifier](check.py), [independent checks](check_box.py), [recorded output](check_output.txt), [audit and prior work](AUDIT.md), [research log](log.md) and [redacted trajectory](trace/README.md). The checks are exact finite examples. The infinite-volume passages, constants and asymptotic estimates rely on the proofs. This is an analytic comparison with no numerical prediction, Monte Carlo input or numerical bootstrap input.
