# Fixed circumferences and boundary conventions

These certified upper bounds on limiting amplitudes leave the existence of long-range order open. We use one site-centered singlet operator throughout, in the [normalization of #9270](https://github.com/xiaohuang-6/hubbard-2d-h15-certified-bounds/blob/ce0fc22bf6973da1d6afaea056cd689b9554b8d8/proof.md).

## 1. Geometries

Let $L$ be the length in the first coordinate and $W$ the circumference in the second. The second direction is periodic without a twist. In the first direction take either periodic boundaries (torus) or open ends (cylinder). Use the operator of [NAMBU.md](NAMBU.md), omitting any missing bonds while keeping its denominator fixed. For each **fixed** $W$ below take $L\to\infty$ through multiples of four. Set $N=7LW/8$ and either minimize over spin or fix the balanced counts. Take the supremum over each ground space before the limsup.

For the cylinder add the periodic closing hoppings only as a device for the Fourier calculation. The change has norm $O(W)$ and the normalized pair field changes by $O(1/L)$. In the original ground vector the periodic Hamiltonian still has energy density at most the tabulated cap up to $o(1)$ and standard deviation $O(W)$. Thus [NAMBU §1](NAMBU.md) applies. All three columns bound $2\limsup\sqrt{P_L(q)}$ for the full-system pair weights with denominator $(LW)^2$. There is no fit or extrapolation in width. The last row takes both lengths to infinity using just the energy and variance estimates. [The separate stationarity proof](STATION.md) improves this row to $0.37820,0.16173,0.16173$ for energy-density minimizers. It does not apply at fixed width.

| Circumference | Energy cap | $A_{00}$ | $A_{0\pi}$ | $A_{\pi0}$ |
|---|---:|---:|---:|---:|
| 4 | −0.66761 | 0.39135 | 0.24070 | 0.23352 |
| 8 | −0.66260 | 0.39459 | 0.23978 | 0.23988 |
| 16 | −0.66260 | 0.39436 | 0.23973 | 0.23974 |
| 32 | −0.66260 | 0.39436 | 0.23972 | 0.23972 |
| 64 | −0.66260 | 0.39436 | 0.23972 | 0.23972 |
| Both lengths diverge | −0.66260 | 0.39435 | 0.23971 | 0.23971 |

Each entry is a strict upper bound. Differences between bounds alone cannot establish anisotropy of the actual amplitudes.

## 2. Tiling the energy trials

For $W$ divisible by four and at least eight, tile the first $32\lfloor L/32\rfloor$ columns by the open $32\times4$ [strip trial](STRIP.md). At fixed $W$ and large $L$, all extra hopping terms across strip boundaries join distinct regions with sharp counts and have zero mean, including across the periodic circumference. The leftover column block has $O(W)$ sites and admits a balanced occupation state because its size is divisible by 16. This proves the open-strip cap. For the two-dimensional limit of rectangles one may also leave a bounded number of rows unused, at a cost $O(L+W)$. The leftover count is divisible by 16 whenever the total site count is. A bounded change to a seam modifies only $O(L+W)$ sites.

For $W=4$ each strip goes all the way around the cylinder. Keep the hopping terms between its last and first rows, including both directions of diagonal bonds. In [verify_strip.py](verify_strip.py) with the option `--width4` we use cyclic distance within each column. The axial count is $4\cdot32+4\cdot31=252$, the diagonal count is $2\cdot4\cdot31=248$, and the largest difference of the two site indices is seven. All hopping strings up through this length are propagated, with the occupation parity factors computed in the same linear order as for the open strip. The cyclic seam is a physical hopping bond in that order. It carries no additional sign.

Each new site has at most three earlier axial neighbors and two earlier diagonal neighbors. The weight bound in [STRIP §4](STRIP.md) becomes $40+8(3\cdot5+2)=176$. Thus use 176 in place of 136 in the energy error recursion. The same integer bounds apply, since $180\cdot8D+C<2^{63}$. The Gram and norm recursions are unchanged. The resulting strict upper bound is $-0.66761$ per site (outward rounding to twelve places gave $-0.667614106513$). Only the length direction is tiled by copies of this state.

An independent [test on small superpositions](cross_strip.py) places eight active sites among 120 frozen sites and compares the contraction with direct signs on 256-bit occupation strings. The four fixtures each enumerate 1,568 configurations and are checked with both the open and periodic transverse hopping lists.

## 3. Discrete transverse momentum

The four-field argument through (1) of [NAMBU.md](NAMBU.md) is unchanged. In (2) take the trial entries $s,m_0,b,a,c,g$ from the third and sixth rows of [verify_nambu.py](verify_nambu.py). Average over $k_2=2\pi j/W$ exactly and integrate over $k_1$. In the first coordinate use the same circumscribed polygon and exact interpolation of the dual matrix. In the second coordinate use the **unexpanded** cosine with no interpolation. All listed widths divide $512$, so the same integer half-angle intervals apply by subsampling and retaining endpoint weight one and interior weight two. The interval and positivity error allowances are unchanged. The number of transverse modes including multiplicities is exactly $W$. For $(\pi,0)$ exchange the arguments of the axial matrix so that the alternating direction is treated as the second coordinate. Exchanging axes reverses the sign of $\Delta$ and preserves its structure factor.

[verify_widths.py](verify_widths.py) checks the resulting constants separately for each column with the appropriate energy cap. The special-mode conclusions apply also along allowed wave vectors approaching the specified mode at fixed circumference, by continuity in the longitudinal momentum. The joint projection bound in [COLLECTIVE.md](COLLECTIVE.md) uses a two-dimensional integral and is not asserted here for fixed width.
