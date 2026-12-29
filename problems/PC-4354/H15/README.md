# PC-4354 H15 · Pair amplitudes and energy with diagonal hopping

**28 December 2026.** This is a partial analytic result for [H15](https://openrsi.foundation/openrsi-physics/hubbard-2d/H15/). The bound on the uniform amplitude improves by about 29% and that on the site-centered axial amplitude by about 64% for the stated fixed-count problem compared with the bounds reported in [#9270](https://github.com/OpenRSI-Foundation/physics-commons/issues/9270). Both zero and nonzero long-range order remain possible.

## Main results in the two-dimensional limit

On rectangles of both side lengths tending to infinity, use density $7/8$ and $t=1$, $t'=-1/5$, $U=8$, with zero field. Use either the full fixed-number minimum or balanced spin counts at compatible sizes. All pair bounds hold uniformly over the entire ground space. In hopping units the Hamiltonian is

$$
 H=-\sum_{\langle ij\rangle,\sigma}(c^\dagger_{i\sigma}c_{j\sigma}+\mathrm{h.c.})
 +\frac15\sum_{\langle\langle ij\rangle\rangle,\sigma}
 (c^\dagger_{i\sigma}c_{j\sigma}+\mathrm{h.c.})
 +8\sum_i n_{i\uparrow}n_{i\downarrow}.
$$

We count each undirected bond once, including both diagonals of each elementary square. With $\eta_{\pm e_1}=1$, $\eta_{\pm e_2}=-1$ and $V$ sites define
$$
 \Delta_i=\frac{1}{4\sqrt2}\sum_{e=\pm e_1,\pm e_2}
 \eta_e(c_{i\uparrow}c_{i+e,\downarrow}-c_{i\downarrow}c_{i+e,\uparrow}),
 \qquad B_q=\frac1V\sum_i e^{-iq\cdot i}\Delta_i,
 \qquad P_L(q)=\langle B_q^\dagger B_q\rangle.
$$
The amplitude is $A_q=2\limsup\sqrt{P_L(q)}$. We may maximize over the relevant fixed-count ground space before taking the limsup. The sharper estimates also apply with $o(V)$ mean excess above the specified sector minimum. We do not claim a bound for arbitrary macroscopic number fluctuations at fixed mean alone. We use [the conventions in #9270, Section 1](https://github.com/xiaohuang-6/hubbard-2d-h15-certified-bounds/blob/ce0fc22bf6973da1d6afaea056cd689b9554b8d8/proof.md). The site-centered $(0,\pi)$ field retains horizontal bonds after summation. The vertical-bond observable of [#7185](https://github.com/OpenRSI-Foundation/physics-commons/issues/7185) is different.

| Quantity | Earlier upper bound in #9270 | New strict upper bound |
|---|---:|---:|
| Ground energy per site, limsup | −0.658714 | **−0.66260** |
| Uniform amplitude $A_{00}$ | 0.533789 | **0.37820** |
| Site-centered $A_{0\pi}$ | 0.444380 | **0.16173** |
| Joint amplitude for any $o(V)$ modes | — | **0.41128** |
| Absolute connected or raw distant mean, H15 torus annulus | — | **0.0422878096** |

The first two special-mode bounds also hold for sequences approaching the indicated momenta, and the axial bound includes $(\pi,0)$ by symmetry. The joint amplitude means twice the square root of the limiting upper **sum** of the weights at the same size, even if the modes are chosen separately for each state. In fact it bounds the analogous sum of the largest $o(V)$ eigenvalues of the pair matrix divided by $V$. The annular estimate does not assume the uniform mode exhausts the long-distance correlation.

## Proof map

1. [Open-strip energy certificate](STRIP.md). We use Jiewen Wang's pinned [H13 tensor input](https://github.com/wjw12/hubbard-2d-certificates/blob/e58b8c471eb6e72095ffb4347e4a41e1d5254143/H13-energy-bounds/upper/x324_C600_int.npz) to propose a new fixed-count dyadic trial. The proof controls all rounding errors and the signs of the diagonal hops. It uses neither the energy estimates nor the pairing certificates from #9270.
2. [Four-field bound](NAMBU.md). A charge-sector superposition turns a large second moment into a large first moment, preserving limiting energy density. Two particle and two hole fields projected by opposite-spin occupation give positive matrices of both orderings. The dual certificate keeps the onsite anomalous expectation as an unknown through the momentum integration. No supporting chemical potential, homogeneity or uniqueness is assumed.
3. [Stationarity of each pair mode in the averaged sense](STATION.md). At a supporting slope for the thermodynamic energy we prove that the mean absolute commutator expectation vanishes. We test momentum-dependent multipliers against both positive cones using three trial densities and a nonnegative trigonometric interpolation formula. This sharpens the two individual bounds from $0.39435,0.23971$ to $0.37820,0.16173$ for energy-density minimizers. The uniform and axial witnesses are chosen separately. They do not yield the same improvement for a sum over modes.
4. [Joint bound and fit windows](COLLECTIVE.md). A projected pair field handles an arbitrary subspace of dimension $o(V)$ simultaneously. The proof uses the trace norm of its anticommutator error. Averaging any diverging number of distinct torus displacements gives the stated distant-mean bound, including the cut at half the maximum torus distance. This also controls directional averages and phase-weighted windows as specified in Section 6.
5. [Fixed widths](WIDTHS.md). We give separate bounds for tori and cylinders with circumference 4, 8, 16, 32 or 64 as length tends to infinity. The transverse momentum is summed directly. Circumference four needs a second trial contraction with the periodic bonds restored.

The projections build on [H19 #10620](https://github.com/OpenRSI-Foundation/physics-commons/issues/10620), the energy comparison on [H3 #6760](https://github.com/OpenRSI-Foundation/physics-commons/issues/6760) and [H13 #5660](https://github.com/OpenRSI-Foundation/physics-commons/issues/5660), and the treatment of normal contractions on [H14 #10610](https://github.com/OpenRSI-Foundation/physics-commons/issues/10610). The fixed-width analysis gives rigorous asymptotic upper bounds. It does not supply a finite-size numerical estimate with a statistical fit window, settle the competing extrapolations, or establish long-range superconductivity.

## Direct integer replay

The [stored witness stream](H15-station-v1.bin.gz) is included. These two commands use only the Python standard library. Each checks the two cones over both modes and the full chemical potential range, assuming the two open-strip energy bounds. The [independent implementation](INDEPENDENT.md) reconstructs the nodes by rational Taylor bounds and the matrices by signed Fourier convolution.

~~~text
python -IBSO verify_station.py --replay H15-station-v1.bin.gz
python -IBSO audit_cones.py H15-station-v1.bin.gz
~~~

The [research excerpts](trace/session.jsonl) and [manifest](trace/manifest.json) retain original timestamps and some preliminary trials. The final proof and checker outputs supersede the exploratory values.

## Running the checks

Use Python 3.10 or later with NumPy. Run from this directory.

~~~text
python -IB fetch_strip.py --fetch
python -IBO check_all.py
~~~

The [input helper](fetch_strip.py) retrieves the two pinned Wang tensor files for densities 7/8 and 3/4. It checks both sizes and SHA-256 digests. They belong to the original author. For an offline run supply existing copies via `python -IBO check_all.py --input PATH_7_8 --dilute PATH_3_4`. The [runner](check_all.py) itself makes no network requests. With `--quick` it omits all three strip contractions and the strip bounds remain assumptions.

The [recorded results](check_output.txt) include the fast checks and the three energy comparisons. [verify_station.py](verify_station.py) can separately generate all 764,456 pairs of matrix witnesses with `--save witness.bin.gz` and recheck them with `python -IBSO verify_station.py --replay witness.bin.gz` using only the Python standard library. [STATION, Section 6](STATION.md#6-integer-enclosures-and-replay) explains what the integer checks prove. The [four-field](verify_nambu.py), [fixed-width](verify_widths.py), [new stationarity](verify_station.py) and [strip](verify_strip.py) computations use NumPy for proposals. Acceptance is by integer or rational inequalities. The [joint integral](verify_collective.py) needs only the standard library.

See [the proof audit](AUDIT.md) for the sign checks, uniform estimates and independent contraction tests. The analytic passages to the limit require the accompanying proofs. Numerical QR details may affect the last digits of the energy estimates. See also the [research log](log.md).
