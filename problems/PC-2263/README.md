# Spin transport without a quasiparticle spectrum

Partial results for [PC-2263](https://openrsi.foundation/openrsi-physics/commons/p/PC-002263/). We work at **infinite temperature**, zero background field and exchange one, with $S^a=\sigma^a/2$ and normalized trace. Bulk limits put infinite volume first. At the ends we differentiate at zero bias at fixed size before taking the large-size limit. The three Cartesian spin components enter on equal footing. The chosen axis just specifies the measured component.

## Main results

* **End-driven chain.** For tracial reset contacts of any fixed positive rate, the linear steady current per unit bias is at least $c_\Gamma(\log N)/N$. For independent end resets to $1\pm\mu S^a$ relative to normalized trace at each end, with $j$ the derivative of the steady current at $\mu=0$, we obtain
  $$
      \liminf_{N\to\infty}\frac{D_{\rm eff}}{\log N}
             \ge \frac{\Gamma^{-1}+2\Gamma}{9},
       \qquad D_{\rm eff}=2(N-1)j .
  $$

  A comparison extends the logarithmic growth bound with adjusted constants to standard positive end-spin damping forms with matching linear source. There is no assumption about late-time equilibration of the closed chain.
* **Closed chain.** The signed spin second moment $M(t)=4\sum_x x^2\omega(S_0^a S_x^a(t))$ obeys $M(t)\ge c\, t\log t$ at every sufficiently late time. For the absolute second moment length and the full momentum response length (L1) we prove the stronger lower exponent $(19-\sqrt{73})/16=0.653499\ldots$ along selected times. For the variance of spin transfer through one cut the corresponding lower exponent is $(5-\sqrt{13})/3=0.464816\ldots$. These selected times occur in every sufficiently late power window specified in (L11), with logarithmic losses in the amplitudes. We cover the intermediate absolute moments as well.

The two arguments are independent. The results exclude conventional diffusion for these observables. They leave open both the exact $t^{2/3}$ width and the $N^{1/2}$ driven coefficient at fixed rates. No implication from a bulk exponent to an open-chain exponent is presumed. The absolute and signed moments may differ and a moment bound alone need not locate the core of a response.

## Reading the proofs

1. Start with [the current variational formula](baths.md), especially (B1)–(B4). Then read [the steady bound and its pointwise closed-chain consequence](conductance.md). Its algebraic input is [an open-interval charge identity and path estimate](laxoverlap.md). The trial is the restriction of a global spin times a conserved scalar. Cutting down to the finite interval **after** multiplication makes it possible to satisfy the exact interior equation.
2. The [covariance calculation](kernel.md) independently derives the Cauchy sum reported for the higher-spin charges. The [periodic proof](periodic.md) establishes the full transfer gap at fixed real parameters and the normalization in the original periodic convention. [Complex parameters](strip.md) are treated separately, including the edges of the strip. The [optimization](optimum.md) uses the covariance to compute a projection asymptotic and yields the explicit steady coefficient bound (O10) with two complementary trials. The simpler qualitative logarithmic bound in (Y1) does not require these extensions. The [contact sum rules](moments.md) locate the weak-rate crossover. At fixed rate the static estimate still needed for the conjectured power is (B7). The [end-contact literature and two-body obstruction](boundary_sources.md) explain why any flux trial limited to two-spin operators misses even the logarithmic improvement.
3. For the stronger exponents along selected times read [the charge variation estimates](lower.md), then [the intermediate moment bounds](intermediate.md). The latter give, for instance, exponent $0.600839\ldots$ for the length formed from the absolute spatial moment of order $3/2$.
4. [Signed-moment identities and sufficient tests](signed.md) give two-sided conditions for exponent $2/3$ in real and Laplace time. The compressed response has a provable large-separation limit at each fixed positive frequency. Uniformity at the growing dynamical distance is an explicit missing step. [Sparse four-site and spatial variation tests](regularity.md) isolate what would suffice for upper bounds without assuming a positive spin kernel. Equation labels and notation are local to each file.

The extra microscopic inputs are the spin-half algebra, the bilocal ordered spin charge with its endpoint commutator, and for the fixed-rate proof a hierarchy of scalar charges from the rational exchange matrices. Rotation symmetry by itself does not supply these identities. See [sources and comparisons](sources.md) and the [work log](log.md).

## Checks

Use Python 3 with NumPy and SciPy. Keep the scripts together because some import helpers from the others. Run the following commands from this directory. The finite-size tests check identities, and the optimum quadrature is a numerical diagnostic. No growth exponents are fitted.

```text
python -B check_baths.py
python -B check_auxiliary.py
python -B check_cubic.py
python -B check_kernel.py
python -B check_moments.py
python -B check_periodic.py
python -B check_optimum.py
python -B check_dual.py
python -B check_strip.py
```

| Script | Purpose | Recorded run |
|---|---|---|
| [check_baths.py](check_baths.py) | Direct stationary solution versus the constrained minimum | [output](check_baths_output.txt) |
| [check_auxiliary.py](check_auxiliary.py) | Casimir probabilities, three-letter amplitude, end identity and spin-product flux | [output](check_auxiliary_output.txt) |
| [check_cubic.py](check_cubic.py) | Local identities (R7) and (R14) in all axes | [output](check_cubic_output.txt) |
| [check_kernel.py](check_kernel.py) | Exact covariance identities and direct numerical channel contraction | [output](check_kernel_output.txt) |
| [check_moments.py](check_moments.py) | End-contact moment formulas and interior correction | [output](check_moments_output.txt) |
| [check_periodic.py](check_periodic.py) | Mixed transfer, physical signs and periodic covariance | [output](check_periodic_output.txt) |
| [check_optimum.py](check_optimum.py) | Fourier factorization, limiting equation and projection coefficient | [output](check_optimum_output.txt) |
| [check_dual.py](check_dual.py) | Extending the trial by one site at each end | [output](check_dual_output.txt) |
| [check_strip.py](check_strip.py) | Complex-parameter norm and boundary coefficient | [output](check_strip_output.txt) |
