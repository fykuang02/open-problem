# PC-4354 H9 · Equal-budget comparisons on the periodic 16 by 16 square

Partial result for [Physics Commons PC-4354](https://openrsi.foundation/openrsi-physics/commons/p/PC-004354/). At hopping one and repulsion eight the three initial conditions have 112 electrons of each spin. The [H9 question](https://openrsi.foundation/openrsi-physics/hubbard-2d/H9/) asks how the energy order changes as the variational calculation is improved. A branch name describes the seed. Final observables are necessary to classify a state.

**Main comparison.** Write S for the stripe seed, D for the uniform paired seed and C for the coexisting seed. With periodic boundaries, zero next-neighbor hopping and energies in units of hopping per site, the projected calculation gives the following differences. The decimals are rounded. The signs are certified for the saved states.

| Update | 12 | 15 | 16 | 60 |
|---|---:|---:|---:|---:|
| C minus S | +0.008328617 | +0.000170006 | −0.000058942 | −0.000537932 |

In a separate Jastrow calculation using [Xiao Huang's H2 inputs](https://github.com/OpenRSI-Foundation/physics-commons/issues/9337), the estimated S minus D changes from +0.016771 to −0.010107 in one run and from +0.017217 to −0.011169 in the other. Both arms take 32 updates. [The comparison table](h9vmc/README.md) gives the chain errors, field controls and endpoint diagnostics. The two families have different restrictions and are compared internally.

[Verification steps and work log](log.md) · [Output of ten checks](check_output.txt) · [Scope of the sampling errors](h9close/README.md)

## A certified reversal in projected pair states

* [Protocol, energies, variances, pair correlations and structure factors](h9gaussian/README.md)
* [Projection and optimizer](h9gaussian/METHODS.md)
* [First arithmetic certificate](h9gaussian/CERTIFICATE.md)
* [Independent full-Gram calculation and transfer to the original saved orbitals](h9audit/AUDIT.md)

The coexisting start finishes above the stripe start after 12 restricted steps and below it after releasing the orbital directions. The same total step count without the release retains the initial order. Independently of the optimizer, a relative phase on the largest Schmidt component of the final coexisting run reverses the sign at fixed complete one-body density matrix. For the original saved orbitals the crossing lies in
$$
 0.504703<1-\cos\theta<0.504706 .
$$
The arithmetic checks cover the specified finite-state energy comparisons. The training path and other observables were checked numerically. The paired branch has a large energy penalty within this family, and much of the coexisting start's initial pair signal is lost by the end. The calculation does not rank the optimal low-energy phases of the Hubbard model.

## Correlated trial states

A [matched numerical study](h9vmc/README.md) fixes three initially unmixed determinants with the same initial on-site penalty. All branches receive 32 updates. In both training repeats, with 17 uniform corrections the observed order from lowest energy to highest is dBCS, Coex, Stripe. Adding the ten stripe fields for the final 16 updates reverses all three comparisons. Reoptimizing with four spin fields alone places Stripe lowest. With six scalar fields alone dBCS remains lowest. A second study starting at archived parameters leaves the final Coex versus Stripe difference unresolved.

The [72 validated endpoints](h9vmc/results/endpoints.csv) include per-site energies, direct two-hop variances, far pair correlations and structure factors. The [reproduction guide](h9vmc/REPLAY.md) covers the 1,248 full chains and a separate 576-chain replication on six archived wave functions. See [the sampler checks](vmcaudit/README.md) and [the final audit](h9methodaudit/FINAL.md). The [complete first-sweep audit](h9close/README.md) certifies 38 incorrect preliminary decisions on ten unmixed Stripe validation chains. All main orderings survive omission of the four affected main-comparison chains. The subsequent 768 discarded sweeps cannot certify equilibration. The reported statistical estimates retain all chains. The projected-state certificate above is separate.
