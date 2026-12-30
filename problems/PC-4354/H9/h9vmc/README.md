# PC-4354 H9 · A reversal of the three energy rankings at equal update counts

**Numerical study, 30 December 2026.** Periodic $16\times16$ square with $t=1$, $t'=0$, $U=8$, 112 particles of each spin. The trial amplitude is a real pair determinant multiplied by a positive Jastrow factor. Stripe (S), dBCS (D) and Coex (C) label initial pairing matrices. The comparisons fix the matrix in each branch and fit the same directions in its log amplitude. This is an experiment on the dependence of variational results on the allowed correlations. It does not identify the exact ground-state phase.

The most informative test used [unmixed starting matrices](PURE.md), with a common initial exponent of −1.4 times the number of doubles. For both training streams the order from low to high energy changed from **D, C, S** with 17 translation-invariant parameters to **S, C, D** with 27 parameters. All three pairwise differences changed sign. Four staggered spin fields on their own sufficed to make S the lowest. C moved below D only with both spin and scalar fields enabled. Charge and double-occupation fields alone retained the first ordering. These are empirical results at a fixed budget, with substantial remaining energy variances.

**Numerical caution.** The [complete validation replay](../h9close/README.md) found 38 incorrect decisions during the first discarded sweep on ten Stripe chains. Nine concerned four chains in the main comparisons. A rational check confirms the direction of all 38 decisions for the logged inputs. Omitting those four chains as a diagnostic preserves the twelve main signs. The reported means retain every chain. After initialization there were 768 more warm-up sweeps. Residual bias is unbounded by these checks. The two interrupted training warm-ups in stream 1 were replaced before training observations by 13 sweeps using direct determinant evaluations for all branches, preserving seeds and budgets. See [the earlier audit](../h9methodaudit/FINAL.md) for the training checks.

## Equal-budget comparison

After 16 identical updates within each matched family, run another 16 updates with either the original directions (Uniform), the four extra spin directions (Magnetic), the six extra scalar directions (Density), or all ten (Release). The shared path ends at Early. The last four iterates in each stage define the checkpoint. Each update uses five workers with 24 decorrelation sweeps and 192 gradient sweeps each. Each validation endpoint uses 16 new chains with 1,920 production sweeps and 80 off-diagonal measurements apiece. Each branch sees the same update counts, numbers of samples and trainable directions within an arm. The counts do not assert equal wall time or convergence to a global minimum.

Entries below are differences of energy per site in units of $10^{-3}t$, with one chain-based standard error. Each replicate is conditional on its own training. Positive S−D means D has lower energy.

| Arm | S−D, run 0 | S−D, run 1 | C−D, run 0 | C−D, run 1 | C−S, run 0 | C−S, run 1 |
|---|---:|---:|---:|---:|---:|---:|
| Early | 26.240 ± 0.402 | 26.835 ± 0.347 | 19.798 ± 0.534 | 22.568 ± 0.577 | −6.442 ± 0.519 | −4.266 ± 0.603 |
| Uniform | 16.771 ± 0.424 | 17.217 ± 0.441 | 14.244 ± 0.519 | 14.170 ± 0.529 | −2.527 ± 0.500 | −3.047 ± 0.476 |
| Magnetic | −8.211 ± 0.350 | −8.407 ± 0.295 | 2.370 ± 0.506 | 1.782 ± 0.399 | 10.581 ± 0.489 | 10.189 ± 0.375 |
| Density | 12.495 ± 0.394 | 12.442 ± 0.384 | 10.259 ± 0.447 | 10.343 ± 0.448 | −2.237 ± 0.455 | −2.099 ± 0.453 |
| Release | −10.107 ± 0.329 | −11.169 ± 0.428 | −2.963 ± 0.438 | −3.942 ± 0.475 | 7.144 ± 0.370 | 7.227 ± 0.313 |

The order at Early persists on continuing in the same 17 directions. Releasing all ten fields changes S−D by −0.026878 ± 0.000536 and −0.028386 ± 0.000614 relative to that matched continuation. Comparing just two endpoints of different training lengths would obscure this control. The release permits explicit breaking of translation and spin symmetries. Uniform describes the **corrections**. Only the D seed is constrained to be translation invariant at the start of this test.

### What remains of the initial orders

Here $V=256$, $Q$ is the pair correlation averaged at squared periodic separation at least 32 after site-resolved normal contractions, $S_z$ is the longitudinal structure factor at $(7,8)$ and $N$ is the density structure factor at $(2,0)$. The charge index $(2,0)$ is the period-eight fundamental. The validation plan also tracks its second harmonic $(4,0)$. Both are in the table. Reciprocal indices are in units $2\pi/16$ and the factors divide the squared Fourier sums by $V$. The [normalization and subtraction](../vmcaudit/README.md) include all origins. The [72-row table](results/endpoints.csv) gives all endpoint means and errors, both variance estimates, both normal contractions, uniform weight, charge at $(4,0)$ and total spin at $(7,8)$. The values below are the released unmixed checkpoints, in ordinary units.

| Run | Branch | Energy/site | Var$(H)/V$ | $Q$ | $S_z$ | $N$ |
|---:|---|---:|---:|---:|---:|---:|
| 0 | S | −0.703869 ± 0.000164 | 0.1341 ± 0.0088 | −0.0000010 | 14.00 | 1.81 |
| 0 | D | −0.693762 ± 0.000285 | 0.4547 ± 0.0310 | 0.007180 | 0.63 | 0.11 |
| 0 | C | −0.696725 ± 0.000332 | 0.2464 ± 0.0172 | 0.007389 | 9.52 | 0.41 |
| 1 | S | −0.704007 ± 0.000167 | 0.1320 ± 0.0076 | 0.0000001 | 14.08 | 1.81 |
| 1 | D | −0.692838 ± 0.000394 | 0.4650 ± 0.0256 | 0.007596 | 0.65 | 0.11 |
| 1 | C | −0.696780 ± 0.000265 | 0.2285 ± 0.0120 | 0.007609 | 9.62 | 0.44 |

The energy variance uses [two successive actions of the Hamiltonian](SQUARED.md), including paths through zero-amplitude configurations. In the CSV, variance_H is this estimate and variance is the variance of the local energy on the sampled support. Their empirical difference need not have a fixed sign. For Magnetic Stripe in run 0, the paired two-hop minus local estimate on identical thinned draws was +0.02902 ± 0.00708 per site. This is a reason to keep both estimators. Energy variance does not bound the error of the energy relative to the minimum.

### Joint diagnostic after pair removal

[The joint protocol](JOINT.md) inserts a mask $B$ on the **222-particle intermediate state**. It requires longitudinal amplitude at $(7,8)$ at least 0.12 and charge amplitude at $(14,0)$ at least 0.02. Write $D_{\rm pair}$ for the spatial mean of the normalized singlet annihilator. The ratio of $\langle D_{\rm pair}^\dagger B D_{\rm pair}\rangle$ to $\langle D_{\rm pair}^\dagger D_{\rm pair}\rangle$ in C was 0.8657 ± 0.0095 and 0.9007 ± 0.0083 in the unmixed runs. The corresponding signed long-distance **raw** correlations with this insertion were 0.006391 ± 0.000096 and 0.006842 ± 0.000101. The unmasked values were 0.007389 and 0.007610. D had sizable unmasked correlations but masked values below 0.000017 in both runs. S passed the mask on the sampled configurations while its far signal was very small.

The same diagnostic for C in the archived-start runs gave ratios 0.8741 ± 0.0103 and 0.8659 ± 0.0093. These measurements reuse the original validation chains. The thresholds were chosen after seeing unconditioned observables in the archived-start experiment. A mask ratio probes a normalized pair-removed vector. Neither a finite-size pair matrix element nor the ratio establishes spontaneous coexistence.

## Checks with the archived wave functions

All starting matrices come from [Xiao Huang, #9337](https://github.com/OpenRSI-Foundation/physics-commons/issues/9337), [revision 2d6afec7](https://github.com/xiaohuang-6/hubbard-2d-h2-paired-vs-stripe-16x16/tree/2d6afec7f3c32e5ffb707a2100e87682354dc603). We use no archived Monte Carlo measurements. The following comparisons have different starting parameters and answer different questions.

1. **Fixed checkpoints.** [Initial sampling](FROZEN.md) at 32 chains per state left the L1 C−S sign unresolved at +0.000650 ± 0.000417. The [separate replication](RESOLUTION.md) used 96 new chains per state, each with 3,840 production sweeps. On these data alone C−S was +0.001137 ± 0.000147 in L1, −0.008926 ± 0.000173 in L2, and the change was −0.010063 ± 0.000227. All three exceed the prespecified descriptive three-error threshold in magnitude. D remained lowest at both levels. [The summary](resolution/summary.json) keeps the initial, replication and fixed-weight pooled estimates separate.
2. **Matched training from L2.** The archived L2 D matrix is slightly nonuniform and the original bases allow mixing. Under [the training plan](RELAX.md) and [fresh validation](VALIDATION.md), the two S−D gaps changed from +0.016068 and +0.016605 to −0.003286 and −0.002791. C−D also reversed in both runs. Released C−S was +0.000695 ± 0.000526 and +0.000337 ± 0.000467, leaving its sign unresolved. This sensitivity to the starting determinant limits extrapolation of the unmixed ranking.
3. **Deletion without refitting.** At the same L2-start released parameters, keep the 17 common corrections fixed and [toggle groups of fields](INTERVENTION.md). On S, spin alone relative to both groups off lowered energy by 0.04392 ± 0.00061 and 0.04522 ± 0.00056. Scalar alone lowered it by 0.00562 ± 0.00070 and 0.00674 ± 0.00081. On C the respective spin effects were 0.01780 and 0.02002 in magnitude. These conditional effects differ from fitting each restricted arm anew.

The [final audit](../h9methodaudit/FINAL.md) covers 36 training paths, 1,248 full validation chains including frozen wave functions, 99,840 thinned second moments and 576 additional energy chains. The reported errors measure dispersion between chains at fixed parameters. They exclude optimization variability, unobserved tails, common mixing bias and systematic floating-point errors. No inference across system sizes is made. See [reproduction and file guide](REPLAY.md).
