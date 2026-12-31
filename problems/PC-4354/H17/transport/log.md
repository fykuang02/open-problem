# H17 · Research and verification log

31 December 2026, local times in Beijing. The [selected excerpts](trace/session.jsonl) use the original UTC timestamps. The [manifest](trace/manifest.json) identifies this as a partial selection. Excerpts omit private material, user messages and parallel sessions. Some tool calls or outputs are shown without their counterparts. Intermediate values are included for provenance.

## Construction

1. We checked the current H17 entries and the capacity comparison in [#15568](https://github.com/OpenRSI-Foundation/physics-commons/issues/15568). The motivation was to preserve the electron signs in the vacancy motion. We also checked the scope of Goel's two-hole exclusion proof and fixed-coupling claims, linked in [the study overview](README.md).
2. The single moving vacancy can implement a long exchange while restoring all other labels. Parallel derivations led to the disjoint-detour permutation proof. In the magnetic version the signed edge counts matter as well as the permutation. Passing each path through a shared vertical line gives the phase factorization.
3. We compared the weighted sum of distant exchanges to the nearest-neighbor form and bounded a rank-one hopping term by projected fermion anticommutators. The small-density calculation uses a radial distribution rounded separately on the two colors. An explicit finite interpolation bridges to the open-row bound.
4. We combined the kinetic estimate with the conversion cost and trial comparison from [#10312](https://github.com/OpenRSI-Foundation/physics-commons/issues/10312). With magnetic phases we used disjoint open-square orbitals to control the trial energy.

## Audit and changes

An early magnetic crossover at density $1/512$ would have required the false inequality $1/192>9/1372$. We changed the split to $1/400$ and verified the remaining bound for every rounded size $n\ge12$. This comparison is in the rational checker.

The submission review included separate checks of transport and fermionic signs, the kinetic estimates and density intervals, and the endpoint argument with scalar phases. We extended the finite route tests from 40 to 64 in the largest displacement coordinate, covering the maximum 60 in the integer table. We also tightened two displayed finite thresholds using the same formula and added a third calculation using shifted overlaps.

## Reproduction

Run the following from the directory containing this log. Python 3.10 or later and its standard library suffice.

~~~sh
python -IBS verify.py
~~~

The [output](check_output.txt) records six scripts. The run checks 1,056 unit-link routes, 2,000 magnetic routes, signed Fock-space identities and the rational comparisons. The packed integer convolution, the direct parity-pair sum and the displacement calculation agree on all 16 rows. The displacement check reads the fresh convolution table via standard input. No run uses the recorded transcript as a source of coefficients. The 32 endpoint comparisons are strict.

Finite tests verify the numerical inputs and examples. The arbitrary-size transport proof, the rounding estimate and the thermodynamic limit are analytic. We did not run a Lean checker for this extension.
