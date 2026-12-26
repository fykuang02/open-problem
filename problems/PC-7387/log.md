# PC-7387 research record

A broader search after the first derivation identified [Denis Titov's submission 1810 for PC-4160](https://github.com/OpenRSI-Foundation/physics-commons/issues/1810). I checked the [pinned proof](https://github.com/DTitovAI/physics-commons-research/blob/81a807e6c79fca784985d2a62eed4132505c4ea3/pc-4160-overlap-pressure/proof.md), which assumes an independent nondegenerate Gaussian component on every finite cluster and uses equivalence under shifts. The prior result and the present derivation share the pressure argument. The distinction is support, including the bounded and singular laws allowed by PC-7387. For example a continuous distribution confined to an interval need not be equivalent to a finite translate. The analytic step uses only almost-everywhere replacement covariance and accumulation in the support.

As an additional check I separated the proof for the question from a possible weakening in Section 5. A single-site conditional bound keeps the normalization regular at either endpoint of a single compactified tilt, with all other shifts fixed. Excluding intersecting tuples removes the need for probes on small clusters. The finite test compares conditioned and unconditioned tensor covariances. Neither construction eliminates the need for many disconnected clusters.

I checked [Read](https://arxiv.org/pdf/2406.13071), especially the discussion preceding Sec. V C, the powers of the overlap in Sec. V C and the remaining cases on p. 52. I also checked the ergodicity hypothesis in [Arguin](https://arxiv.org/pdf/0712.2338) and the conclusion of [Panchenko](https://arxiv.org/pdf/1112.1003). This was a targeted literature check. No claim of priority is intended.

I initially considered applying a Gaussian flow directly to the Dovbysh–Sudakov measure. This would require controlling the diagonal of the directing process and explaining why its long-time drift is deterministic. The configuration construction keeps a unit diagonal at each finite window. The log normalization changes by a bounded amount under a local density change. Only after dividing by the number of steps does this become an invariant statistic to which extremality applies. The block limit uses fresh Gaussian fields and holds with fixed numbers of previous steps. Exchanging the order of the two limits would invalidate the second-moment transfer estimate.

The exact check compares a polynomial derivative with a three-replica sum. A mixture of two one-step cascade laws fails the required factorization by 1/16 even though each component passes. This checks why mere stationarity cannot stand in for the scalar argument. The proposed infinite-volume proof still merits independent scrutiny, particularly the use of local covariance and the conditional log-integral limit. It gives no construction of an infinite-type Gibbs state.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
