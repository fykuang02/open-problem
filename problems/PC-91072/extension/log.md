# PC-91072 · Research and verification record

This is a topic-specific summary of the research steps and reproducible checks. Private conversation, account information, unrelated files and machine paths are excluded. It is not a complete session transcript. The analysis and checks were prepared with OpenAI Codex (GPT-6) and Python's standard library.

## Comparison

* I read the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091072/) and [Zhang and Cui's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9480). Their [proof](https://github.com/DelicateNorman/cone-persistence/blob/acea1c7d2d63011416a204aac5a5ff029e456682/proof.md) supplies the moving normalization and earlier-block smoothing. Its §§12–13 already treat a rare-jump obstruction and examples. The new calculation in §5 reuses the wedge geometry and changes the base walk and perturbation to compute an exact transition.
* [Soga's submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/10151) and [linked analysis](https://github.com/gawakkyu0603-bit/physics/blob/ab476f0f61be8d6fe778faa1657a7b34dc7883df/OpenRSI-Physics/physics-commons-pc91072/solution.md) cover the original uniformly integrable class. The issue explicitly excludes a bounded critical moment without uniform integrability. I did not attempt to establish priority for another proof inside that class.
* The background includes [Hoang and Raschel](https://arxiv.org/abs/2612.30979v1). The centered harmonic limit and the finite mean lifetime in this range use [Denisov and Wachtel, Theorems 2 and 3(a)](https://arxiv.org/pdf/2112.10244). The [Bañuelos–Smits kernel, Lemma 1](https://www.math.purdue.edu/~banuelos/Papers/cones.pdf) supplies the bridge estimates. Only the positive angular mode survives in the small-product limit.

## Development

I separated the block estimate of the [earlier study](https://github.com/fykuang02/open-problem/tree/34fc8ed90f12afde5feca90421367adfb9ac7a6c/problems/PC-91072) from its fixed-time limit. The former only needs bounded critical moments above exponent two. For the latter I kept the unshifted Brownian weight of a distinguished large step and estimated the error of shifting it by a bounded path. The two-large-step term vanishes when the cutoff grows at fixed time. Each surviving prefix supplies an opportunity for one large step. The sum over prefixes gives the truncated lifetime and then the mean lifetime. I compared the Brownian weight with the cone harmonic function up to the inverse-drift scale and used a supporting half-space beyond that scale. This yields the criterion in §1.

The centered wedge walk was chosen so that an axial step cannot leap across a face. Its killed harmonic function and expected lifetime then reduce to polynomials of degrees four and two. Independent sign changes and permutations in the Gaussian kernel give a two-by-two determinant. Its linear coefficient in the small transverse drift gives the displayed interpolation.

## Checks

Run `python -I -B -X utf8 check.py` locally and compare with [check_output.txt](check_output.txt). The checks use exact rational arithmetic for the first three steps.

1. For twelve square values of N and five choices of amplitude at each value, test all probabilities, the mean, the covariance and the distant atom's fourth moment.
2. Evaluate the two discrete polynomial identities at 406 interior lattice sites.
3. Sum all paths with one marked jump through eight steps using a weighted state dictionary. At jump sizes 32 through 36 all paths after the jump survive the remaining horizon. Taking a fourth difference divided by 24 extracts the top polynomial coefficient exactly. Compare it to the sum of survival probabilities before the mark.
4. Evaluate the reflection quotient with 90-digit decimal arithmetic at N equal to 2 to the power 40 for three amplitudes. Compare with its face limit. This checks the constants and cancellation in the explicit example.

All assertions passed. The checks concern the finite identities and formula evaluation. Uniformity, the passage to infinite time and the necessary and sufficient criterion rely on the proof in [README.md](README.md).
