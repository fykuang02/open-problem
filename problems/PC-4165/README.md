# Tests of the path alternative and the proposed loop limit

Partial results for [Physics Commons PC-4165](https://openrsi.foundation/openrsi-physics/commons/p/PC-004165/). Work with the complement of an equal-weight honeycomb perfect matching in the symmetric periodic limit. **Neither absence of the bi-infinite path nor a particular continuum loop law is proved here.** We obtain geometric restrictions, a dichotomy accessible from finite events, and two tests of the proposed scaling limit.

## Results and dependencies

* [Winding and mixing](winding.md). Under the unique-path alternative, both tails and every infinite simple monochromatic ray wind without bound in both directions. This excludes rays in any proper sector and implies repeated intersections with prescribed logarithmic spirals. For local tests of the spin lift the row mixing bound is $O_\epsilon(n^{-1/2+\epsilon})$. Even a small logarithmic number of adaptively chosen individual dimer observations cannot substantially predict the endpoint spin product.
* [Exterior arms](arms.md). Condition on two of the three classes of triangular sites. In the successive large-radius limits the maximal arc bias between positive and negative connections is either zero or one, with the latter precisely the unique-path case. In the unique-path case the variance of the conditional probability of a positive arm on one fixed arc has lower limit at least $1/45$, taking the outer radius to infinity first. These are exact alternatives, with a prescribed order of limits. The argument gives finite-window formulas and inequalities, not a bound permitting the replacement of infinity by a fixed multiple of the inner radius.
* [Circuit stability](stability.md). Convergence to the stated disjoint nested loop ensemble forces a fixed annulus circuit event to be insensitive to independent conditional redraws of separated blocks of vanishing physical diameter. The geometric input is the existence of arbitrarily many separated witnesses for a circuit that occurs. [A row calculation](row.md) clarifies why an obstruction to approximating the **entire** matching law by independent local inputs is weaker evidence about loop geometry.
* [Nesting intensity](intensity.md). The proposed convergence implies a lower bound of $1/\pi^2$ on the limiting lower mean number of surrounding contours per log diameter, with no uniform integrability assumption. The continuum benchmark for $\mathrm{CLE}_6$ is $1/(2\pi\sqrt3)$. The argument uses translation of the log-scale coordinate, with no fitted length normalization.
* [Transfer sampler](sampler.md) and [numerical diagnostics](experiment.md). The stationary cylinder kernel tends to the plane kernel. The finite-window bound (S4) allows size bins growing as $o(\log W)$ at circumference $W$. The larger experimental bins are outside this controlled limit. We observe intensities closer to the second continuum value and substantial changes of circuit events under a single round of resampling relative to their low base frequencies. The scope is finite sizes only.

The loop question needs care about which curves are measured. [Glazman and Rey, p. 3](https://arxiv.org/pdf/2412.11708#page=3) discuss the $\mathrm{CLE}_4$ prediction at full packing. In contrast, the Coulomb gas prediction of [Kondev, de Gier and Nienhuis, (43)–(44)](https://arxiv.org/pdf/cond-mat/9603170#page=15) gives $7/4$ for the fully packed model at fugacity one. [Cao, Rosso and Santachiara, pp. 2–3](https://arxiv.org/pdf/1506.03291#page=2) explicitly distinguish equal-weight fully packed loops from contour lines of a height field. The distinction motivates measuring loop counts and circuit changes in addition to lattice lengths. A lattice length exponent alone would not disprove convergence of curves in the topology asked for here.

We use the dichotomy and the identification of the periodic limit in [Glazman and Rey](https://arxiv.org/pdf/2412.11708), the inverse-kernel formula of [Kenyon, Okounkov and Sheffield](https://arxiv.org/pdf/math-ph/0311005), and the CLE results of [Schramm, Sheffield and Wilson](https://arxiv.org/pdf/math/0611687), [Miller, Watson and Wilson](https://arxiv.org/pdf/1401.0218#page=34) and [Sheffield and Werner](https://arxiv.org/pdf/1006.2374). Other specific citations are provided in the proofs.

## Reproduction

Use Python 3.11 or newer with NumPy, Numba and threadpoolctl. Keep assertions enabled. From this directory run the small checks and summarize the archived CSV files.

```text
python -I -B verify.py
python -I -B analyze.py
```

Compare with [verification.txt](verification.txt) and [results.txt](results.txt). The first command enumerates all row transitions at widths 6 and 9 and checks the winding and area code. The second uses independent replicate means, including for overlapping annuli. To regenerate the data, copy the Python scripts into an empty working directory and run the commands below there. Output files use exclusive creation to prevent overwriting a previous run.

```text
python -I -B experiment.py --width 192 --trials 80 --output w192.csv
python -I -B experiment.py --width 288 --trials 64 --output w288.csv
python -I -B experiment.py --width 384 --trials 48 --output w384.csv
python -I -B noise.py --output noise.csv
python -I -B analyze.py
```

The entry points use [honeycomb.py](honeycomb.py), [experiment.py](experiment.py), [noise.py](noise.py), [verify.py](verify.py) and [analyze.py](analyze.py). Seed tuples are recorded in the scripts. Exact trajectory agreement can depend on floating-point versions. The numerical files are [w192.csv](w192.csv), [w288.csv](w288.csv), [w384.csv](w384.csv) and [noise.csv](noise.csv). See also the [work log](log.md).
