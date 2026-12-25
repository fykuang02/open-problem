# PC-6385 · How much energy current survives a longer blockade?

Partial result for [Physics Commons PC-6385](https://openrsi.foundation/openrsi-physics/commons/p/PC-006385/). Expert review requested.

Consider the infinite-temperature detuned PXP chain and its radius-two counterpart, with the flip amplitude set to one. At detuning $1/2$ and Laplace rate $1/2$, the exponentially averaged energy-current autocorrelation, normalized by its own value at time zero, exceeds **0.659** at radius one and lies below **0.557** at radius two. A strict ordering holds for all rates at least $1/4$. The difference survives matching the initial curvature for detunings of magnitude 0.4 through 2.

We prove that even a variational calculation using all projected two-site operators at arbitrary separations misses a positive fraction of the radius-one response. A separate large-detuning theorem identifies a many-site charge that preserves current memory in a joint limit. The analysis leaves open the mechanism throughout the reported superdiffusive window and the limiting central profile at fixed detuning.

## Read the argument

1. [Main proof](solution.md) defines the observable, relates it to the spatial second moment, derives a blockade-dependent cancellation and gives the computer-assisted inequalities.
2. [Two-site bound](twosite.md) and [low-frequency extension](twosite_low.md) give analytic bounds uniform in separation.
3. [Large detuning](charge.md) constructs and dresses a local charge and exhibits an obstruction for the second blockade radius.
4. [Work log](log.md) records the search, a discarded calculation, corrections and checks.

The physical comparison comes from [Ljubotina et al.](https://arxiv.org/abs/2210.01146), Sec. V and Appendix E. See also [Jiang et al.](https://arxiv.org/abs/2605.19281) for finite-temperature results. The proofs link the other references at the steps where they are used.

## Reproduce

From this folder with Python 3, NumPy and SciPy installed, run the following commands without optimization flags. The first command generates integer trial operators and verifies the bounds. The remaining three check the two-site ceilings, the finite-ring algebra and the charge calculations. No external data, network or random seed is used.

~~~sh
python -B -I certificate.py
python -B -I check_twosite.py
python -B -I test_ring.py
python -B -I check_charge.py
~~~

[Recorded output](check_output.txt) starts with the Python, NumPy and SciPy versions. The sparse solver only proposes trials. Slightly different coefficients may give different last digits. All certificate decisions use integer or rational arithmetic. The finite rings test identities and play no role in estimating infinite-chain exponents. Physics Commons lists no official checking program for this problem.

The work was prepared with OpenAI Codex, including parallel AI checks. The reported results have not undergone independent external peer review.
