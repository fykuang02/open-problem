# PC-4572 · Sensitivity of the finite-ring contrast to the sign of the control

Feng-Yuan Kuang, Huazhong University of Science and Technology

**Correction to the interpretation of [#11709](https://github.com/OpenRSI-Foundation/physics-commons/issues/11709).** Schuture's [countercheck](https://github.com/OpenRSI-Foundation/physics-commons/issues/11709#issuecomment-8171889369) reproduces. The earlier counts are specific to a one-sided list of controls. No level passes the three factor-five tests for the orbit in any of the four samples below once that list includes the suggested negative-phase-parameter family. The old count cannot identify an eigenstate specific to this orbit.

## What was held fixed

I reused the [previous Hamiltonian, orbit and sector conventions](https://github.com/fykuang02/open-problem/blob/a40856a7f208aa567e4977c9d1397e5a8980f6ea/problems/PC-4572/README.md) and [original routine](matched.py). Diagonalize the full translation-invariant, reflection-even, spin-inversion-even sector on the periodic spin-one chain. For each sector energy rank $i$ with $|E_i|<0.5$, use the integrated squared overlap $w_j(i)$ for the orbit ($j=0$) and for each control. Write $q_j(i)=w_j(i)/\overline{w_j}(i)$ using the 21 consecutive sector levels centered at $i$, including $i$. The common score is

$$
s(i)=\min\left\{q_0(i),\frac{q_0(i)}{\max_{j>0}q_j(i)},
                      \frac{w_0(i)}{\max_{j>0}w_j(i)}\right\}.
$$

Count $s>5$. Enlarging the list can only decrease this score for any fixed target.

Start with the 14 previous families. Add $(a,\gamma)=(0.18,-0.30)$ with sector moments matched at each node. For the 27-family version also add $(0.18,+0.30)$ and the sign reflections of the eleven original positive-$\gamma$ families. Keep the original choice of pre-projection or projected matching for each reflected branch. Here $\gamma$ is the imaginary part of the first spinor component. Track each added solution from the initial pair $(-0.32,0.9)$, restarting the whole path at $(-0.32,-0.9)$ if the residual or norm check fails. The list is symmetric in the parameter labels. Conjugations and branch choices can give correlated or redundant controls. The number of families is not an independent sample size.

## Results at 128 quadrature nodes

| $(N,R)$ | inspected levels | count, original | count, add one | count, both signs | best score, both signs |
|---|---:|---:|---:|---:|---:|
| (9,3) | 157 | 0 | 0 | 0 | 2.4231 |
| (10,3) | 392 | 2 | 0 | 0 | 2.8765 |
| (11,3) | 989 | 3 | 0 | 0 | 3.6274 |
| (11,4) | 1031 | 4 | 0 | 0 | 3.1948 |

At $(11,4)$, sector rank 2496 goes from 6.485997 to 2.163317 to 1.588462. Using the single added control as the **target** against the original fourteen gives rank 1826 a score of 5.003012. That marginal crossing illustrates the specificity problem. It is not evidence of a new special state.

The orbit counts agree at 64, 128 and 256 nodes. Some reconstructed branches are sensitive to discretization. For example, the largest absolute weight change at $(11,4)$ between 64 and 128 nodes is about $3.79\times10^{-6}$ and between 128 and 256 it is $3.54\times10^{-7}$. These checks do not bound the continuum errors rigorously. The output also gives the best minimum over the three neighborhood widths 11, 21 and 41.

This is an exploratory correction after seeing the review. No inference about an asymptotic enhancement, its absence, or eigenstate thermalization follows. A new test would have to specify the comparison ensemble, branch rules and multiplicity correction before examining new sizes and then measure an excess over the control distribution.

Run `python -B widened.py` with NumPy, SciPy and threadpoolctl in this directory. See [script](widened.py), [output](widened_output.txt) and [record](log.md).
